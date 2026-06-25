"""
Module: wind_node_nc_climate
Author: Jara Spaete
Created: 2026-03-12

Description:
Creates node-level wind energy NetCDF files from climate scenario CF time series.

Follows the same class-based structure as wind_node_nc in s2z_BIO2NexusE.

Key differences from s2z_BIO2NexusE:
- Profile source: climate capacity factor NC datasets (per RCP/year), not municipality WIND-TOPO NetCDF.
- Profile assignment: nearest CF grid cell per turbine location (KDTree on lat/lon).
- Year handling: year_map (defined in wind_node_nc.toml) maps Nexus-E scenario years → available source years.
- No CF-profile matching step: actual climate time series are used directly.

Year mapping (source_year → nexus_year) — configured in wind_node_nc.toml [year_map]:
    rcp26: {2030: 2030,  2039: 2040,  2050: 2050}
    rcp85: {2030: 2030,  2042: 2040,  2048: 2050}

Data flow (per RCP, per placement GeoJSON):
1. Load capacity factor NC lazily, crop to Switzerland (WindTopo NC bounds), apply coord shift if configured.
2. Compute annual mean CF over all available time → used for CF-bin assignment.
3. Build KDTree from flattened CF grid lat/lon.
4. For each turbine: find nearest CF grid cell → store cell index + mean CF.
5. Assign CF bin (cat1–cat5) based on annual mean CF.
6. For each year pair (source_year, nexus_year) in year_map[rcp]:
   a. Select year slice, strip leap day if present → 8760h profiles.
   b. Extract profiles for all unique cells at once, distribute to turbines.
   c. Group by (node_id, cf_bin), compute mean profile per group.
   d. Save per-year validation Excel.
7. After all years: save combined NetCDF node_dict_{placement_name}_{rcp}.nc
   (dims: node, year, time, bin) and Nexus-E CSV wind_nexus_{placement_name}_{rcp}.csv.
8. Optionally create an Excel summary across all output NC files.

Configuration: modules_playlist/wind_node_nc.toml
"""

import os
import logging
import numpy as np
import pandas as pd
import geopandas as gpd
import xarray as xr
import rioxarray as rxr
import dask
from pathlib import Path
from scipy.spatial import KDTree
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib


# =============================================================================
# =============================================================================

# Set True to log warnings for turbines/cells with all-NaN profiles.
# Adds a small overhead (np.all over the profile matrix) — disable for production runs.
DIAGNOSE_MISSING_PROFILES: bool = True


# =============================================================================
# Configuration
# =============================================================================

def _deep_merge(base: dict, overrides: dict) -> dict:
    """Recursively merge overrides into base (in-place). Returns base."""
    for k, v in overrides.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_merge(base[k], v)
        else:
            base[k] = v
    return base

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
)


# =============================================================================
# Strgrid path resolver
# =============================================================================

def _resolve_strgrid_paths(config: dict) -> None:
    """
    Resolve voronoi_shp and node_codes from strgrid_dir + strgrid version,
    and inject them into config["paths"] in-place.

    Expected folder layout under strgrid_dir:
        strgird{year}/
            nodeCodes_strgrid{year}.xlsx
            strgird{year}_shp/
                *.shp

    processing.strgrid must be "strgrid2017" or "strgrid2040".
    """
    strgrid = config.get("processing", {}).get("strgrid")
    if not strgrid:
        return

    strgrid_dir = config.get("paths", {}).get("strgrid_dir")
    if not strgrid_dir:
        raise ValueError(
            "processing.strgrid is set but paths.strgrid_dir is missing in config"
        )

    year = strgrid.replace("strgrid", "")           # "2017" or "2040"
    subfolder  = Path(strgrid_dir) / f"strgird{year}"
    shp_folder = subfolder / f"strgird{year}_shp"
    node_codes = subfolder / f"nodeCodes_strgrid{year}.xlsx"

    # Voronoi shapefile
    shp_files = list(shp_folder.glob("*.shp")) if shp_folder.exists() else []
    if not shp_files:
        raise FileNotFoundError(
            f"Voronoi shapefile not found for strgrid='{strgrid}'.\n"
            f"  Looked in:        {shp_folder}\n"
            f"  Expected pattern: *.shp"
        )

    # nodeCodes
    if not node_codes.exists():
        raise FileNotFoundError(
            f"nodeCodes file not found for strgrid='{strgrid}'.\n"
            f"  Looked in:      {subfolder}\n"
            f"  Expected name:  nodeCodes_strgrid{year}.xlsx"
        )

    config.setdefault("paths", {})
    config["paths"]["voronoi_shp"] = str(shp_files[0])
    config["paths"]["node_codes"]  = str(node_codes)
    logging.info(f"strgrid='{strgrid}': voronoi_shp → {shp_files[0].name}")
    logging.info(f"strgrid='{strgrid}': node_codes  → {node_codes.name}")

    # Node-level outputs are specific to this strgrid version — append it as
    # the final path segment so different strgrid runs never overwrite each other.
    # run_pipeline.py shares one [paths] dict across stages, so this must be
    # idempotent against being called more than once on the same dict.
    for key in ("node_nc_dir", "node_nc_validation_dir"):
        base_dir = config["paths"].get(key)
        if base_dir and Path(base_dir).name != strgrid:
            config["paths"][key] = str(Path(base_dir) / strgrid)


# =============================================================================
# Main Class
# =============================================================================

class NodeDictClimate:
    """
    Create wind energy NetCDF from climate scenario CF time series.

    For each RCP scenario and turbine placement GeoJSON:
    - Each turbine is assigned to its nearest CF grid cell.
    - Turbines are binned by annual mean CF.
    - For each year in year_map (from toml), 8760h hourly profiles are extracted and
      averaged per (node_id, CF bin) group.
    - Output is saved as NetCDF with dims (node, time, bin).

    Example:
        >>> processor = NodeDictClimate()
        >>> processor.process()
    """

    def __init__(self):
        self.config = {}

        cf_bins_cfg = self.config.get("cf_bins", {})
        self.cf_bin_edges = cf_bins_cfg.get("edges", [0, 0.15, 0.2, 0.25, 0.3, 1])
        self.cf_bin_labels = cf_bins_cfg.get("labels", ["cat5", "cat4", "cat3", "cat2", "cat1"])
        self.cf_bin_display_labels = cf_bins_cfg.get(
            "display_labels", ["cf < 0.15", "0.15-0.2", "0.2-0.25", "0.25-0.3", "≥ 0.3"]
        )
        self.n_bins = len(self.cf_bin_labels)
        self.n_hours = 8760

        winter_cfg = self.config.get("winter", {})
        self.winter_months = winter_cfg.get("months", [10, 11, 12, 1, 2, 3])

        self.turbine_capacity_mw = self.config.get("processing", {}).get("turbine_capacity_MW", 2.35)

        self.turbine_placements: Optional[gpd.GeoDataFrame] = None

        perf = self.config.get("performance", {})
        self.available_ram_gb: float = perf.get("available_ram_gb", 0)
        dask_threads: int = perf.get("dask_threads", 0)
        if dask_threads > 0:
            dask.config.set(scheduler="threads", num_workers=dask_threads)

        logging.info("Initialized NodeDictClimate processor")
        logging.info(f"Turbine capacity: {self.turbine_capacity_mw:.2f} MW")
        logging.info(f"CF bin edges: {self.cf_bin_edges}")
        logging.info(f"Performance: available_ram_gb={self.available_ram_gb}, dask_threads={dask_threads}")

    def process(self) -> None:
        """Run the complete pipeline for all configured RCP scenarios."""
        rcp_scenarios = self.config.get("processing", {}).get("scenarios", ["rcp26"])
        combined_rcp_cf = self.config.get("processing", {}).get("combined_rcp_cf", False)

        if combined_rcp_cf:
            for rcp in rcp_scenarios:
                logging.info("=" * 70)
                logging.info(f"combined_rcp_cf=true: combined placement — {rcp} profiles")
                logging.info("=" * 70)
                self._process_rcp_combined_placement(rcp)
        else:
            for rcp in rcp_scenarios:
                logging.info("=" * 70)
                logging.info(f"Processing RCP: {rcp}")
                logging.info("=" * 70)
                self._process_rcp(rcp)

        self._create_summary_all_datasets()

    # =========================================================================
    # RCP-level processing
    # =========================================================================

    def _process_rcp(self, rcp: str) -> None:
        """Load capacity factor NC for one RCP, then process each placement GeoJSON."""
        # 1. Load CF dataset, crop, align
        da = self._load_cf_aligned(rcp)

        # 2. Load pre-computed mean CF TIF (produced by wind_turbine_placement.py)
        cf_mean_dir = self.config["paths"]["climate_cf_mean_tif_dir"]
        mean_tif = os.path.join(cf_mean_dir, f"climate_cf_mean_{rcp}.tif")
        logging.info(f"Loading mean CF TIF: {mean_tif}")
        da_mean_tif = rxr.open_rasterio(mean_tif, masked=True).squeeze("band", drop=True)
        # Rename x/y → lon/lat for KDTree below
        da_mean = da_mean_tif.rename({"x": "lon", "y": "lat"})

        # 3. Build KDTree from flattened mean TIF grid
        cf_lats = da_mean["lat"].values
        cf_lons = da_mean["lon"].values
        lon_grid, lat_grid = np.meshgrid(cf_lons, cf_lats)
        flat_lats = lat_grid.ravel()
        flat_lons = lon_grid.ravel()
        da_mean_flat = da_mean.values.ravel()
        kdtree = KDTree(np.column_stack([flat_lats, flat_lons]))
        logging.info(f"KDTree built from {len(flat_lats)} CF grid cells")

        # 4. Discover placement GeoJSON files
        # Placements are saved in a per-RCP subfolder by wind_turbine_placement.py
        folder_placement = Path(self.config["paths"]["turbine_placement_geojson_dir"]) / rcp
        if not folder_placement.exists():
            logging.warning(f"Placement folder not found: {folder_placement}")
            return
        geojson_files = sorted(folder_placement.glob("*.geojson"))
        if not geojson_files:
            logging.error(
                f"No GeoJSON files found in {folder_placement}. "
                f"Expected files matching pattern: *{rcp}*.geojson"
            )
            return

        allowed_masks = self.config.get("processing", {}).get("placement_masks")
        if allowed_masks:
            geojson_files = [
                f for f in geojson_files
                if f.stem.replace("turbine_placement_", "") in allowed_masks
            ]
            logging.info(f"placement_masks filter: {len(geojson_files)} file(s) selected")
        else:
            logging.info(f"Found {len(geojson_files)} placement file(s) for {rcp}")

        # Load year_map from toml: string keys → int values, convert to {int: int}
        year_map_raw = self.config.get("year_map", {}).get(rcp, {})
        if not year_map_raw:
            raise ValueError(f"No year_map defined for {rcp} in wind_node_nc.toml")
        year_map = {int(k): v for k, v in year_map_raw.items()}

        # Apply year_source_override from run_pipeline.toml if present
        # Format: [year_source_override.<rcp>] with string keys, e.g. "2050" = 2030
        src_override = self.config.get("year_source_override", {}).get(rcp, {})
        for nexus_yr_str, zarr_yr_override in src_override.items():
            nexus_yr = int(nexus_yr_str)
            if nexus_yr in year_map:
                logging.info(
                    f"year_source_override [{rcp}]: nexus {nexus_yr} → zarr {zarr_yr_override} "
                    f"(default was zarr {year_map[nexus_yr]})"
                )
                year_map[nexus_yr] = zarr_yr_override

        # Filter to years actually present in the dataset
        available_years = set(da["time"].dt.year.values)
        full_year_map = dict(year_map)
        year_map = {
            nexus_yr: zarr_yr
            for nexus_yr, zarr_yr in year_map.items()
            if zarr_yr in available_years
        }
        skipped = {ny: zy for ny, zy in full_year_map.items() if zy not in available_years}
        if skipped:
            logging.warning(
                f"Skipping nexus years {list(skipped.keys())} — "
                f"source years {list(skipped.values())} not found in dataset"
            )
        logging.info(f"Years to process: {year_map}")

        # Pre-load each unique source year into RAM once — reused across all GeoJSON files
        year_np_cache: Dict[int, np.ndarray] = {}
        for source_year in sorted(set(year_map.values())):
            da_year = da.sel(time=slice(f"{source_year}-01-01", f"{source_year}-12-31"))
            if da_year.time.size == 0:
                raise ValueError(f"Year {source_year} not found in dataset")
            n_elements = da_year.time.size * len(da_year["lat"]) * len(da_year["lon"])
            slice_gb = n_elements * np.dtype("float32").itemsize / 1e9
            if self.available_ram_gb > 0 and slice_gb <= self.available_ram_gb:
                logging.info(f"Pre-loading year {source_year} into RAM ({slice_gb:.1f} GB) ...")
                year_np = da_year.values  # shape: (time, lat, lon)
            else:
                logging.info(
                    f"Pre-loading year {source_year} via dask ({slice_gb:.1f} GB, "
                    f"available_ram_gb={self.available_ram_gb}) ..."
                )
                year_np = da_year.compute().values
            if year_np.shape[0] == 8784:
                time_idx = pd.DatetimeIndex(da_year.time.values)
                not_feb29 = ~((time_idx.month == 2) & (time_idx.day == 29))
                year_np = year_np[not_feb29]
            if year_np.shape[0] != 8760:
                raise ValueError(f"Unexpected profile length {year_np.shape[0]} for year {source_year}")
            year_np_cache[source_year] = year_np
            logging.info(f"Year {source_year} loaded.")

        for geojson_file in geojson_files:
            placement_name = geojson_file.stem.replace("turbine_placement_", "")
            logging.info("=" * 60)
            logging.info(f"Placement: {placement_name}")

            self._load_turbine_placements(str(geojson_file))

            # Assign turbines to CF grid cells
            cell_indices, mean_cf = self._assign_cf_cells(
                kdtree, flat_lats, flat_lons, da_mean_flat
            )

            # CF bins from annual mean
            cf_bins = self._assign_cf_bins(mean_cf)

            # Process each year — collect results before saving
            year_results: Dict[int, Dict] = {}
            for nexus_year, source_year in year_map.items():
                logging.info(f"  source year {source_year} → Nexus-E year {nexus_year}")

                turbine_records = self._extract_year_profiles(
                    year_np_cache[source_year], source_year, cell_indices
                )

                node_cf_bin_dict = self._aggregate_by_node_cf_bin(turbine_records, cf_bins)
                year_results[nexus_year] = node_cf_bin_dict  # keyed by nexus_year

            # Save combined NC (all years in one file) and Nexus-E CSV
            base_name = f"{placement_name}_{rcp}"
            self._save_node_dict_netcdf_multi_year(year_results, base_name)
            self._save_nexus_csv(year_results, base_name)

            logging.info(f"Completed: {placement_name}")

    def _process_rcp_combined_placement(self, rcp: str) -> None:
        """
        Process the 'combined' placement GeoJSONs (turbines placed on the averaged
        CF TIF) using the per-RCP capacity factor time series.

        Identical to _process_rcp except:
        - GeoJSONs are read from folder_placement/combined/
        - Output base_name carries a 'combined' prefix: combined_{mask}_{rcp}
        """
        # CF dataset — same as normal per-RCP run
        da = self._load_cf_aligned(rcp)

        # Mean CF TIF — use the per-RCP one for CF-bin assignment
        cf_mean_dir = self.config["paths"]["climate_cf_mean_tif_dir"]
        mean_tif = os.path.join(cf_mean_dir, f"climate_cf_mean_{rcp}.tif")
        logging.info(f"Loading mean CF TIF for bin assignment: {mean_tif}")
        da_mean_tif = rxr.open_rasterio(mean_tif, masked=True).squeeze("band", drop=True)
        da_mean = da_mean_tif.rename({"x": "lon", "y": "lat"})

        cf_lats = da_mean["lat"].values
        cf_lons = da_mean["lon"].values
        lon_grid, lat_grid = np.meshgrid(cf_lons, cf_lats)
        flat_lats = lat_grid.ravel()
        flat_lons = lon_grid.ravel()
        da_mean_flat = da_mean.values.ravel()
        kdtree = KDTree(np.column_stack([flat_lats, flat_lons]))
        logging.info(f"KDTree built from {len(flat_lats)} CF grid cells")

        # GeoJSONs from the combined placement folder
        folder_placement = Path(self.config["paths"]["turbine_placement_geojson_dir"]) / "combined"
        if not folder_placement.exists():
            logging.warning(f"Combined placement folder not found: {folder_placement}")
            return
        geojson_files = sorted(folder_placement.glob("*.geojson"))
        if not geojson_files:
            logging.warning(f"No GeoJSON files found in {folder_placement}")
            return

        allowed_masks = self.config.get("processing", {}).get("placement_masks")
        if allowed_masks:
            geojson_files = [
                f for f in geojson_files
                if f.stem.replace("turbine_placement_", "") in allowed_masks
            ]
            logging.info(f"placement_masks filter: {len(geojson_files)} file(s) selected")

        # year_map — same as the normal per-RCP run
        year_map_raw = self.config.get("year_map", {}).get(rcp, {})
        if not year_map_raw:
            raise ValueError(f"No year_map defined for {rcp} in config")
        year_map = {int(k): v for k, v in year_map_raw.items()}

        src_override = self.config.get("year_source_override", {}).get(rcp, {})
        for nexus_yr_str, zarr_yr_override in src_override.items():
            nexus_yr = int(nexus_yr_str)
            if nexus_yr in year_map:
                year_map[nexus_yr] = zarr_yr_override

        available_years = set(da["time"].dt.year.values)
        year_map = {ny: zy for ny, zy in year_map.items() if zy in available_years}

        # Pre-load source years into RAM
        year_np_cache: Dict[int, np.ndarray] = {}
        for source_year in sorted(set(year_map.values())):
            da_year = da.sel(time=slice(f"{source_year}-01-01", f"{source_year}-12-31"))
            if da_year.time.size == 0:
                raise ValueError(f"Year {source_year} not found in dataset")
            n_elements = da_year.time.size * len(da_year["lat"]) * len(da_year["lon"])
            slice_gb = n_elements * np.dtype("float32").itemsize / 1e9
            if self.available_ram_gb > 0 and slice_gb <= self.available_ram_gb:
                logging.info(f"Pre-loading year {source_year} into RAM ({slice_gb:.1f} GB) ...")
                year_np = da_year.values
            else:
                logging.info(f"Pre-loading year {source_year} via dask ({slice_gb:.1f} GB) ...")
                year_np = da_year.compute().values
            if year_np.shape[0] == 8784:
                time_idx = pd.DatetimeIndex(da_year.time.values)
                not_feb29 = ~((time_idx.month == 2) & (time_idx.day == 29))
                year_np = year_np[not_feb29]
            if year_np.shape[0] != 8760:
                raise ValueError(f"Unexpected profile length {year_np.shape[0]} for year {source_year}")
            year_np_cache[source_year] = year_np
            logging.info(f"Year {source_year} loaded.")

        for geojson_file in geojson_files:
            mask_name = geojson_file.stem.replace("turbine_placement_", "")
            logging.info("=" * 60)
            logging.info(f"Combined placement / {rcp}: {mask_name}")

            self._load_turbine_placements(str(geojson_file))

            cell_indices, mean_cf = self._assign_cf_cells(
                kdtree, flat_lats, flat_lons, da_mean_flat
            )
            cf_bins = self._assign_cf_bins(mean_cf)

            year_results: Dict[int, Dict] = {}
            for nexus_year, source_year in year_map.items():
                logging.info(f"  source year {source_year} → Nexus-E year {nexus_year}")
                turbine_records = self._extract_year_profiles(
                    year_np_cache[source_year], source_year, cell_indices
                )
                node_cf_bin_dict = self._aggregate_by_node_cf_bin(turbine_records, cf_bins)
                year_results[nexus_year] = node_cf_bin_dict

            # 'combined' prefix in base_name distinguishes from separate-placement NCs
            base_name = f"combined_{mask_name}_{rcp}"
            self._save_node_dict_netcdf_multi_year(year_results, base_name)
            self._save_nexus_csv(year_results, base_name)

            logging.info(f"Completed combined placement: {mask_name} / {rcp}")

    # =========================================================================
    # Data loading
    # =========================================================================

    def _load_cf_aligned(self, rcp: str) -> xr.DataArray:
        """Load capacity factor dataset for RCP (nc preferred, zarr fallback), crop to Switzerland."""
        paths = self.config["paths"]
        base_dir = paths["wind_capacity_factor_dir"]
        nc_path = os.path.join(base_dir, f"wind_power_{rcp}.nc")
        zarr_path = os.path.join(base_dir, f"wind_power_{rcp}.zarr")

        if os.path.exists(nc_path):
            logging.info(f"Loading nc: {nc_path}")
            ds = xr.open_dataset(nc_path, chunks={})
        else:
            logging.info(f"Loading zarr: {zarr_path}")
            ds = xr.open_zarr(zarr_path, chunks={})
        var_name = list(ds.data_vars)[0]
        da = ds[var_name]

        # Crop to Switzerland
        lat_min, lat_max, lon_min, lon_max = self._get_windtopo_bounds()
        lats = da["lat"].values
        if lats[0] > lats[-1]:
            da = da.sel(lat=slice(lat_max, lat_min), lon=slice(lon_min, lon_max))
        else:
            da = da.sel(lat=slice(lat_min, lat_max), lon=slice(lon_min, lon_max))
        logging.info(f"Shape after CH crop: {da.shape}")

        return da

    def _get_windtopo_bounds(self) -> Tuple[float, float, float, float]:
        """Read WindTopo mask TIF bounds to derive the Switzerland bounding box."""
        path = self.config["paths"]["wind_topo_mask"]
        da = rxr.open_rasterio(path, masked=True)
        if da.rio.crs is None:
            da = da.rio.write_crs("EPSG:4326")
        elif da.rio.crs.to_epsg() != 4326:
            da = da.rio.reproject("EPSG:4326")
        left, bottom, right, top = da.rio.bounds()
        buf = 0.1
        return (bottom - buf, top + buf, left - buf, right + buf)


    def _load_turbine_placements(self, geojson_path: str) -> None:
        """
        Load placement GeoJSON, ensure EPSG:4326, and resolve node_id for the
        current strgrid.

        Placement itself (turbine location, cf_value, municipality) is strgrid-
        independent, so one shared GeoJSON accumulates one node_{strgrid} column
        per strgrid version it has ever been re-noded against. If the column for
        the current strgrid is missing, it's derived via a Voronoi sjoin and
        written back to the GeoJSON so it never needs recomputing.
        """
        self.turbine_placements = gpd.read_file(geojson_path)
        if self.turbine_placements.crs.to_string() != "EPSG:4326":
            self.turbine_placements = self.turbine_placements.to_crs("EPSG:4326")

        strgrid = self.config.get("processing", {}).get("strgrid")
        if not strgrid:
            raise ValueError("processing.strgrid must be set to resolve node_id")
        col_name = f"node_{strgrid}"

        if col_name not in self.turbine_placements.columns:
            logging.info(f"No {col_name} in GeoJSON — assigning via Voronoi sjoin")
            voronoi_path = self.config["paths"]["voronoi_shp"]
            gdf_voronoi = gpd.read_file(voronoi_path).to_crs("EPSG:4326")
            self.turbine_placements = gpd.sjoin(
                self.turbine_placements,
                gdf_voronoi[["node_id", "geometry"]],
                how="left",
                predicate="within",
            ).drop(columns=["index_right"], errors="ignore")
            self.turbine_placements.rename(columns={"node_id": col_name}, inplace=True)
            n_missing = self.turbine_placements[col_name].isna().sum()
            if n_missing:
                logging.warning(f"{n_missing} turbines not assigned to any node — will be skipped")

            self.turbine_placements.to_file(geojson_path, driver="GeoJSON")
            logging.info(f"Cached {col_name} back into {Path(geojson_path).name}")

        self.turbine_placements["node_id"] = self.turbine_placements[col_name]

        logging.info(
            f"Loaded {len(self.turbine_placements)} turbines from {Path(geojson_path).name}"
        )

    # =========================================================================
    # CF grid cell assignment
    # =========================================================================

    def _assign_cf_cells(
        self,
        kdtree: KDTree,
        flat_lats: np.ndarray,
        flat_lons: np.ndarray,
        da_mean_flat: np.ndarray,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """
        For each turbine find the nearest CF grid cell (KDTree on lat/lon).

        Returns:
            cell_indices:  flat CF-grid index per turbine
            mean_cf:       annual mean CF at each turbine's assigned cell
        """
        turbine_lats = self.turbine_placements.geometry.y.values
        turbine_lons = self.turbine_placements.geometry.x.values
        turbine_pts = np.column_stack([turbine_lats, turbine_lons])

        _, cell_indices = kdtree.query(turbine_pts)

        mean_cf = da_mean_flat[cell_indices]

        # Diagnostic: distance between turbine location and assigned cell centre
        dist_deg = np.sqrt(
            (turbine_lats - flat_lats[cell_indices]) ** 2
            + (turbine_lons - flat_lons[cell_indices]) ** 2
        )
        logging.info(
            f"Cell assignment: mean Δ={dist_deg.mean():.5f}°  max Δ={dist_deg.max():.5f}°"
        )
        return cell_indices, mean_cf

    def _assign_cf_bins(self, mean_cf: np.ndarray) -> pd.Categorical:
        """Assign CF bin label to each turbine based on its annual mean CF."""
        return pd.cut(
            mean_cf,
            bins=self.cf_bin_edges,
            labels=self.cf_bin_labels,
            right=False,
            include_lowest=True,
        )

    # =========================================================================
    # Profile extraction
    # =========================================================================

    def _extract_year_profiles(
        self,
        year_np: np.ndarray,
        source_year: int,
        cell_indices: np.ndarray,
    ) -> List[Dict]:
        """
        Extract 8760-hour CF profiles for each turbine from a pre-loaded year array.

        year_np: shape (8760, lat, lon), already loaded into RAM by _process_rcp.

        Deduplicates by cell so each unique cell's time series is indexed only
        once, then distributed to all turbines sharing that cell.

        Returns:
            List of dicts with keys: turbine_id, profile
        """
        # Deduplicate cells — convert flat KDTree indices to (row, col)
        n_lons = year_np.shape[2]
        unique_cells, inverse = np.unique(cell_indices, return_inverse=True)
        unique_rows = unique_cells // n_lons
        unique_cols = unique_cells %  n_lons
        n_unique = len(unique_cells)

        # Numpy fancy indexing: (n_unique, 8760)
        profiles_matrix = year_np[:, unique_rows, unique_cols].T

        # Build per-turbine records
        records = []
        nan_turbines = []
        for i, row in enumerate(self.turbine_placements.itertuples(index=True)):
            profile = profiles_matrix[inverse[i]].astype(float)  # (8760,)
            if DIAGNOSE_MISSING_PROFILES and np.all(np.isnan(profile)):
                nan_turbines.append({
                    "turbine_id": row.Index,
                    "node_id":    getattr(row, "node_id", None),
                    "cell_idx":   int(unique_cells[inverse[i]]),
                })
            records.append({
                "turbine_id": row.Index,
                "profile":    profile,
                "node_id":    getattr(row, "node_id", None),
            })

        if DIAGNOSE_MISSING_PROFILES:
            nan_cells = int(np.all(np.isnan(profiles_matrix), axis=1).sum())
            if nan_cells:
                logging.warning(
                    f"  year {source_year}: {nan_cells}/{n_unique} unique zarr cells are "
                    f"ALL-NaN — zarr source data missing for those cells in this year"
                )
            if nan_turbines:
                node_ids = sorted(set(t["node_id"] for t in nan_turbines if t["node_id"] is not None))
                logging.warning(
                    f"  year {source_year}: {len(nan_turbines)} turbine(s) have ALL-NaN profiles "
                    f"(will produce NaN output). Affected nodes: {node_ids}"
                )
                for t in nan_turbines:
                    logging.warning(
                        f"    turbine_id={t['turbine_id']}  node_id={t['node_id']}  "
                        f"cell_flat_idx={t['cell_idx']}"
                    )

        logging.info(f"Extracted {len(records)} turbine profiles for zarr year {source_year}")
        return records

    # =========================================================================
    # CF-bin aggregation
    # =========================================================================

    def _aggregate_by_node_cf_bin(
        self,
        turbine_records: List[Dict],
        cf_bins: pd.Categorical,
    ) -> Dict:
        """
        Group turbines by (node_id, cf_bin) and compute mean hourly profile + summary stats.

        Returns:
            {(node_id, cf_bin): {N, P, CF_mean, E_ann, hourly_profile}}
        """
        grouped: Dict[tuple, List[np.ndarray]] = defaultdict(list)

        for i, record in enumerate(turbine_records):
            cf_bin  = cf_bins[i]
            node_id = record.get("node_id")
            if pd.isna(cf_bin) or node_id is None or (isinstance(node_id, float) and np.isnan(node_id)):
                continue
            grouped[(str(node_id), str(cf_bin))].append(record["profile"])

        result = {}
        for (node_id, cf_bin), profiles in grouped.items():
            n = len(profiles)
            profiles_arr   = np.array(profiles)        # (N, 8760)
            hourly_profile = np.mean(profiles_arr, axis=0)
            cf_mean        = float(np.mean(hourly_profile))
            total_P        = n * self.turbine_capacity_mw
            E_ann          = float(np.sum(hourly_profile) * total_P / 1e3)  # GWh

            result[(node_id, cf_bin)] = {
                "N":              float(n),
                "P":              total_P,
                "CF_mean":        cf_mean,
                "E_ann":          E_ann,
                "hourly_profile": hourly_profile,
            }

        n_nodes = len(set(k[0] for k in result))
        logging.info(
            f"Aggregated {len(turbine_records)} turbines into {len(result)} (node, bin) groups "
            f"across {n_nodes} nodes"
        )
        return result

    # =========================================================================
    # NetCDF output
    # =========================================================================

    def _save_node_dict_netcdf_multi_year(
        self, year_results: Dict[int, Dict], base_name: str
    ) -> None:
        """
        Save node/CF-bin data for all years to a single NetCDF.

        Dimensions:
          N, P            : (node, bin)          — turbine count / capacity, year-invariant
          CF_mean, E_ann  : (node, year, bin)     — energy stats vary per year
          hourly_profile  : (node, year, time, bin)

        Coordinates:
          node : Nexus-E node IDs (strings)
          year : Nexus-E scenario years (int, e.g. 2030 / 2040 / 2050)
          time : hour-of-year index 0..8759
          bin  : CF-bin labels (cat1..cat5)
        """
        output_dir = self.config["paths"]["node_nc_dir"]
        os.makedirs(output_dir, exist_ok=True)
        nc_path = os.path.join(output_dir, f"node_dict_{base_name}.nc")

        cf_bin_to_idx = {label: i for i, label in enumerate(self.cf_bin_labels)}

        nexus_years  = sorted(year_results.keys())
        year_to_idx  = {yr: i for i, yr in enumerate(nexus_years)}
        n_years      = len(nexus_years)

        # Union of all node IDs across all years
        all_node_ids = sorted(
            set(k[0] for yr_dict in year_results.values() for k in yr_dict.keys())
        )
        node_to_idx = {nid: i for i, nid in enumerate(all_node_ids)}
        n_nodes     = len(all_node_ids)

        N_arr    = np.full((n_nodes, self.n_bins), np.nan)
        P_arr    = np.full((n_nodes, self.n_bins), np.nan)
        CF_arr   = np.full((n_nodes, n_years, self.n_bins), np.nan)
        E_arr    = np.full((n_nodes, n_years, self.n_bins), np.nan)
        prof_arr = np.full((n_nodes, n_years, self.n_hours, self.n_bins), np.nan)

        for nexus_year, node_cf_bin_dict in year_results.items():
            yi = year_to_idx[nexus_year]
            for (node_id, cf_bin), m in node_cf_bin_dict.items():
                ni = node_to_idx.get(node_id)
                bi = cf_bin_to_idx.get(cf_bin)
                if ni is None or bi is None:
                    continue
                N_arr[ni, bi]             = m["N"]   # overwritten each year — value is identical
                P_arr[ni, bi]             = m["P"]
                CF_arr[ni, yi, bi]        = m["CF_mean"]
                E_arr[ni, yi, bi]         = m["E_ann"]
                prof_arr[ni, yi, :, bi]   = m["hourly_profile"]

        ds = xr.Dataset(
            data_vars={
                "N":              (["node", "bin"],            N_arr),
                "P":              (["node", "bin"],            P_arr),
                "CF_mean":        (["node", "year", "bin"],    CF_arr),
                "E_ann":          (["node", "year", "bin"],    E_arr),
                "hourly_profile": (["node", "year", "time", "bin"], prof_arr),
            },
            coords={
                "node": all_node_ids,
                "year": nexus_years,
                "bin":  self.cf_bin_labels,
                "time": np.arange(self.n_hours),
            },
        )

        ds.attrs.update({
            "title":               "Wind energy data by CF bin (climate scenarios)",
            "description":         (
                "Aggregated wind energy profiles and metrics per node, "
                "Nexus-E scenario year, and CF bin"
            ),
            "placement_name":      base_name,
            "created":             pd.Timestamp.now().isoformat(),
            "source":              "wind_node_nc_climate",
            "turbine_capacity_MW": self.turbine_capacity_mw,
            "cf_bin_edges":        str(self.cf_bin_edges),
            "cf_bin_labels":       str(self.cf_bin_labels),
            "nexus_years":         str(nexus_years),
        })
        ds["N"].attrs             = {"long_name": "Number of turbines",            "units": "count"}
        ds["P"].attrs             = {"long_name": "Installed capacity",            "units": "MW"}
        ds["CF_mean"].attrs       = {"long_name": "Mean capacity factor",          "units": "dimensionless"}
        ds["E_ann"].attrs         = {"long_name": "Annual energy production",      "units": "GWh"}
        ds["hourly_profile"].attrs = {"long_name": "Hourly capacity factor profile", "units": "dimensionless"}
        ds["year"].attrs          = {"long_name": "Nexus-E scenario year"}
        ds["time"].attrs          = {"long_name": "Hour of year (0-indexed)",      "units": "hours"}
        ds["bin"].attrs           = {"long_name": "CF bin label"}

        encoding = {
            var: {"zlib": True, "complevel": 4, "shuffle": True} for var in ds.data_vars
        }
        ds.to_netcdf(nc_path, encoding=encoding)
        ds.close()
        logging.info(f"Saved NC ({n_nodes} nodes, {n_years} years): {nc_path}")

    # =========================================================================
    # Nexus-E CSV output
    # =========================================================================

    def _save_nexus_csv(self, year_results: Dict[int, Dict], base_name: str) -> None:
        """
        Export all years to a single CSV for Nexus-E.

        One row per (node_id, year, cf_bin).
        Columns: node_id, year, cf_bin, N, P_MW, CF_mean, E_ann_GWh, h0001..h8760
        """
        output_dir = self.config["paths"]["node_nc_dir"]
        os.makedirs(output_dir, exist_ok=True)
        csv_path = os.path.join(output_dir, f"wind_nexus_{base_name}.csv")

        hour_cols = [f"h{h + 1:04d}" for h in range(self.n_hours)]
        rows = []

        for nexus_year in sorted(year_results.keys()):
            node_cf_bin_dict = year_results[nexus_year]
            for (node_id, cf_bin), m in sorted(node_cf_bin_dict.items()):
                row = {
                    "node_id":    node_id,
                    "year":       nexus_year,
                    "cf_bin":     cf_bin,
                    "N":          int(m["N"]),
                    "P_MW":       round(float(m["P"]), 4),
                    "CF_mean":    round(float(m["CF_mean"]), 6),
                    "E_ann_GWh":  round(float(m["E_ann"]), 4),
                }
                for h, val in enumerate(m["hourly_profile"]):
                    row[hour_cols[h]] = round(float(val), 6)
                rows.append(row)

        df = pd.DataFrame(rows)
        df.to_csv(csv_path, index=False)
        logging.info(
            f"Saved Nexus-E CSV ({len(df)} rows, {len(sorted(year_results))} years): {csv_path}"
        )

    # =========================================================================
    # Validation output
    # =========================================================================

    def _save_validation_report(
        self,
        placement_name: str,
        mean_cf: np.ndarray,
        cf_bins: pd.Categorical,
        year_results: Dict[int, Dict],
    ) -> None:
        """Save one validation Excel per placement (all years combined).

        Sheets:
          turbines — one row per turbine: turbine_id, node_id, cf_mean, cf_bin
                     (year-invariant; mean_cf is the long-run TIF mean)
          summary  — one row per (year, node_id, cf_bin): N, P_MW, CF_mean, E_GWh
                     (year-specific values from the actual climate time series)
        """
        validation_dir = self.config["paths"]["node_nc_validation_dir"]
        os.makedirs(validation_dir, exist_ok=True)
        report_path = os.path.join(validation_dir, f"validation_{placement_name}.xlsx")

        # --- turbines sheet (year-invariant) ---
        df_turbines = pd.DataFrame(
            {
                "turbine_id": self.turbine_placements.index,
                "node_id":    self.turbine_placements["node_id"].values if "node_id" in self.turbine_placements.columns else np.nan,
                "cf_mean":    mean_cf,
                "cf_bin":     cf_bins.astype(str),
            }
        )

        # --- summary sheet (one row per year × node × cf_bin) ---
        summary_rows = []
        for nexus_year in sorted(year_results.keys()):
            for (node_id, cf_bin), m in sorted(year_results[nexus_year].items()):
                summary_rows.append({
                    "year":    nexus_year,
                    "node_id": node_id,
                    "cf_bin":  cf_bin,
                    "N":       int(m["N"]),
                    "P_MW":    round(float(m["P"]), 2),
                    "CF_mean": round(float(m["CF_mean"]), 4),
                    "E_GWh":   round(float(m["E_ann"]), 2),
                })
        df_summary = pd.DataFrame(summary_rows)

        with pd.ExcelWriter(report_path, engine="openpyxl") as writer:
            df_turbines.to_excel(writer, sheet_name="turbines", index=False)
            df_summary.to_excel(writer, sheet_name="summary", index=False)

        logging.info(f"Saved validation: {report_path}")

    # =========================================================================
    # Summary across all NC files
    # =========================================================================

    def _create_summary_all_datasets(self) -> None:
        """Load all node_dict_*.nc files and write an Excel summary (one row per node/year/bin)."""
        output_dir = self.config["paths"]["node_nc_dir"]
        validation_dir = self.config["paths"]["node_nc_validation_dir"]

        nc_files = sorted(Path(output_dir).glob("node_dict_*.nc"))
        if not nc_files:
            logging.warning(f"No NC files found in {output_dir}")
            return
        allowed_masks = self.config.get("processing", {}).get("placement_masks")
        if allowed_masks:
            nc_files = [
                f for f in nc_files
                if any(
                    f.stem.startswith(f"node_dict_{m}_")           # rcp26/rcp85 placement
                    or f.stem.startswith(f"node_dict_combined_{m}_")  # combined placement
                    for m in allowed_masks
                )
            ]
            logging.info(f"placement_masks filter: {len(nc_files)} NC file(s) selected for summary")

        logging.info(f"Creating summary from {len(nc_files)} NC files...")
        rows = []

        # Map bin label → display label
        bin_display = dict(zip(self.cf_bin_labels, self.cf_bin_display_labels))

        for nc_file in nc_files:
            dataset_name = nc_file.stem.replace("node_dict_", "")
            ds = xr.open_dataset(nc_file, decode_timedelta=False)
            has_year_dim = "year" in ds.dims

            for node_id in ds.coords["node"].values:
                years = ds.coords["year"].values if has_year_dim else [None]
                for year in years:
                    for bin_label in ds.coords["bin"].values:
                        cf_range = bin_display.get(str(bin_label), str(bin_label))
                        N_total = float(ds["N"].sel(node=node_id, bin=bin_label).values)
                        P_total = float(ds["P"].sel(node=node_id, bin=bin_label).values)
                        if has_year_dim and year is not None:
                            CF_w    = float(ds["CF_mean"].sel(node=node_id, year=year, bin=bin_label).values)
                            E_total = float(ds["E_ann"].sel(node=node_id, year=year, bin=bin_label).values) / 1000
                        else:
                            CF_w    = float(ds["CF_mean"].sel(node=node_id, bin=bin_label).values)
                            E_total = float(ds["E_ann"].sel(node=node_id, bin=bin_label).values) / 1000
                        rows.append({
                            "dataset":    dataset_name,
                            "node_id":    node_id,
                            "year":       int(year) if year is not None else None,
                            "cf_range":   cf_range,
                            "N":          N_total,
                            "P_MW":       P_total,
                            "E_ann_TWh":  round(E_total, 2),
                            "CF_mean":    round(CF_w, 4) if not np.isnan(CF_w) else np.nan,
                        })
            ds.close()

        df = pd.DataFrame(rows)
        os.makedirs(validation_dir, exist_ok=True)
        summary_path = os.path.join(
            validation_dir,
            f"summary_all_datasets_{pd.Timestamp.now().strftime('%Y-%m-%d')}.xlsx",
        )
        df.to_excel(summary_path, index=False)
        logging.info(f"Saved summary: {summary_path}")


# =============================================================================
# Entry point
# =============================================================================

def main(overrides: dict = None):
    processor = NodeDictClimate()
    if overrides:
        _deep_merge(processor.config, overrides)
        # Re-apply settings cached in __init__ before overrides were merged
        perf = processor.config.get("performance", {})
        processor.available_ram_gb = perf.get("available_ram_gb", processor.available_ram_gb)
        dask_threads = perf.get("dask_threads", 0)
        if dask_threads > 0:
            dask.config.set(scheduler="threads", num_workers=dask_threads)
        processor.turbine_capacity_mw = processor.config.get("processing", {}).get(
            "turbine_capacity_MW", processor.turbine_capacity_mw
        )
    _resolve_strgrid_paths(processor.config)
    processor.process()


if __name__ == "__main__":
    main()
