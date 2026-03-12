"""
Module: wind_node_nc_climate
Author: Jara Spaete
Created: 2026-03-12

Description:
Creates node-level wind energy NetCDF files from climate scenario CF time series.

Follows the same class-based structure as wind_node_nc in s2z_BIO2NexusE.

Key differences from s2z_BIO2NexusE:
- Profile source: climate zarr datasets (per RCP/year), not municipality WIND-TOPO NetCDF.
- Profile assignment: nearest zarr grid cell per turbine location (KDTree on lat/lon).
- Year handling: YEAR_MAP maps Nexus-E scenario years → available zarr years.
- No CF-profile matching step: actual climate time series are used directly.

Year mapping (zarr_year → nexus_year):
    rcp26: {2030: 2030,  2039: 2040,  2050: 2050}
    rcp85: {2030: 2030,  2042: 2040,  2048: 2050}

Data flow (per RCP, per placement GeoJSON):
1. Load zarr lazily, crop to Switzerland (WindTopo NC bounds), apply coord shift.
2. Compute annual mean CF over all available time → used for CF-bin assignment.
3. Build KDTree from flattened zarr lat/lon grid.
4. For each turbine: find nearest zarr cell → store cell index + mean CF.
5. Assign CF bin (cat1–cat5) based on annual mean CF.
6. For each year pair (zarr_year, nexus_year) in YEAR_MAP[rcp]:
   a. Select zarr year slice, strip leap day if present → 8760h profiles.
   b. Extract profiles for all unique cells at once, distribute to turbines.
   c. Group by (node, cf_bin), compute capacity-weighted mean profile.
   d. Save as NetCDF: node_dict_{placement_name}_{rcp}_{nexus_year}.nc
   e. Save per-year validation Excel.
7. Optionally create an Excel summary across all output NC files.

Configuration: modules_playlist/wind_node_nc.toml
"""

import os
import logging
import pickle
import numpy as np
import pandas as pd
import geopandas as gpd
import xarray as xr
import rioxarray as rxr
from pathlib import Path
from scipy.spatial import KDTree
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib


# =============================================================================
# Year mapping: zarr_year → nexus_year
# (TOML does not support integer keys, so this is kept as a Python constant)
# =============================================================================

YEAR_MAP: Dict[str, Dict[int, int]] = {
    "rcp26": {2030: 2030, 2039: 2040, 2050: 2050},
    "rcp85": {2030: 2030, 2042: 2040, 2048: 2050},
}


# =============================================================================
# Configuration
# =============================================================================

def load_config(config_path: Optional[str] = None) -> Dict:
    if config_path is None:
        config_path = Path(__file__).parent / "modules_playlist" / "wind_node_nc.toml"
    config_path = Path(config_path)
    if not config_path.exists():
        raise FileNotFoundError(f"Config not found: {config_path}")
    with open(config_path, "rb") as f:
        return tomllib.load(f)


DEFAULT_CONFIG = load_config()

_log_level = DEFAULT_CONFIG.get("processing", {}).get("log_level", "INFO")
logging.basicConfig(
    level=getattr(logging, _log_level),
    format="%(asctime)s - %(levelname)s - %(message)s",
)


# =============================================================================
# Main Class
# =============================================================================

class NodeDictClimate:
    """
    Create node-level wind energy NetCDF from climate zarr CF time series.

    For each RCP scenario and turbine placement GeoJSON:
    - Each turbine is assigned to its nearest zarr grid cell.
    - Turbines are binned by annual mean CF.
    - For each Nexus-E year, 8760h hourly profiles are extracted and
      aggregated to node level by CF bin.
    - Output is saved as NetCDF in the same format as s2z_BIO2NexusE wind_node_nc.

    Example:
        >>> processor = NodeDictClimate()
        >>> processor.process()
    """

    def __init__(self, config_path: Optional[str] = None):
        self.config = load_config(config_path) if config_path else DEFAULT_CONFIG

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

        self.turbine_capacity_mw = self.config["processing"].get("turbine_capacity_MW", 2.35)

        self.mun_to_node: Optional[Dict] = None
        self.turbine_placements: Optional[gpd.GeoDataFrame] = None

        logging.info("Initialized NodeDictClimate processor")
        logging.info(f"Turbine capacity: {self.turbine_capacity_mw:.2f} MW")
        logging.info(f"CF bin edges: {self.cf_bin_edges}")

    def process(self) -> None:
        """Run the complete pipeline for all configured RCP scenarios."""
        rcp_scenarios = self.config.get("rcps", {}).get("scenarios", ["rcp26"])

        self._load_mun_to_node_mapping()

        for rcp in rcp_scenarios:
            logging.info("=" * 70)
            logging.info(f"Processing RCP: {rcp}")
            logging.info("=" * 70)
            self._process_rcp(rcp)

        if self.config.get("processing", {}).get("create_summary", True):
            self._create_summary_all_datasets()

    # =========================================================================
    # RCP-level processing
    # =========================================================================

    def _process_rcp(self, rcp: str) -> None:
        """Load zarr for one RCP, then process each placement GeoJSON."""
        # 1. Load zarr, crop, align
        da = self._load_zarr_aligned(rcp)

        # 2. Annual mean CF (for bin assignment)
        logging.info("Computing annual mean CF across all years...")
        da_mean = da.mean("time").compute()
        logging.info("Done.")

        # 3. Build KDTree from flattened zarr grid
        zarr_lats = da_mean["lat"].values
        zarr_lons = da_mean["lon"].values
        lon_grid, lat_grid = np.meshgrid(zarr_lons, zarr_lats)
        flat_lats = lat_grid.ravel()
        flat_lons = lon_grid.ravel()
        da_mean_flat = da_mean.values.ravel()
        kdtree = KDTree(np.column_stack([flat_lats, flat_lons]))
        logging.info(f"KDTree built from {len(flat_lats)} zarr grid cells")

        # 4. Discover placement GeoJSON files
        folder_placement = Path(self.config["paths"]["folder_placement"])
        geojson_files = sorted(folder_placement.glob(f"*{rcp}*.geojson"))
        if not geojson_files:
            geojson_files = sorted(folder_placement.glob("*.geojson"))
        if not geojson_files:
            logging.warning(f"No GeoJSON files found in {folder_placement}")
            return

        logging.info(f"Found {len(geojson_files)} placement file(s) for {rcp}")

        year_map = YEAR_MAP[rcp]  # {zarr_year: nexus_year}

        for geojson_file in geojson_files:
            placement_name = geojson_file.stem.replace("turbine_placement_", "")
            logging.info("=" * 60)
            logging.info(f"Placement: {placement_name}")

            self._load_turbine_placements(str(geojson_file))

            # Assign turbines to zarr cells
            cell_indices, mean_cf = self._assign_zarr_cells(
                kdtree, flat_lats, flat_lons, da_mean_flat
            )

            # CF bins from annual mean
            cf_bins = self._assign_cf_bins(mean_cf)

            # Process each year
            for zarr_year, nexus_year in year_map.items():
                logging.info(f"  zarr year {zarr_year} → Nexus-E year {nexus_year}")

                turbine_records = self._extract_year_profiles(
                    da, zarr_year, cell_indices, flat_lats, flat_lons
                )

                node_dict = self._aggregate_to_node_level(turbine_records, cf_bins)

                output_name = f"{placement_name}_{rcp}_{nexus_year}"
                self._save_node_dict_netcdf(node_dict, output_name)
                self._save_validation_report(output_name, mean_cf, cf_bins)

            logging.info(f"Completed: {placement_name}")

    # =========================================================================
    # Data loading
    # =========================================================================

    def _load_zarr_aligned(self, rcp: str) -> xr.DataArray:
        """Load zarr for RCP, crop to Switzerland, apply coordinate shift."""
        paths = self.config["paths"]
        var_name = self.config["processing"].get("zarr_var_name", "E-92_2350")
        zarr_path = os.path.join(paths["zarr_dir"], f"wind_power_{rcp}.zarr")

        logging.info(f"Loading zarr: {zarr_path}")
        ds = xr.open_zarr(zarr_path, chunks="auto")
        da = ds[var_name]

        # Crop to Switzerland
        lat_min, lat_max, lon_min, lon_max = self._get_windtopo_bounds()
        lats = da["lat"].values
        if lats[0] > lats[-1]:
            da = da.sel(lat=slice(lat_max, lat_min), lon=slice(lon_min, lon_max))
        else:
            da = da.sel(lat=slice(lat_min, lat_max), lon=slice(lon_min, lon_max))
        logging.info(f"Shape after CH crop: {da.shape}")

        # Coordinate shift
        historic_cf_tif = paths.get("historic_cf_tif", "")
        if historic_cf_tif and Path(historic_cf_tif).exists():
            da = self._apply_coord_shift(da, historic_cf_tif)
        else:
            logging.warning("historic_cf_tif not found — skipping coordinate shift")

        return da

    def _get_windtopo_bounds(self) -> Tuple[float, float, float, float]:
        """Read coordinate metadata from WindTopo NC to derive CH bounding box."""
        path = self.config["paths"]["wind_topo_nc"]
        ds = xr.open_dataset(path, chunks=None)
        lat_name = "lat" if "lat" in ds.coords else "y"
        lon_name = "lon" if "lon" in ds.coords else "x"
        lat_vals = ds[lat_name].values
        lon_vals = ds[lon_name].values
        ds.close()
        buf = 0.1
        return (
            float(np.nanmin(lat_vals)) - buf,
            float(np.nanmax(lat_vals)) + buf,
            float(np.nanmin(lon_vals)) - buf,
            float(np.nanmax(lon_vals)) + buf,
        )

    @staticmethod
    def _apply_coord_shift(da: xr.DataArray, historic_cf_tif_path: str) -> xr.DataArray:
        """Shift zarr coordinates to align with the historic CF TIF pixel grid."""
        da_ref = rxr.open_rasterio(historic_cf_tif_path, masked=True).squeeze()
        da_ref = da_ref.rio.write_crs("EPSG:4326", inplace=False)
        tf = da_ref.rio.transform()
        resx, resy = tf.a, tf.e
        ul_lon_ref = tf.c + resx / 2.0
        ul_lat_ref = tf.f + resy / 2.0
        lon0 = float(da["lon"].values[0])
        lat0 = float(da["lat"].values[0])
        dlon = ul_lon_ref - lon0
        dlat = ul_lat_ref - lat0
        logging.info(f"Coord shift: Δlon={dlon:.8f}  Δlat={dlat:.8f}")
        return da.assign_coords(
            lon=("lon", da["lon"].values + dlon),
            lat=("lat", da["lat"].values + dlat),
        )

    def _load_turbine_placements(self, geojson_path: str) -> None:
        """Load placement GeoJSON and ensure EPSG:4326."""
        self.turbine_placements = gpd.read_file(geojson_path)
        if self.turbine_placements.crs.to_string() != "EPSG:4326":
            self.turbine_placements = self.turbine_placements.to_crs("EPSG:4326")
        logging.info(
            f"Loaded {len(self.turbine_placements)} turbines from {Path(geojson_path).name}"
        )

    def _load_mun_to_node_mapping(self) -> None:
        """Load municipality → node mapping pickle."""
        node_file = self.config["paths"]["node_mapping_file"]
        with open(node_file, "rb") as f:
            self.mun_to_node = pickle.load(f)
        logging.info(f"Loaded municipality→node mapping for {len(self.mun_to_node)} municipalities")

    # =========================================================================
    # Zarr cell assignment
    # =========================================================================

    def _assign_zarr_cells(
        self,
        kdtree: KDTree,
        flat_lats: np.ndarray,
        flat_lons: np.ndarray,
        da_mean_flat: np.ndarray,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """
        For each turbine find the nearest zarr grid cell (KDTree on lat/lon).

        Returns:
            cell_indices:  flat zarr-grid index per turbine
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
        da: xr.DataArray,
        zarr_year: int,
        cell_indices: np.ndarray,
        flat_lats: np.ndarray,
        flat_lons: np.ndarray,
    ) -> List[Dict]:
        """
        Extract 8760-hour CF profiles for each turbine's assigned zarr cell.

        Deduplicates by cell so each unique cell's time series is fetched only
        once, then distributed to all turbines sharing that cell.

        Returns:
            List of dicts with keys: turbine_id, municipality, node, profile
        """
        # Select year slice
        da_year = da.sel(time=slice(f"{zarr_year}-01-01", f"{zarr_year}-12-31"))
        if da_year.time.size == 0:
            raise ValueError(f"Year {zarr_year} not found in zarr dataset")

        # Deduplicate cells
        unique_cells, inverse = np.unique(cell_indices, return_inverse=True)
        unique_lats = flat_lats[unique_cells]
        unique_lons = flat_lons[unique_cells]
        n_unique = len(unique_cells)

        lats_da = xr.DataArray(unique_lats, dims=("cell",), coords={"cell": np.arange(n_unique)})
        lons_da = xr.DataArray(unique_lons, dims=("cell",), coords={"cell": np.arange(n_unique)})

        # dims: (time, cell) — compute triggers dask
        da_cells = da_year.sel(lat=lats_da, lon=lons_da, method="nearest").compute()

        # Strip Feb 29 (leap year) to get exactly 8760h
        if da_cells.time.size == 8784:
            time_idx = pd.DatetimeIndex(da_cells.time.values)
            not_feb29 = ~((time_idx.month == 2) & (time_idx.day == 29))
            da_cells = da_cells.isel(time=not_feb29)

        if da_cells.time.size != 8760:
            raise ValueError(
                f"Unexpected profile length {da_cells.time.size} for year {zarr_year}"
            )

        # Profiles matrix: (n_unique_cells, 8760)
        profiles_matrix = da_cells.values.T  # transpose: (cell, time)

        # Build per-turbine records
        records = []
        for i, row in enumerate(self.turbine_placements.itertuples(index=True)):
            municipality = getattr(row, "municipality", None)
            node = self.mun_to_node.get(municipality) if municipality else None
            profile = profiles_matrix[inverse[i]].astype(float)  # (8760,)
            records.append(
                {
                    "turbine_id": row.Index,
                    "municipality": municipality,
                    "node": node,
                    "profile": profile,
                }
            )

        logging.info(f"Extracted {len(records)} turbine profiles for zarr year {zarr_year}")
        return records

    # =========================================================================
    # Node-level aggregation
    # =========================================================================

    def _aggregate_to_node_level(
        self,
        turbine_records: List[Dict],
        cf_bins: pd.Categorical,
    ) -> Dict:
        """
        Group turbines by (node, cf_bin) and compute capacity-weighted mean
        hourly profile plus summary statistics.

        Returns:
            node_dict: {node: {cf_bin: {N, P, CF_mean, E_ann, hourly_profile}}}
        """
        grouped: Dict[str, Dict[str, List[np.ndarray]]] = defaultdict(
            lambda: defaultdict(list)
        )

        for i, record in enumerate(turbine_records):
            node = record["node"]
            if node is None:
                continue
            cf_bin = cf_bins.iloc[i]
            if pd.isna(cf_bin):
                continue
            grouped[node][str(cf_bin)].append(record["profile"])

        node_dict = {}
        for node, bins_data in grouped.items():
            node_dict[node] = {}
            for cf_bin, profiles in bins_data.items():
                n = len(profiles)
                profiles_arr = np.array(profiles)        # (N, 8760)
                hourly_profile = np.mean(profiles_arr, axis=0)
                cf_mean = float(np.mean(hourly_profile))
                total_P = n * self.turbine_capacity_mw
                E_ann = float(np.sum(hourly_profile) * total_P / 1e3)  # GWh

                node_dict[node][cf_bin] = {
                    "N": float(n),
                    "P": total_P,
                    "CF_mean": cf_mean,
                    "E_ann": E_ann,
                    "hourly_profile": hourly_profile,
                }

        logging.info(f"Aggregated to {len(node_dict)} nodes")
        return node_dict

    # =========================================================================
    # NetCDF output  (identical format to s2z_BIO2NexusE wind_node_nc.py)
    # =========================================================================

    def _save_node_dict_netcdf(self, node_dict: Dict, placement_name: str) -> None:
        """Save node-level data to NetCDF using the same schema as BIO2NexusE."""
        output_dir = self.config["paths"]["output_dir"]
        os.makedirs(output_dir, exist_ok=True)
        nc_path = os.path.join(output_dir, f"node_dict_{placement_name}.nc")

        nodes = sorted(node_dict.keys())
        n_nodes = len(nodes)
        cf_bin_to_idx = {label: i for i, label in enumerate(self.cf_bin_labels)}

        N_arr = np.full((n_nodes, self.n_bins), np.nan)
        P_arr = np.full((n_nodes, self.n_bins), np.nan)
        CF_arr = np.full((n_nodes, self.n_bins), np.nan)
        E_arr = np.full((n_nodes, self.n_bins), np.nan)
        prof_arr = np.full((n_nodes, self.n_hours, self.n_bins), np.nan)

        for ni, node in enumerate(nodes):
            for cf_bin, m in node_dict[node].items():
                bi = cf_bin_to_idx.get(cf_bin)
                if bi is None:
                    continue
                N_arr[ni, bi] = m["N"]
                P_arr[ni, bi] = m["P"]
                CF_arr[ni, bi] = m["CF_mean"]
                E_arr[ni, bi] = m["E_ann"]
                prof_arr[ni, :, bi] = m["hourly_profile"]

        ds = xr.Dataset(
            data_vars={
                "N":              (["node", "bin"], N_arr),
                "P":              (["node", "bin"], P_arr),
                "CF_mean":        (["node", "bin"], CF_arr),
                "E_ann":          (["node", "bin"], E_arr),
                "hourly_profile": (["node", "time", "bin"], prof_arr),
            },
            coords={
                "node": nodes,
                "bin":  np.arange(self.n_bins),
                "time": np.arange(self.n_hours),
            },
        )

        ds.attrs.update(
            {
                "title":              "Node-level wind energy data (climate scenarios)",
                "description":        "Aggregated wind energy profiles and metrics by node and CF bin",
                "placement_name":     placement_name,
                "created":            pd.Timestamp.now().isoformat(),
                "source":             "wind_node_nc_climate",
                "turbine_capacity_MW": self.turbine_capacity_mw,
                "cf_bin_edges":       str(self.cf_bin_edges),
                "cf_bin_labels":      str(self.cf_bin_labels),
            }
        )
        ds["N"].attrs = {"long_name": "Number of turbines", "units": "count"}
        ds["P"].attrs = {"long_name": "Installed capacity", "units": "MW"}
        ds["CF_mean"].attrs = {"long_name": "Mean capacity factor", "units": "dimensionless"}
        ds["E_ann"].attrs = {"long_name": "Annual energy production", "units": "GWh"}
        ds["hourly_profile"].attrs = {
            "long_name": "Hourly capacity factor profile", "units": "dimensionless"
        }

        encoding = {
            var: {"zlib": True, "complevel": 4, "shuffle": True} for var in ds.data_vars
        }
        ds.to_netcdf(nc_path, encoding=encoding)
        ds.close()
        logging.info(f"Saved: {nc_path}")

    # =========================================================================
    # Validation output
    # =========================================================================

    def _save_validation_report(
        self,
        placement_name: str,
        mean_cf: np.ndarray,
        cf_bins: pd.Categorical,
    ) -> None:
        """Save turbine-level and summary Excel report for one placement/year."""
        validation_dir = self.config["paths"]["validation_dir"]
        os.makedirs(validation_dir, exist_ok=True)
        report_path = os.path.join(validation_dir, f"validation_{placement_name}.xlsx")

        municipalities = (
            self.turbine_placements["municipality"].values
            if "municipality" in self.turbine_placements.columns
            else ["N/A"] * len(self.turbine_placements)
        )

        df_turbines = pd.DataFrame(
            {
                "turbine_id":   self.turbine_placements.index,
                "municipality": municipalities,
                "cf_mean":      mean_cf,
                "cf_bin":       cf_bins.astype(str),
            }
        )

        df_summary = (
            df_turbines.groupby("cf_bin")
            .agg(N=("turbine_id", "count"), cf_mean=("cf_mean", "mean"))
            .reset_index()
        )
        df_summary["P_MW"] = df_summary["N"] * self.turbine_capacity_mw
        df_summary["E_GWh"] = (
            df_summary["N"] * df_summary["cf_mean"] * 8760 * self.turbine_capacity_mw / 1e3
        )

        with pd.ExcelWriter(report_path, engine="openpyxl") as writer:
            df_turbines.to_excel(writer, sheet_name="turbines", index=False)
            df_summary.to_excel(writer, sheet_name="summary", index=False)

        logging.info(f"Saved validation: {report_path}")

    # =========================================================================
    # Summary across all NC files
    # =========================================================================

    def _create_summary_all_datasets(self) -> None:
        """Load all node_dict_*.nc files and write an Excel summary."""
        output_dir = self.config["paths"]["output_dir"]
        validation_dir = self.config["paths"]["validation_dir"]

        nc_files = sorted(Path(output_dir).glob("node_dict_*.nc"))
        if not nc_files:
            logging.warning(f"No NC files found in {output_dir}")
            return

        logging.info(f"Creating summary from {len(nc_files)} NC files...")
        rows = []

        for nc_file in nc_files:
            placement_name = nc_file.stem.replace("node_dict_", "")
            ds = xr.open_dataset(nc_file)

            for bi in range(self.n_bins):
                cf_label = self.cf_bin_display_labels[bi]
                N_data = ds["N"].isel(bin=bi).values
                P_data = ds["P"].isel(bin=bi).values
                CF_data = ds["CF_mean"].isel(bin=bi).values
                E_data = ds["E_ann"].isel(bin=bi).values

                N_total = float(np.nansum(N_data))
                P_total = float(np.nansum(P_data))
                E_total = float(np.nansum(E_data)) / 1000   # GWh → TWh
                CF_w = (
                    float(np.nansum(CF_data * P_data) / P_total)
                    if P_total > 0 else np.nan
                )
                rows.append(
                    {
                        "dataset":    placement_name,
                        "cf_range":   cf_label,
                        "N":          N_total,
                        "P_MW":       P_total,
                        "E_ann_TWh":  round(E_total, 2),
                        "CF_mean":    round(CF_w, 4) if not np.isnan(CF_w) else np.nan,
                    }
                )
            ds.close()

        df = pd.DataFrame(rows)
        os.makedirs(validation_dir, exist_ok=True)
        summary_path = os.path.join(
            validation_dir,
            f"summary_all_datasets_{pd.Timestamp.now().strftime('%Y%m%d_%H%M%S')}.xlsx",
        )
        df.to_excel(summary_path, index=False)
        logging.info(f"Saved summary: {summary_path}")


# =============================================================================
# Entry point
# =============================================================================

def main():
    processor = NodeDictClimate()
    processor.process()


if __name__ == "__main__":
    main()
