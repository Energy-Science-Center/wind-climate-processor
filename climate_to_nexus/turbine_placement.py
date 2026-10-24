"""
Module: wind_turbine_placement_climate
Author: Jara Spaete
Created: 2026-03-12

Description:
Places wind turbines on combined land-use masks using per-RCP climate mean CF TIFs.

Follows the same class-based structure as wind_turbine_placement_v2 in s2z_BIO2NexusE.

Key differences from s2z_BIO2NexusE:
- CF raster is derived from climate capacity factor NC datasets (one mean TIF per RCP),
  not the historic WIND-TOPO TIF.
- Switzerland crop extent is determined from the WindTopo mask TIF bounds
  (no hardcoded bounding box).
- No public acceptance overlay.
- Processes all RCP scenarios defined in config.
- Masks are loaded from s2z_BIO2NexusE combined_masks folder.

Data flow (per RCP):
1. Derive Switzerland bounding box from WindTopo mask TIF.
2. Load capacity factor NC (zarr fallback), crop to CH extent, compute
   temporal mean CF, save as GeoTIFF (skipped if TIF already exists).
3. Reproject mean CF TIF to EPSG:2056.
4. For each mask .tif in placement_masks_dir:
   a. Align mask to CF raster grid.
   b. Filter cells by CF threshold.
   c. Greedy turbine placement (KDTree, min distance).
   d. Spatial-join to municipalities.
   e. Save GeoJSON + per-mask validation Excel.
5. Save combined validation Excel for the RCP.

Configuration: modules_playlist/wind_turbine_placement.toml
"""

import logging
import math
import os
from collections import defaultdict
import numpy as np
import pandas as pd
import geopandas as gpd
import xarray as xr
import rioxarray as rxr
from rasterio.enums import Resampling
from pathlib import Path
from pyproj import Transformer
from shapely.geometry import Point
from datetime import datetime
from typing import List, Optional, Tuple

from climate_to_nexus.capacity_factors import read_capacity_factors
from climate_to_nexus.cached_files import check_cached_file, write_tif_cache_settings
from climate_to_nexus.config import PipelineConfig
from climate_to_nexus.constants import (
    CF_BIN_DISPLAY_LABELS,
    CF_BIN_EDGES,
    CF_MEAN_MASK_GRID_TIF_FILE_NAME,
    CF_MEAN_TIF_FILE_NAME,
    COMBINED_PLACEMENT_NAME,
    HOURS_PER_YEAR,
    TURBINE_PLACEMENT_FILE_NAME,
    get_cf_bin,
)
from climate_to_nexus.switzerland_extent import crop_to_bounds, read_windtopo_bounds


# =============================================================================
# Configuration
# =============================================================================

# Time steps per chunk of the temporal mean of the CF NetCDF (memory only, no effect on the result).
CF_MEAN_TIME_CHUNK_SIZE = 500


# =============================================================================
# Main Class
# =============================================================================

class WindTurbinePlacement:
    """
    Place wind turbines on combined land-use masks using climate CF TIFs.

    For each RCP scenario defined in config:
    1. Prepare mean CF TIF (computed from capacity factor NC, cropped to Switzerland via WindTopo mask TIF).
    2. Load all .tif masks from placement_masks_dir.
    3. For each mask: greedy unconstrained turbine placement, municipality
       assignment, GeoJSON output and validation report.

    Example:
        >>> WindTurbinePlacement(config).process()
    """

    def __init__(self, config: PipelineConfig) -> None:
        self.config = config
        self.gdf_municipalities: Optional[gpd.GeoDataFrame] = None
        self.wind_raster: Optional[xr.DataArray] = None
        self.windtopo_valid_mask: Optional[xr.DataArray] = None
        self.all_gdfs: List[gpd.GeoDataFrame] = []
        self.all_summaries: List[pd.DataFrame] = []
        self.cf_bin_edges = list(CF_BIN_EDGES)
        self.cf_bin_display_labels = list(CF_BIN_DISPLAY_LABELS)
        logging.info("Initialized WindTurbinePlacement processor")

    def process(self) -> None:
        """Run the complete pipeline for all configured RCP scenarios."""
        rcps = self.config.processing.rcps

        self._load_municipalities()
        self._validate_mask_configuration()
        self._load_windtopo_data_mask()

        self._process_combined_placement(rcps)

        logging.info("=" * 70)
        logging.info("All RCP scenarios complete!")
        logging.info("=" * 70)

    def _process_combined_placement(self, rcps: List[str]) -> None:
        """
        Average the resampled CF TIFs across all RCP scenarios, run turbine
        placement on the result, and save outputs under the 'combined' label.
        """
        cf_mean_dir = Path(self.config.paths.capacity_factor_mean_tif_dir)
        combined_tif = cf_mean_dir / CF_MEAN_MASK_GRID_TIF_FILE_NAME.format(rcp=COMBINED_PLACEMENT_NAME)

        combined_settings = {
            "rcps": ",".join(rcps),
            **{f"source_{rcp}": str(self._get_cf_mean_settings(rcp)) for rcp in rcps},
        }
        if not check_cached_file(combined_tif, combined_settings, self.config.processing.recompute_cached_files):
            logging.info("Building combined (averaged) CF TIF ...")
            arrays = []
            for rcp in rcps:
                # Guarantee each per-RCP resampled TIF exists
                raw = self._get_or_prepare_climate_cf_tif(rcp)
                resampled = self._get_or_prepare_resampled_cf_tif(rcp, raw)
                da = rxr.open_rasterio(resampled, masked=True).squeeze("band", drop=True)
                arrays.append(da)

            if len(arrays) == 1:
                da_combined = arrays[0]
            else:
                da_combined = xr.concat(arrays, dim="rcp").mean(dim="rcp")
                da_combined = da_combined.rio.write_crs(arrays[0].rio.crs)

            cf_mean_dir.mkdir(parents=True, exist_ok=True)
            da_combined.rio.to_raster(str(combined_tif))
            write_tif_cache_settings(combined_tif, combined_settings)
            logging.info(f"Saved combined CF TIF: {combined_tif}")
        else:
            logging.info(f"Using existing combined CF TIF: {combined_tif}")

        self.all_gdfs = []
        self.all_summaries = []
        self._create_output_directories(COMBINED_PLACEMENT_NAME)
        self.wind_raster = self._load_wind_raster(str(combined_tif))
        self._process_all_masks(COMBINED_PLACEMENT_NAME)
        self._save_combined_validation(COMBINED_PLACEMENT_NAME)

    # =========================================================================
    # Setup
    # =========================================================================

    def _create_output_directories(self, rcp: str) -> None:
        """Create the GeoJSON and validation subfolders of one RCP (or "combined")."""
        paths = self.config.paths
        (paths.turbine_placement_geojson_dir / rcp).mkdir(parents=True, exist_ok=True)
        (paths.turbine_placement_validation_dir / rcp).mkdir(parents=True, exist_ok=True)
        logging.info(f"Output directories ready for {rcp}")
 
    def _load_municipalities(self) -> None:
        """Read the municipality shapefile into self.gdf_municipalities."""
        gdf_path = self.config.paths.municipalities_shp
        self.gdf_municipalities = gpd.read_file(gdf_path)
        logging.info(f"Loaded {len(self.gdf_municipalities)} municipalities")

    def _validate_mask_configuration(self) -> None:
        """Raise if placement_masks_dir is missing or holds no mask TIF."""
        placement_masks_dir = self.config.paths.placement_masks_dir
        folder_path = Path(placement_masks_dir)
        if not folder_path.exists():
            raise FileNotFoundError(f"placement_masks_dir not found: {placement_masks_dir}")
        tif_files = list(folder_path.glob("*.tif")) + list(folder_path.glob("*.tiff"))
        if not tif_files:
            raise ValueError(f"No .tif files found in {placement_masks_dir}")
        logging.info(f"Discovered {len(tif_files)} masks: {[f.stem for f in tif_files]}")

    def _load_windtopo_data_mask(self) -> None:
        """
        Load the WindTopo mask TIF; pixels that are NaN in it are excluded from turbine placement.
        The mask is stored in EPSG:4326 to match the wind raster.
        """
        mask_tif_path = self.config.paths.windtopo_mask
        logging.info(f"Building WindTopo data mask from: {mask_tif_path}")

        da = rxr.open_rasterio(mask_tif_path, masked=True).isel(band=0, drop=True)
        if da.rio.crs is None:
            da = da.rio.write_crs("EPSG:4326")
        elif da.rio.crs.to_epsg() != 4326:
            da = da.rio.reproject("EPSG:4326")

        # 1 where data is valid (not NaN); uint8 with explicit nodata=0
        # so rioxarray can reproject without trying to cast NaN to integer
        self.windtopo_valid_mask = (~np.isnan(da)).astype(np.uint8).rio.write_nodata(0)
        n_valid = int(self.windtopo_valid_mask.values.sum())
        logging.info(f"WindTopo data mask ready: {n_valid} valid pixels (EPSG:4326)")

    # =========================================================================
    # Climate CF TIF preparation
    # =========================================================================

    def _compute_climate_cf_mean_tif(self, rcp: str, out_tif_path: str) -> None:
        """
        Load climate capacity factor NC for *rcp*, crop to Switzerland,
        compute temporal mean, and save as a GeoTIFF.
        """
        logging.info(f"[compute_climate_cf_mean_tif] rcp={rcp}")
        logging.info(f"  output: {out_tif_path}")

        # 1. Bounds from WindTopo NC
        bounds = read_windtopo_bounds(self.config.paths.windtopo_mask)

        # 2. Open lazily
        da = read_capacity_factors(self.config, rcp)
        logging.info(f"  Dataset shape: {da.shape}")

        # 3. Crop to Switzerland
        da = crop_to_bounds(da, bounds)
        logging.info(f"  Shape after crop: {da.shape}")

        # 4. Temporal mean over all years — computed in time-chunks to show progress
        n_time = da.sizes["time"]
        chunk_size = CF_MEAN_TIME_CHUNK_SIZE
        n_chunks = (n_time + chunk_size - 1) // chunk_size
        logging.info(
            f"  Computing temporal mean over {n_time} time steps "
            f"in {n_chunks} chunks of {chunk_size}..."
        )
        chunk_sums = []
        chunk_counts = []
        for i in range(n_chunks):
            t0 = i * chunk_size
            t1 = min(t0 + chunk_size, n_time)
            logging.info(f"  Chunk {i + 1}/{n_chunks}: time steps {t0}-{t1 - 1}")
            chunk = da.isel(time=slice(t0, t1)).mean("time").compute()
            chunk_sums.append(chunk * (t1 - t0))
            chunk_counts.append(t1 - t0)
        da_mean = sum(chunk_sums) / sum(chunk_counts)
        logging.info("  Done.")

        # 6. Save unshifted GeoTIFF
        da_mean = da_mean.rename({"lat": "y", "lon": "x"})
        da_mean = da_mean.rio.set_spatial_dims(x_dim="x", y_dim="y")
        da_mean = da_mean.rio.write_crs("EPSG:4326")
        Path(out_tif_path).parent.mkdir(parents=True, exist_ok=True)
        da_mean.rio.to_raster(out_tif_path)
        logging.info(f"  Saved: {out_tif_path}")

    def _get_or_prepare_resampled_cf_tif(self, rcp: str, mean_tif_path: str) -> str:
        """Resample the CF TIF to the resolution of the placement masks."""
        cf_mean_dir = self.config.paths.capacity_factor_mean_tif_dir
        resampled_tif = os.path.join(cf_mean_dir, CF_MEAN_MASK_GRID_TIF_FILE_NAME.format(rcp=rcp))

        if check_cached_file(Path(resampled_tif), self._get_cf_mean_settings(rcp),
                             self.config.processing.recompute_cached_files):
            logging.info(f"Using existing resampled CF TIF: {resampled_tif}")
            return resampled_tif

        # Pick any placement mask as resolution reference (all share the same grid)
        placement_masks_dir = self.config.paths.placement_masks_dir
        ref_paths = list(Path(placement_masks_dir).glob("*.tif")) + list(
            Path(placement_masks_dir).glob("*.tiff")
        )
        ref_path = ref_paths[0]
        logging.info(f"Resampling CF TIF to placement mask resolution (ref: {ref_path.name})")

        ref_mask = rxr.open_rasterio(str(ref_path), masked=True).squeeze("band", drop=True)
        if ref_mask.rio.crs is None:
            ref_mask = ref_mask.rio.write_crs("EPSG:4326")
        elif ref_mask.rio.crs.to_epsg() != 4326:
            ref_mask = ref_mask.rio.reproject("EPSG:4326")

        da = rxr.open_rasterio(mean_tif_path, masked=True).squeeze("band", drop=True)
        if da.rio.crs is None:
            da = da.rio.write_crs("EPSG:4326")

        da_resampled = da.rio.reproject_match(ref_mask, resampling=Resampling.average)
        da_resampled.rio.to_raster(resampled_tif)
        write_tif_cache_settings(Path(resampled_tif), self._get_cf_mean_settings(rcp))
        logging.info(
            f"Saved resampled CF TIF: {resampled_tif}  "
            f"(resolution: {da_resampled.rio.resolution()})"
        )
        return resampled_tif

    def _get_or_prepare_climate_cf_tif(self, rcp: str) -> str:
        """Return path to the per-RCP mean CF TIF, computing it if needed.

        If ``paths.wind_atlas_cf_tif`` is set in config the wind atlas TIF is
        reprojected to EPSG:4326 and used directly — the hourly NC/Zarr files
        are not touched.
        """
        cf_mean_dir = self.config.paths.capacity_factor_mean_tif_dir
        mean_tif    = os.path.join(cf_mean_dir, CF_MEAN_TIF_FILE_NAME.format(rcp=rcp))

        settings = self._get_cf_mean_settings(rcp)
        if not check_cached_file(Path(mean_tif), settings, self.config.processing.recompute_cached_files):
            wind_atlas_tif = self.config.paths.wind_atlas_cf_tif
            if wind_atlas_tif:
                logging.info(f"wind_atlas_cf_tif set - using: {wind_atlas_tif}")
                self._prepare_wind_atlas_cf_tif(wind_atlas_tif, mean_tif)
            else:
                logging.info(f"Mean TIF not found for {rcp} - computing from capacity factor NC...")
                self._compute_climate_cf_mean_tif(rcp, mean_tif)
            write_tif_cache_settings(Path(mean_tif), settings)

        return mean_tif

    def _get_cf_mean_settings(self, rcp: str) -> dict[str, str]:
        """Return the settings the mean CF TIF of one RCP depends on (recorded in its tags)."""
        if self.config.paths.wind_atlas_cf_tif:
            return {"wind_atlas_cf_tif": self.config.paths.wind_atlas_cf_tif.as_posix()}
        return {"turbine_type": self.config.processing.turbine_type,
                "climate_years": ",".join(str(year) for year in self.config.get_climate_years(rcp))}

    def _prepare_wind_atlas_cf_tif(self, src_tif: str, out_tif: str) -> None:
        """Reproject the wind atlas annual CF TIF to EPSG:4326 and save it.

        Uses average resampling so the reprojection preserves area-weighted
        mean capacity factors (important when going from a finer Swiss grid
        to the coarser WGS-84 placement grid).
        """
        logging.info(f"  Reprojecting wind atlas TIF to EPSG:4326: {src_tif}")
        da = rxr.open_rasterio(src_tif, masked=True).squeeze("band", drop=True)
        if da.rio.crs is None:
            raise ValueError(f"wind_atlas_cf_tif has no embedded CRS: {src_tif}")
        if da.rio.crs.to_epsg() != 4326:
            da = da.rio.reproject("EPSG:4326", resampling=Resampling.average)
        Path(out_tif).parent.mkdir(parents=True, exist_ok=True)
        da.rio.to_raster(out_tif)
        logging.info(f"  Saved reprojected wind atlas TIF: {out_tif}")

    # =========================================================================
    # Data loading
    # =========================================================================

    @staticmethod
    def _load_wind_raster(tif_path: str, dst_crs: str = "EPSG:4326") -> xr.DataArray:
        """Load CF raster and reproject to Swiss projected CRS."""
        da = rxr.open_rasterio(tif_path, masked=True).squeeze("band", drop=True)
        if da.rio.crs is None:
            da = da.rio.write_crs("EPSG:4326")
        if da.rio.crs.to_string() != dst_crs:
            da = da.rio.reproject(dst_crs)
        logging.info(f"Loaded wind raster: shape={da.shape}  CRS={da.rio.crs}")
        return da

    @staticmethod
    def _load_mask_raster(mask_path: str, wind_raster: xr.DataArray) -> xr.DataArray:
        """Load mask TIF and align to wind raster grid (reproject + match)."""
        mask_da = rxr.open_rasterio(mask_path, masked=True).squeeze("band", drop=True)
        if mask_da.rio.crs != wind_raster.rio.crs:
            mask_da = mask_da.rio.reproject(wind_raster.rio.crs)
        mask_da = mask_da.rio.reproject_match(wind_raster)
        return mask_da

    # =========================================================================
    # Turbine placement
    # =========================================================================

    @staticmethod
    def _place_turbines_greedy(
        grid_cells: np.ndarray,
        cf_values: np.ndarray,
        min_distance: float = 500.0,
    ) -> List[Tuple[float, float, float]]:
        """
        Greedy placement: sort cells by CF descending, place turbine if the
        nearest already-placed turbine is ≥ min_distance units away.

        Args:
            grid_cells:   Nx2 array of (x, y) — units must match min_distance
            cf_values:    N array of capacity factors
            min_distance: minimum spacing (same unit as grid_cells coordinates)

        Returns:
            List of (x, y, cf) tuples for placed turbines
        """
        if len(grid_cells) == 0:
            return []

        sorted_idx = np.argsort(cf_values)[::-1]
        grid_cells = grid_cells[sorted_idx]
        cf_values = cf_values[sorted_idx]

        if min_distance <= 0:
            return [(point[0], point[1], cf) for point, cf in zip(grid_cells, cf_values)]

        # Placed turbines by square cell of side min_distance: a turbine closer than min_distance
        # to a site lies in the site's cell or one of the 8 neighbouring cells.
        placed = []
        placed_by_cell: dict[tuple[int, int], list[tuple[float, float]]] = defaultdict(list)
        for point, cf in zip(grid_cells, cf_values):
            x, y = point[0], point[1]
            cell_x, cell_y = math.floor(x / min_distance), math.floor(y / min_distance)
            too_close = any(
                math.sqrt((x - placed_x) ** 2 + (y - placed_y) ** 2) < min_distance
                for neighbour_x in (cell_x - 1, cell_x, cell_x + 1)
                for neighbour_y in (cell_y - 1, cell_y, cell_y + 1)
                for placed_x, placed_y in placed_by_cell.get((neighbour_x, neighbour_y), ())
            )
            if too_close:
                continue
            placed.append((x, y, cf))
            placed_by_cell[(cell_x, cell_y)].append((x, y))

        return placed

    # =========================================================================
    # Mask processing
    # =========================================================================

    def _process_all_masks(self, rcp: str) -> None:
        """Process every .tif file in placement_masks_dir, or only the masks named in placement_masks."""
        folder_path = Path(self.config.paths.placement_masks_dir)
        tif_files = sorted(
            list(folder_path.glob("*.tif")) + list(folder_path.glob("*.tiff"))
        )
        allowed_masks = self.config.processing.placement_masks  # single_mask is resolved into this list
        if allowed_masks:
            tif_files = [f for f in tif_files if f.stem in allowed_masks]
            logging.info(f"placement_masks filter: {len(tif_files)} mask(s) selected")
        for tif_file in tif_files:
            mask_name = tif_file.stem
            gdf_placed, df_summary = self._process_mask(mask_name, str(tif_file))
            self.all_gdfs.append(gdf_placed)
            self.all_summaries.append(df_summary)
            self._save_geojson(mask_name, rcp, gdf_placed)

    def _process_mask(
        self, mask_name: str, mask_path: str
    ) -> Tuple[gpd.GeoDataFrame, pd.DataFrame]:
        """Load one mask, place turbines, assign municipalities, return results."""
        logging.info("\n" + "=" * 70)
        logging.info(f"Processing mask: {mask_name}")
        logging.info("=" * 70)

        mask_da = self._load_mask_raster(mask_path, self.wind_raster)
        grid_cells, cf_values = self._extract_valid_cells(mask_da)

        if len(grid_cells) == 0:
            raise ValueError(f"Mask {mask_name} has no cell with CF data inside the mask")

        placed = self._place_and_report(grid_cells, cf_values, mask_name)
        if not placed:
            raise ValueError(f"No turbines placed for mask {mask_name}")

        gdf_placed = self._build_placement_gdf(placed)
        gdf_placed, df_summary = self._validate_placement(gdf_placed, mask_name)
        return gdf_placed, df_summary

    def _extract_valid_cells(
        self, mask_da: xr.DataArray
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Apply mask to wind raster and filter by CF threshold."""
        wind_filtered = self.wind_raster.where(mask_da == 1)

        # Optionally exclude pixels where WindTopo NC has no data
        if self.windtopo_valid_mask is not None:
            wt_aligned = self.windtopo_valid_mask.rio.reproject_match(wind_filtered)
            wind_filtered = wind_filtered.where(wt_aligned == 1)

        y_idx, x_idx = np.where(~np.isnan(wind_filtered.values))
        cf_values = wind_filtered.values[y_idx, x_idx]
        xs = wind_filtered.x.values[x_idx]
        ys = wind_filtered.y.values[y_idx]
        points = np.column_stack([xs, ys])

        logging.info(f"Valid cells before CF filter: {len(points)}")
        cf_threshold = self.config.processing.placement_cf_threshold
        ok = cf_values >= cf_threshold
        points, cf_values = points[ok], cf_values[ok]
        logging.info(f"Valid cells after CF >= {cf_threshold}: {len(points)}")
        return points, cf_values

    def _place_and_report(
        self, grid_cells: np.ndarray, cf_values: np.ndarray, mask_name: str
    ) -> List[Tuple[float, float, float]]:
        """Place turbines on the candidate cells (lon/lat) and return them as (lon, lat, cf); logs the energy."""
        # grid_cells are lon/lat (EPSG:4326 degrees) — project to EPSG:2056 so
        # KDTree distances are in metres and distance_threshold_m is meaningful
        to_2056 = Transformer.from_crs("EPSG:4326", "EPSG:2056", always_xy=True)
        xs_m, ys_m = to_2056.transform(grid_cells[:, 0], grid_cells[:, 1])
        grid_cells_m = np.column_stack([xs_m, ys_m])

        min_dist = self.config.processing.placement_min_distance_m
        placed_m = self._place_turbines_greedy(grid_cells_m, cf_values, min_dist)
        logging.info(f"Turbines placed: {len(placed_m)}")

        # Convert placed positions back to EPSG:4326
        to_4326 = Transformer.from_crs("EPSG:2056", "EPSG:4326", always_xy=True)
        placed = [
            (*to_4326.transform(x, y), cf)
            for x, y, cf in placed_m
        ]

        cap_mw = self.config.processing.turbine_capacity_mw
        twh = sum(cf for _, _, cf in placed) * cap_mw * HOURS_PER_YEAR / 1e6
        logging.info(f"Est. annual generation for '{mask_name}': {twh:.3f} TWh")
        return placed

    def _build_placement_gdf(
        self, placed: List[Tuple[float, float, float]]
    ) -> gpd.GeoDataFrame:
        """Return the placed turbines as points with their mean CF (column cf_value)."""
        return gpd.GeoDataFrame(
            {"cf_value": [cf for _, _, cf in placed]},
            geometry=[Point(x, y) for x, y, _ in placed],
            crs=self.wind_raster.rio.crs,
        )

    # =========================================================================
    # Validation
    # =========================================================================

    def _validate_placement(
        self, gdf_placed: gpd.GeoDataFrame, mask_name: str
    ) -> Tuple[gpd.GeoDataFrame, pd.DataFrame]:
        """Spatial-join turbines to municipalities, compute summary stats."""
        turbine_crs = self.wind_raster.rio.crs

        gdf_muni = self.gdf_municipalities.to_crs(turbine_crs)
        gdf_placed = gpd.sjoin(
            gdf_placed,
            gdf_muni[["NAME", "geometry"]],
            how="left",
            predicate="within",
        )
        gdf_placed.rename(columns={"NAME": "municipality"}, inplace=True)
        gdf_placed.drop(columns=["index_right"], errors="ignore", inplace=True)

        gdf_placed["mask"] = mask_name

        df_summary = (
            gdf_placed.groupby("municipality")
            .agg(cf_mean=("cf_value", "mean"), N=("cf_value", "count"),
                 cf_min=("cf_value", "min"), cf_max=("cf_value", "max"))
            .reset_index()
        )
        df_summary["mask"] = mask_name
        cap_mw = self.config.processing.turbine_capacity_mw
        df_summary["P_MW"] = df_summary["N"] * cap_mw
        df_summary["E_GWh"] = df_summary["N"] * df_summary["cf_mean"] * HOURS_PER_YEAR * cap_mw / 1e3

        logging.info(f"Validation: {len(df_summary)} municipalities with turbines")
        return gdf_placed, df_summary

    # =========================================================================
    # Output
    # =========================================================================

    def _save_geojson(
        self, mask_name: str, rcp: str, gdf_placed: gpd.GeoDataFrame
    ) -> None:
        """Write the turbines of one mask to turbine_placement_{mask_name}.geojson in the subfolder rcp."""
        out_dir = os.path.join(self.config.paths.turbine_placement_geojson_dir, rcp)
        path = os.path.join(out_dir, TURBINE_PLACEMENT_FILE_NAME.format(mask_name=mask_name))
        gdf_placed.to_file(path, driver="GeoJSON")
        logging.info(f"Saved GeoJSON: {path}")

    def _save_combined_validation(self, rcp: str) -> None:
        """Write the per-municipality and per-CF-range summary of all masks to one Excel file."""
        if not self.all_summaries:
            return
        df = pd.concat(self.all_summaries, ignore_index=True)

        # CF range column on the municipality-level cf_mean
        df["cf_range"] = get_cf_bin(df["cf_mean"], self.cf_bin_display_labels)

        # Grouped summary: one row per (mask, cf_range)
        df_grouped = (
            df.groupby(["mask", "cf_range"], observed=True)
            .agg(
                cf_mean=("cf_mean", "mean"),
                P_MW=("P_MW", "sum"),
                E_GWh=("E_GWh", "sum"),
            )
            .reset_index()
        )

        out_dir = os.path.join(self.config.paths.turbine_placement_validation_dir, rcp)
        path = os.path.join(
            out_dir, f"validation_all_masks_{datetime.now().strftime('%Y-%m-%d')}.xlsx"
        )
        with pd.ExcelWriter(path, engine="openpyxl") as writer:
            df.to_excel(writer, sheet_name="by_municipality", index=False)
            df_grouped.to_excel(writer, sheet_name="by_mask_cf_range", index=False)
        logging.info(f"Saved combined validation: {path}")


# =============================================================================
# Entry points
# =============================================================================

def main(config: PipelineConfig) -> None:
    """Place turbines on every mask and write one GeoJSON per mask plus the validation Excel."""
    WindTurbinePlacement(config).process()
