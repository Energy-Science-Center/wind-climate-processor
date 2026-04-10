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

import os
import logging
import numpy as np
import pandas as pd
import geopandas as gpd
import xarray as xr
import rioxarray as rxr
from rasterio.enums import Resampling
from pathlib import Path
from pyproj import Transformer
from shapely.geometry import Point
from scipy.spatial import KDTree
from datetime import datetime
from typing import Dict, List, Optional, Tuple

try:
    import tomllib          # Python 3.11+
except ModuleNotFoundError:
    import tomli as tomllib  # pip install tomli


# =============================================================================
# Configuration
# =============================================================================

def load_config(config_path: Optional[str] = None) -> Dict:
    if config_path is None:
        config_path = Path(__file__).parent / "modules_playlist" / "wind_turbine_placement.toml"
    config_path = Path(config_path)
    if not config_path.exists():
        raise FileNotFoundError(f"Config not found: {config_path}")
    with open(config_path, "rb") as f:
        return tomllib.load(f)


DEFAULT_CONFIG = load_config()


def _deep_merge(base: dict, overrides: dict) -> dict:
    """Recursively merge overrides into base (in-place). Returns base."""
    for k, v in overrides.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_merge(base[k], v)
        else:
            base[k] = v
    return base

_log_level = DEFAULT_CONFIG.get("module", {}).get("log_level", "INFO")
logging.basicConfig(
    level=getattr(logging, _log_level),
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
        >>> processor = WindTurbinePlacement()
        >>> processor.process()
    """

    def __init__(self, config_path: Optional[str] = None):
        self.config = load_config(config_path) if config_path else DEFAULT_CONFIG
        self.gdf_municipalities: Optional[gpd.GeoDataFrame] = None
        self.gdf_voronoi: Optional[gpd.GeoDataFrame] = None
        self.wind_raster: Optional[xr.DataArray] = None
        self.windtopo_valid_mask: Optional[xr.DataArray] = None
        self.all_gdfs: List[gpd.GeoDataFrame] = []
        self.all_summaries: List[pd.DataFrame] = []
        logging.info("Initialized WindTurbinePlacement processor")

    def process(self) -> None:
        """Run the complete pipeline for all configured RCP scenarios."""
        rcp_scenarios = self.config.get("processing", {}).get("scenarios", ["rcp26"])

        self._load_municipalities()
        self._load_voronoi()
        self._validate_mask_configuration()
        self._load_windtopo_data_mask()

        for rcp in rcp_scenarios:
            logging.info("=" * 70)
            logging.info(f"Processing RCP: {rcp}")
            logging.info("=" * 70)

            self.all_gdfs = []
            self.all_summaries = []

            self._create_output_directories(rcp)
            cf_tif_path = self._get_or_prepare_climate_cf_tif(rcp)
            cf_tif_path = self._get_or_prepare_resampled_cf_tif(rcp, cf_tif_path)
            self.wind_raster = self._load_wind_raster(cf_tif_path)
            self._process_all_masks(rcp)
            self._save_combined_validation(rcp)

        logging.info("=" * 70)
        logging.info("All RCP scenarios complete!")
        logging.info("=" * 70)

    # =========================================================================
    # Setup
    # =========================================================================

    def _create_output_directories(self, rcp: str) -> None:
        paths = self.config["paths"]
        Path(os.path.join(paths["turbine_placement_geojson_dir"], rcp)).mkdir(parents=True, exist_ok=True)
        Path(os.path.join(paths["turbine_placement_validation_dir"], rcp)).mkdir(parents=True, exist_ok=True)
        logging.info(f"Output directories ready for {rcp}")
 
    def _load_municipalities(self) -> None:
        gdf_path = self.config["paths"]["municipalities_shp"]
        self.gdf_municipalities = gpd.read_file(gdf_path)
        logging.info(f"Loaded {len(self.gdf_municipalities)} municipalities")

    def _load_voronoi(self) -> None:
        voronoi_path = self.config["paths"]["voronoi_shp"]
        self.gdf_voronoi = gpd.read_file(voronoi_path)
        logging.info(f"Loaded {len(self.gdf_voronoi)} Voronoi node polygons")

    def _validate_mask_configuration(self) -> None:
        placement_masks_dir = self.config.get("paths", {}).get("placement_masks_dir")
        if not placement_masks_dir:
            raise ValueError("masks.placement_masks_dir not defined in config")
        folder_path = Path(placement_masks_dir)
        if not folder_path.exists():
            raise FileNotFoundError(f"placement_masks_dir not found: {placement_masks_dir}")
        tif_files = list(folder_path.glob("*.tif")) + list(folder_path.glob("*.tiff"))
        if not tif_files:
            raise ValueError(f"No .tif files found in {placement_masks_dir}")
        logging.info(f"Discovered {len(tif_files)} masks: {[f.stem for f in tif_files]}")

    def _load_windtopo_data_mask(self) -> None:
        """
        If masks.use_windtopo_data_mask is true, load the WindTopo mask TIF directly.
        Pixels that are NaN in the TIF are excluded from turbine placement.
        The mask is stored in EPSG:4326 to match the wind raster.
        """
        if not self.config.get("paths", {}).get("use_windtopo_data_mask", True):
            return

        mask_tif_path = self.config["paths"]["wind_topo_mask"]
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

    def _get_windtopo_bounds(self) -> Tuple[float, float, float, float]:
        """
        Read WindTopo mask TIF bounds to derive the Switzerland bounding box.

        Returns:
            (lat_min, lat_max, lon_min, lon_max) with a 0.1° buffer.
        """
        path = self.config["paths"]["wind_topo_mask"]
        logging.info(f"Reading WindTopo bounds from: {path}")
        da = rxr.open_rasterio(path, masked=True)
        if da.rio.crs is None:
            da = da.rio.write_crs("EPSG:4326")
        elif da.rio.crs.to_epsg() != 4326:
            da = da.rio.reproject("EPSG:4326")
        left, bottom, right, top = da.rio.bounds()

        buf = 0.1
        bounds = (bottom - buf, top + buf, left - buf, right + buf)
        logging.info(
            f"WindTopo bounds (buffered): lat=[{bounds[0]:.3f}, {bounds[1]:.3f}]"
            f"  lon=[{bounds[2]:.3f}, {bounds[3]:.3f}]"
        )
        return bounds

    @staticmethod
    def _bbox_crop(
        da: xr.DataArray,
        lat_bounds: Tuple[float, float],
        lon_bounds: Tuple[float, float],
    ) -> xr.DataArray:
        """Crop DataArray to bounding box, handling ascending or descending lat."""
        lat_min, lat_max = min(lat_bounds), max(lat_bounds)
        lon_min, lon_max = min(lon_bounds), max(lon_bounds)
        lats = da["lat"].values
        if lats[0] > lats[-1]:  # descending
            da = da.sel(lat=slice(lat_max, lat_min), lon=slice(lon_min, lon_max))
        else:
            da = da.sel(lat=slice(lat_min, lat_max), lon=slice(lon_min, lon_max))
        return da

    @staticmethod
    def _apply_pixel_shift(da: xr.DataArray, dx_px: int, dy_px: int) -> xr.DataArray:
        """
        Shift a DataArray's x/y coordinates by *dx_px* / *dy_px* pixels.

        Positive dx_px moves east; positive dy_px moves north.
        The DataArray must already have x/y spatial dims (i.e. after rename
        from lon/lat).
        """
        if dx_px == 0 and dy_px == 0:
            return da
        res = da.rio.resolution()   # (res_x, res_y); res_y is negative
        dlon = dx_px * res[0]
        dlat = dy_px * abs(res[1])
        logging.info(
            f"Pixel shift: {dx_px:+d}px lon, {dy_px:+d}px lat  "
            f"→  Δlon={dlon:+.6f}°, Δlat={dlat:+.6f}°"
        )
        return da.assign_coords(
            x=("x", da.x.values + dlon),
            y=("y", da.y.values + dlat),
        ).rio.write_crs("EPSG:4326").rio.write_transform()

    def _compute_climate_cf_mean_tif(self, rcp: str, out_tif_path: str) -> None:
        """
        Load climate capacity factor NC for *rcp* (zarr fallback), crop to Switzerland,
        compute temporal mean, and save as a GeoTIFF.
        """
        paths = self.config["paths"]
        cf_dir = paths["wind_capacity_factor_dir"]
        nc_path = os.path.join(cf_dir, f"wind_power_{rcp}.nc")
        zarr_path = os.path.join(cf_dir, f"wind_power_{rcp}.zarr")

        logging.info(f"[compute_climate_cf_mean_tif] rcp={rcp}")
        logging.info(f"  output: {out_tif_path}")

        # 1. Bounds from WindTopo NC
        lat_min, lat_max, lon_min, lon_max = self._get_windtopo_bounds()

        # 2. Open lazily
        if os.path.exists(nc_path):
            logging.info(f"  nc:   {nc_path}")
            ds = xr.open_dataset(nc_path, chunks={})
        else:
            logging.info(f"  zarr: {zarr_path}")
            ds = xr.open_zarr(zarr_path, chunks={})
        var_name = list(ds.data_vars)[0]
        da = ds[var_name]
        logging.info(f"  Dataset shape: {da.shape}")

        # 3. Crop to Switzerland
        da = self._bbox_crop(da, (lat_min, lat_max), (lon_min, lon_max))
        logging.info(f"  Shape after crop: {da.shape}")

        # 4. Optionally restrict to a single year
        single_year = self.config.get("processing", {}).get("single_year")
        if single_year is not None:
            da = da.sel(time=da["time"].dt.year == single_year)
            logging.info(f"  single_year={single_year}: {len(da['time'])} time steps")

        # 5. Temporal mean over all years — computed in time-chunks to show progress
        n_time = da.sizes["time"]
        chunk_size = self.config.get("processing", {}).get("temporal_mean_chunk_size", 500)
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
            logging.info(f"  Chunk {i + 1}/{n_chunks}: time steps {t0}–{t1 - 1}")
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
        logging.info(f"  Saved (unshifted): {out_tif_path}")

    def _apply_shift_to_tif(self, rcp: str, mean_tif_path: str, shifted_tif_path: str) -> None:
        """Read the unshifted mean TIF, apply pixel shift, save as shifted TIF."""
        _shift = self.config.get("pixel_shift", {}).get(rcp, {})
        dx = _shift.get("dx", 0)
        dy = _shift.get("dy", 0)
        logging.info(f"Applying pixel shift (dx={dx:+d}, dy={dy:+d}) to {mean_tif_path}")
        da = rxr.open_rasterio(mean_tif_path, masked=True).squeeze("band", drop=True)
        if da.rio.crs is None:
            da = da.rio.write_crs("EPSG:4326")
        da_shifted = self._apply_pixel_shift(da, dx_px=dx, dy_px=dy)
        da_shifted.rio.to_raster(shifted_tif_path)
        logging.info(f"Saved (shifted): {shifted_tif_path}")

    def _get_or_prepare_resampled_cf_tif(self, rcp: str, shifted_tif_path: str) -> str:
        """
        Resample the CF TIF to the resolution of the placement masks.

        The resampled TIF is cached as climate_cf_mean_{rcp}_shifted_resampled.tif.
        It is regenerated when only_reshift=True (because the shifted TIF was just
        re-created) or when the file does not yet exist.
        """
        cf_mean_dir = self.config["paths"]["climate_cf_mean_tif_dir"]
        resampled_tif = os.path.join(cf_mean_dir, f"climate_cf_mean_{rcp}_shifted_resampled.tif")

        only_reshift = self.config.get("processing", {}).get("only_reshift", False)
        if os.path.exists(resampled_tif) and not only_reshift:
            logging.info(f"Using existing resampled CF TIF: {resampled_tif}")
            return resampled_tif

        # Pick any placement mask as resolution reference (all share the same grid)
        placement_masks_dir = self.config["paths"]["placement_masks_dir"]
        ref_paths = list(Path(placement_masks_dir).glob("*.tif")) + list(
            Path(placement_masks_dir).glob("*.tiff")
        )
        if not ref_paths:
            logging.warning("No placement mask found for resolution reference — skipping resample")
            return shifted_tif_path

        ref_path = ref_paths[0]
        logging.info(f"Resampling shifted CF TIF to placement mask resolution (ref: {ref_path.name})")

        ref_mask = rxr.open_rasterio(str(ref_path), masked=True).squeeze("band", drop=True)
        if ref_mask.rio.crs is None:
            ref_mask = ref_mask.rio.write_crs("EPSG:4326")
        elif ref_mask.rio.crs.to_epsg() != 4326:
            ref_mask = ref_mask.rio.reproject("EPSG:4326")

        da_shifted = rxr.open_rasterio(shifted_tif_path, masked=True).squeeze("band", drop=True)
        if da_shifted.rio.crs is None:
            da_shifted = da_shifted.rio.write_crs("EPSG:4326")

        da_resampled = da_shifted.rio.reproject_match(ref_mask, resampling=Resampling.bilinear)
        da_resampled.rio.to_raster(resampled_tif)
        logging.info(
            f"Saved resampled CF TIF: {resampled_tif}  "
            f"(resolution: {da_resampled.rio.resolution()})"
        )
        return resampled_tif

    def _get_or_prepare_climate_cf_tif(self, rcp: str) -> str:
        """
        Return path to the per-RCP mean CF TIF to use for turbine placement.

        Two-stage cache:
          1. climate_cf_mean_{rcp}.tif         — raw temporal mean (slow to compute)
          2. climate_cf_mean_{rcp}_shifted.tif — pixel-shifted copy (fast)

        When both cf_pixel_shift_dx and cf_pixel_shift_dy are 0 the unshifted
        mean TIF is returned directly and no shifted copy is created.
        """
        cf_mean_dir = self.config["paths"]["climate_cf_mean_tif_dir"]
        mean_tif    = os.path.join(cf_mean_dir, f"climate_cf_mean_{rcp}.tif")
        shifted_tif = os.path.join(cf_mean_dir, f"climate_cf_mean_{rcp}_shifted.tif")

        if not os.path.exists(mean_tif):
            logging.info(f"Mean TIF not found for {rcp} — computing from capacity factor NC...")
            self._compute_climate_cf_mean_tif(rcp, mean_tif)

        _shift = self.config.get("pixel_shift", {}).get(rcp, {})
        dx = _shift.get("dx", 0)
        dy = _shift.get("dy", 0)
        if dx == 0 and dy == 0:
            logging.info(f"No pixel shift configured — using unshifted CF TIF: {mean_tif}")
            return mean_tif

        if not os.path.exists(shifted_tif):
            self._apply_shift_to_tif(rcp, mean_tif, shifted_tif)
        else:
            logging.info(f"Using existing shifted CF TIF: {shifted_tif}")

        return shifted_tif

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

        placed = []
        kdtree = None

        for point, cf in zip(grid_cells, cf_values):
            if kdtree is not None and min_distance > 0:
                dist, _ = kdtree.query(np.array([point]), k=1)
                if dist[0] < min_distance:
                    continue
            placed.append((point[0], point[1], cf))
            kdtree = KDTree(np.array([(p[0], p[1]) for p in placed]))

        return placed

    # =========================================================================
    # Mask processing
    # =========================================================================

    def _process_all_masks(self, rcp: str) -> None:
        """Process every .tif file found in placement_masks_dir (one in test mode)."""
        folder_path = Path(self.config["paths"]["placement_masks_dir"])
        tif_files = sorted(
            list(folder_path.glob("*.tif")) + list(folder_path.glob("*.tiff"))
        )
        allowed_masks = self.config.get("processing", {}).get("placement_masks")
        if allowed_masks:
            tif_files = [f for f in tif_files if f.stem in allowed_masks]
            logging.info(f"placement_masks filter: {len(tif_files)} mask(s) selected")
        elif self.config.get("processing", {}).get("single_mask", False):
            tif_files = tif_files[:1]
            logging.info(f"single_mask=true: processing only {tif_files[0].name if tif_files else 'none'}")
        for tif_file in tif_files:
            mask_name = tif_file.stem
            gdf_placed, df_summary = self._process_mask(mask_name, str(tif_file))
            if gdf_placed is not None:
                self.all_gdfs.append(gdf_placed)
                self.all_summaries.append(df_summary)
                self._save_geojson(mask_name, rcp, gdf_placed)
                self._save_validation(mask_name, rcp, df_summary)

    def _process_mask(
        self, mask_name: str, mask_path: str
    ) -> Tuple[Optional[gpd.GeoDataFrame], Optional[pd.DataFrame]]:
        """Load one mask, place turbines, assign municipalities, return results."""
        logging.info("\n" + "=" * 70)
        logging.info(f"Processing mask: {mask_name}")
        logging.info("=" * 70)

        if not os.path.exists(mask_path):
            logging.error(f"Mask file not found: {mask_path}")
            return None, None

        mask_da = self._load_mask_raster(mask_path, self.wind_raster)
        grid_cells, cf_values = self._extract_valid_cells(mask_da)

        if len(grid_cells) == 0:
            logging.warning(f"No valid cells for {mask_name}")
            return None, None

        placed = self._place_and_report(grid_cells, cf_values, mask_name)
        if not placed:
            logging.warning(f"No turbines placed for {mask_name}")
            return None, None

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
        cf_threshold = self.config["processing"].get("CF_threshold", 0.12)
        ok = cf_values >= cf_threshold
        points, cf_values = points[ok], cf_values[ok]
        logging.info(f"Valid cells after CF >= {cf_threshold}: {len(points)}")
        return points, cf_values

    def _place_and_report(
        self, grid_cells: np.ndarray, cf_values: np.ndarray, mask_name: str
    ) -> List[Tuple[float, float, float]]:
        # grid_cells are lon/lat (EPSG:4326 degrees) — project to EPSG:2056 so
        # KDTree distances are in metres and distance_threshold_m is meaningful
        to_2056 = Transformer.from_crs("EPSG:4326", "EPSG:2056", always_xy=True)
        xs_m, ys_m = to_2056.transform(grid_cells[:, 0], grid_cells[:, 1])
        grid_cells_m = np.column_stack([xs_m, ys_m])

        min_dist = self.config["processing"].get("distance_threshold_m", 500)
        placed_m = self._place_turbines_greedy(grid_cells_m, cf_values, min_dist)
        logging.info(f"Turbines placed: {len(placed_m)}")

        # Convert placed positions back to EPSG:4326
        to_4326 = Transformer.from_crs("EPSG:2056", "EPSG:4326", always_xy=True)
        placed = [
            (*to_4326.transform(x, y), cf)
            for x, y, cf in placed_m
        ]

        cap_mw = self.config["processing"].get("turbine_capacity_MW", 2.35)
        twh = sum(cf for _, _, cf in placed) * cap_mw * 8760 / 1e6
        logging.info(f"Est. annual generation for '{mask_name}': {twh:.3f} TWh")
        return placed

    def _build_placement_gdf(
        self, placed: List[Tuple[float, float, float]]
    ) -> gpd.GeoDataFrame:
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
        """Spatial-join turbines to municipalities and Voronoi nodes, compute summary stats."""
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

        # Assign Nexus-E node_id via Voronoi polygons
        gdf_voronoi = self.gdf_voronoi.to_crs(turbine_crs)
        gdf_placed = gpd.sjoin(
            gdf_placed,
            gdf_voronoi[["node_id", "geometry"]],
            how="left",
            predicate="within",
        )
        gdf_placed.drop(columns=["index_right"], errors="ignore", inplace=True)
        n_missing = gdf_placed["node_id"].isna().sum()
        if n_missing:
            logging.warning(f"{n_missing} turbines not assigned to any Voronoi node")

        gdf_placed["mask"] = mask_name

        df_summary = (
            gdf_placed.groupby("municipality")
            .agg(cf_mean=("cf_value", "mean"), N=("cf_value", "count"),
                 cf_min=("cf_value", "min"), cf_max=("cf_value", "max"))
            .reset_index()
        )
        df_summary["mask"] = mask_name
        cap_mw = self.config["processing"].get("turbine_capacity_MW", 2.35)
        df_summary["P_MW"] = df_summary["N"] * cap_mw
        df_summary["E_GWh"] = df_summary["N"] * df_summary["cf_mean"] * 8760 * cap_mw / 1e3

        logging.info(f"Validation: {len(df_summary)} municipalities with turbines")
        return gdf_placed, df_summary

    # =========================================================================
    # Output
    # =========================================================================

    def _save_geojson(
        self, mask_name: str, rcp: str, gdf_placed: gpd.GeoDataFrame
    ) -> None:
        out_dir = os.path.join(self.config["paths"]["turbine_placement_geojson_dir"], rcp)
        path = os.path.join(out_dir, f"turbine_placement_{mask_name}.geojson")
        gdf_placed.to_file(path, driver="GeoJSON")
        logging.info(f"Saved GeoJSON: {path}")

    def _save_validation(
        self, mask_name: str, rcp: str, df_summary: pd.DataFrame
    ) -> None:
        out_dir = os.path.join(self.config["paths"]["turbine_placement_validation_dir"], rcp)
        path = os.path.join(out_dir, f"validation_{mask_name}.xlsx")
        df_summary.to_excel(path, index=False)
        logging.info(f"Saved validation: {path}")

    def _save_combined_validation(self, rcp: str) -> None:
        if not self.all_summaries:
            return
        df = pd.concat(self.all_summaries, ignore_index=True)
        out_dir = os.path.join(self.config["paths"]["turbine_placement_validation_dir"], rcp)
        path = os.path.join(
            out_dir, f"validation_all_masks_{datetime.now().strftime('%Y-%m-%d')}.xlsx"
        )
        df.to_excel(path, index=False)
        logging.info(f"Saved combined validation: {path}")


# =============================================================================
# Entry points
# =============================================================================

def main(overrides: dict = None):
    processor = WindTurbinePlacement()
    if overrides:
        _deep_merge(processor.config, overrides)
    _resolve_strgrid_paths(processor.config)
    only_reshift = processor.config.get("processing", {}).get("only_reshift", False)

    if only_reshift:
        logging.info("only_reshift=true — re-applying pixel shift only")
        rcp_scenarios = processor.config.get("processing", {}).get("scenarios", ["rcp26"])

        _shift = processor.config.get("pixel_shift", {}).get(rcp, {})
        dx = _shift.get("dx", 0)
        dy = _shift.get("dy", 0)
        if dx == 0 and dy == 0:
            logging.info("No pixel shift configured (dx=0, dy=0) — reshift skipped.")
        else:
            cf_mean_dir = processor.config["paths"]["climate_cf_mean_tif_dir"]
            for rcp in rcp_scenarios:
                mean_tif    = os.path.join(cf_mean_dir, f"climate_cf_mean_{rcp}.tif")
                shifted_tif = os.path.join(cf_mean_dir, f"climate_cf_mean_{rcp}_shifted.tif")
                if not os.path.exists(mean_tif):
                    logging.error(f"Mean TIF not found for {rcp}: {mean_tif} — run with only_reshift=false first")
                    continue
                processor._apply_shift_to_tif(rcp, mean_tif, shifted_tif)
        logging.info("Reshift complete.")
    else:
        processor.process()


if __name__ == "__main__":
    main()
