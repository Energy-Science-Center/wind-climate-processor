"""
Module: wind_turbine_placement_climate
Author: Jara Spaete
Created: 2026-03-12

Description:
Places wind turbines on combined land-use masks using per-RCP climate mean CF TIFs.

Follows the same class-based structure as wind_turbine_placement_v2 in s2z_BIO2NexusE.

Key differences from s2z_BIO2NexusE:
- CF raster is derived from climate zarr datasets (one mean TIF per RCP),
  not the historic WIND-TOPO TIF.
- Switzerland crop extent is determined from the WindTopo NC file coordinates
  (no hardcoded bounding box).
- No public acceptance overlay.
- Processes all RCP scenarios defined in config.
- Masks are loaded from s2z_BIO2NexusE combined_masks folder.

Data flow (per RCP):
1. Derive Switzerland bounding box from WindTopo NC coordinates.
2. Load zarr, crop to CH extent, apply pixel-grid coordinate shift, compute
   temporal mean CF, save as GeoTIFF (skipped if TIF already exists).
3. Reproject mean CF TIF to EPSG:2056.
4. For each mask .tif in folder_mask:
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
from pathlib import Path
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

_log_level = DEFAULT_CONFIG.get("processing", {}).get("log_level", "INFO")
logging.basicConfig(
    level=getattr(logging, _log_level),
    format="%(asctime)s - %(levelname)s - %(message)s",
)


# =============================================================================
# Main Class
# =============================================================================

class WindTurbinePlacement:
    """
    Place wind turbines on combined land-use masks using climate CF TIFs.

    For each RCP scenario defined in config:
    1. Prepare mean CF TIF (computed from zarr, cropped to Switzerland via WindTopo NC).
    2. Load all .tif masks from folder_mask.
    3. For each mask: greedy unconstrained turbine placement, municipality
       assignment, GeoJSON output and validation report.

    Example:
        >>> processor = WindTurbinePlacement()
        >>> processor.process()
    """

    def __init__(self, config_path: Optional[str] = None):
        self.config = load_config(config_path) if config_path else DEFAULT_CONFIG
        self.gdf_municipalities: Optional[gpd.GeoDataFrame] = None
        self.wind_raster: Optional[xr.DataArray] = None
        self.windtopo_valid_mask: Optional[xr.DataArray] = None
        self.all_gdfs: List[gpd.GeoDataFrame] = []
        self.all_summaries: List[pd.DataFrame] = []
        logging.info("Initialized WindTurbinePlacement processor")

    def process(self) -> None:
        """Run the complete pipeline for all configured RCP scenarios."""
        testing = self.config.get("testing", {})
        if testing.get("enabled", False):
            rcp_scenarios = [testing["rcp"]]
            logging.info(f"TEST MODE: running only {rcp_scenarios}, year={testing.get('year')}")
        else:
            rcp_scenarios = self.config.get("rcps", {}).get("scenarios", ["rcp26"])

        self._load_municipalities()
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
        Path(os.path.join(paths["output_geojson_dir"], rcp)).mkdir(parents=True, exist_ok=True)
        Path(os.path.join(paths["output_validation_dir"], rcp)).mkdir(parents=True, exist_ok=True)
        logging.info(f"Output directories ready for {rcp}")
 
    def _load_municipalities(self) -> None:
        gdf_path = self.config["paths"]["gdf_municipalities"]
        self.gdf_municipalities = gpd.read_file(gdf_path)
        logging.info(f"Loaded {len(self.gdf_municipalities)} municipalities")

    def _validate_mask_configuration(self) -> None:
        folder_mask = self.config.get("masks", {}).get("folder_mask")
        if not folder_mask:
            raise ValueError("masks.folder_mask not defined in config")
        folder_path = Path(folder_mask)
        if not folder_path.exists():
            raise FileNotFoundError(f"folder_mask not found: {folder_mask}")
        tif_files = list(folder_path.glob("*.tif")) + list(folder_path.glob("*.tiff"))
        if not tif_files:
            raise ValueError(f"No .tif files found in {folder_mask}")
        logging.info(f"Discovered {len(tif_files)} masks: {[f.stem for f in tif_files]}")

    def _get_or_prepare_windtopo_mean_tif(self) -> str:
        """
        Return path to the WindTopo annual mean TIF (EPSG:4326, coord-shifted to
        align with historic_cf_tif), computing and caching it if it does not exist.
        Stored alongside the climate CF mean TIFs.
        """
        mean_tif_dir = self.config["paths"]["climate_cf_mean_tif_dir"]
        tif_path = os.path.join(mean_tif_dir, "windtopo_annual_mean.tif")
        if not os.path.exists(tif_path):
            logging.info("WindTopo annual mean TIF not found — computing now...")
            self._compute_windtopo_mean_tif(tif_path)
        else:
            logging.info(f"Using existing WindTopo mean TIF: {tif_path}")
        return tif_path

    def _compute_windtopo_mean_tif(self, out_tif_path: str) -> None:
        """
        Load WindTopo NC, apply the same coordinate shift used for the climate zarr
        (aligns to historic_cf_tif pixel centres), compute temporal mean, save as
        GeoTIFF. This ensures the WindTopo data mask is on the same grid as the
        climate CF mean TIFs.
        """
        nc_path = self.config["paths"]["wind_topo_nc"]
        logging.info(f"[compute_windtopo_mean_tif] nc={nc_path}")
        logging.info(f"  output: {out_tif_path}")

        ds = xr.open_dataset(nc_path, chunks="auto")
        data_var = next(v for v in ds.data_vars if ds[v].ndim > 0)
        da = ds[data_var]
        logging.info(f"  Variable: '{data_var}'  shape={da.shape}")

        # Apply coord shift to align with historic CF TIF pixel centres
        historic_cf_tif = self.config["paths"].get("historic_cf_tif", "")
        if historic_cf_tif and Path(historic_cf_tif).exists():
            da = self._apply_coord_shift(da, historic_cf_tif)
        else:
            logging.warning("historic_cf_tif not found — skipping coordinate shift for WindTopo")

        # Temporal mean
        logging.info("  Computing WindTopo temporal mean...")
        if "time" in da.dims:
            da_mean = da.mean("time").compute()
        else:
            da_mean = da.compute()
        logging.info("  Done.")

        # Save as GeoTIFF
        da_mean = da_mean.rename({"lat": "y", "lon": "x"})
        da_mean = da_mean.rio.set_spatial_dims(x_dim="x", y_dim="y")
        da_mean = da_mean.rio.write_crs("EPSG:4326")
        Path(out_tif_path).parent.mkdir(parents=True, exist_ok=True)
        da_mean.rio.to_raster(out_tif_path)
        ds.close()
        logging.info(f"  Saved: {out_tif_path}")

    def _load_windtopo_data_mask(self) -> None:
        """
        If masks.use_windtopo_data_mask is true, derive the valid-data mask from
        the coord-shifted WindTopo annual mean TIF (computed/cached by
        _get_or_prepare_windtopo_mean_tif). Pixels that are NaN in the mean TIF
        are excluded. The mask is stored as uint8 in EPSG:2056.
        """
        if not self.config.get("masks", {}).get("use_windtopo_data_mask", False):
            return

        mean_tif_path = self._get_or_prepare_windtopo_mean_tif()
        logging.info(f"Building WindTopo data mask from: {mean_tif_path}")

        da = rxr.open_rasterio(mean_tif_path, masked=True).squeeze("band", drop=True)
        if da.rio.crs is None:
            da = da.rio.write_crs("EPSG:4326")
        da = da.rio.reproject("EPSG:2056")

        # 1 where data is valid (not NaN); uint8 with explicit nodata=0
        # so rioxarray can reproject without trying to cast NaN to integer
        self.windtopo_valid_mask = (~np.isnan(da)).astype(np.uint8).rio.write_nodata(0)
        n_valid = int(self.windtopo_valid_mask.values.sum())
        logging.info(f"WindTopo data mask ready: {n_valid} valid pixels (EPSG:2056)")

    # =========================================================================
    # Climate CF TIF preparation
    # =========================================================================

    def _get_windtopo_bounds(self) -> Tuple[float, float, float, float]:
        """
        Open WindTopo NC and read only coordinate arrays to derive the
        Switzerland bounding box. The file itself is never fully loaded.

        Returns:
            (lat_min, lat_max, lon_min, lon_max) with a 0.1° buffer.
        """
        path = self.config["paths"]["wind_topo_nc"]
        logging.info(f"Reading WindTopo bounds from: {path}")
        ds = xr.open_dataset(path, chunks=None)
        lat_name = "lat" if "lat" in ds.coords else "y"
        lon_name = "lon" if "lon" in ds.coords else "x"
        lat_vals = ds[lat_name].values
        lon_vals = ds[lon_name].values
        ds.close()

        buf = 0.1
        bounds = (
            float(np.nanmin(lat_vals)) - buf,
            float(np.nanmax(lat_vals)) + buf,
            float(np.nanmin(lon_vals)) - buf,
            float(np.nanmax(lon_vals)) + buf,
        )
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
    def _apply_coord_shift(da: xr.DataArray, historic_cf_tif_path: str) -> xr.DataArray:
        """
        Shift zarr lat/lon coordinates so that the zarr UL pixel centre aligns
        with the historic CF TIF pixel centre. This corrects the sub-pixel
        offset between the two grids.
        """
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

    def _compute_climate_cf_mean_tif(self, rcp: str, out_tif_path: str) -> None:
        """
        Load climate zarr for *rcp*, crop to Switzerland (bounds from WindTopo NC),
        optionally apply coordinate shift, compute temporal mean over all time
        steps, and save as a GeoTIFF.
        """
        paths = self.config["paths"]
        zarr_dir = paths["climate_cf_zarr_dir"]
        var_name = self.config["rcps"].get("zarr_var_name", "E-92_2350")
        zarr_path = os.path.join(zarr_dir, f"wind_power_{rcp}.zarr")

        logging.info(f"[compute_climate_cf_mean_tif] rcp={rcp}")
        logging.info(f"  zarr:   {zarr_path}")
        logging.info(f"  output: {out_tif_path}")

        # 1. Bounds from WindTopo NC
        lat_min, lat_max, lon_min, lon_max = self._get_windtopo_bounds()

        # 2. Open lazily
        ds = xr.open_zarr(zarr_path, chunks="auto")
        da = ds[var_name]
        logging.info(f"  Zarr shape: {da.shape}")

        # 3. Crop to Switzerland
        da = self._bbox_crop(da, (lat_min, lat_max), (lon_min, lon_max))
        logging.info(f"  Shape after crop: {da.shape}")

        # 4. Coordinate shift (align zarr grid to historic CF TIF pixel centres)
        historic_cf_tif = paths.get("historic_cf_tif", "")
        if historic_cf_tif and Path(historic_cf_tif).exists():
            da = self._apply_coord_shift(da, historic_cf_tif)
        else:
            logging.warning("historic_cf_tif not found — skipping coordinate shift")

        # 5. Optionally restrict to a single year (test mode)
        test_year = self.config.get("testing", {}).get("year") if self.config.get("testing", {}).get("enabled", False) else None
        if test_year is not None:
            da = da.sel(time=da["time"].dt.year == test_year)
            logging.info(f"  TEST MODE: filtered to year {test_year}, {len(da['time'])} time steps")

        # 6. Temporal mean over all years
        logging.info("  Computing temporal mean (this may take several minutes)...")
        da_mean = da.mean("time").compute()
        logging.info("  Done.")

        # 7. Save as GeoTIFF
        da_mean = da_mean.rename({"lat": "y", "lon": "x"})
        da_mean = da_mean.rio.set_spatial_dims(x_dim="x", y_dim="y")
        da_mean = da_mean.rio.write_crs("EPSG:4326")
        Path(out_tif_path).parent.mkdir(parents=True, exist_ok=True)
        da_mean.rio.to_raster(out_tif_path)
        logging.info(f"  Saved: {out_tif_path}")

    def _get_or_prepare_climate_cf_tif(self, rcp: str) -> str:
        """Return path to per-RCP mean CF TIF, computing it if it does not exist."""
        cf_mean_dir = self.config["paths"]["climate_cf_mean_tif_dir"]
        tif_path = os.path.join(cf_mean_dir, f"climate_cf_mean_{rcp}.tif")
        if not os.path.exists(tif_path):
            logging.info(f"CF TIF not found for {rcp} — computing now...")
            self._compute_climate_cf_mean_tif(rcp, tif_path)
        else:
            logging.info(f"Using existing CF TIF: {tif_path}")
        return tif_path

    # =========================================================================
    # Data loading
    # =========================================================================

    @staticmethod
    def _load_wind_raster(tif_path: str, dst_crs: str = "EPSG:2056") -> xr.DataArray:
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
        nearest already-placed turbine is ≥ min_distance metres away.

        Args:
            grid_cells:   Nx2 array of (x, y) in EPSG:2056
            cf_values:    N array of capacity factors
            min_distance: minimum spacing in metres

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
        """Process every .tif file found in folder_mask (one in test mode)."""
        folder_path = Path(self.config["masks"]["folder_mask"])
        tif_files = sorted(
            list(folder_path.glob("*.tif")) + list(folder_path.glob("*.tiff"))
        )
        testing = self.config.get("testing", {})
        if testing.get("enabled", False):
            tif_files = tif_files[:1]
            logging.info(f"TEST MODE: processing only one mask: {tif_files[0].name if tif_files else 'none'}")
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
        min_dist = self.config["processing"].get("distance_threshold_m", 500)
        placed = self._place_turbines_greedy(grid_cells, cf_values, min_dist)
        logging.info(f"Turbines placed: {len(placed)}")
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
        """Spatial-join turbines to municipalities and compute summary stats."""
        gdf_muni = self.gdf_municipalities.to_crs(self.wind_raster.rio.crs)
        gdf_placed = gpd.sjoin(
            gdf_placed,
            gdf_muni[["NAME", "geometry"]],
            how="left",
            predicate="within",
        )
        gdf_placed.rename(columns={"NAME": "municipality"}, inplace=True)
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
        out_dir = os.path.join(self.config["paths"]["output_geojson_dir"], rcp)
        path = os.path.join(out_dir, f"turbine_placement_{mask_name}.geojson")
        gdf_placed.to_file(path, driver="GeoJSON")
        logging.info(f"Saved GeoJSON: {path}")

    def _save_validation(
        self, mask_name: str, rcp: str, df_summary: pd.DataFrame
    ) -> None:
        out_dir = os.path.join(self.config["paths"]["output_validation_dir"], rcp)
        path = os.path.join(out_dir, f"validation_{mask_name}.xlsx")
        df_summary.to_excel(path, index=False)
        logging.info(f"Saved validation: {path}")

    def _save_combined_validation(self, rcp: str) -> None:
        if not self.all_summaries:
            return
        df = pd.concat(self.all_summaries, ignore_index=True)
        out_dir = os.path.join(self.config["paths"]["output_validation_dir"], rcp)
        path = os.path.join(
            out_dir, f"validation_all_masks_{datetime.now().strftime('%Y-%m-%d')}.xlsx"
        )
        df.to_excel(path, index=False)
        logging.info(f"Saved combined validation: {path}")


# =============================================================================
# Entry point
# =============================================================================

def main():
    processor = WindTurbinePlacement()
    processor.process()


if __name__ == "__main__":
    main()
