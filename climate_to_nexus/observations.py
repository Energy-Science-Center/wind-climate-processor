"""
Stage 0: WindTopo observations as one NetCDF, with the elevation and cf_cap_scale rasters of its pixels.

Author: Jara Spaete

Reads the WindTopo GeoTIFFs (6 hourly bands each, ~265 m), reprojects them to EPSG:4326,
concatenates them along time and writes WindTopo_windspeed_100m_res5x.nc (variable
wind_speed_100m, m/s), the observational reference of Stage 1. A temporal mean GeoTIFF is
written for visual checks only. With windtopo_full_year = false only the first TIF (6 hours)
is read and the files get the suffix _test. Skipped if the NetCDF exists with the same settings.

The elevation raster (m, mean of the 30 m DEM cells per WindTopo pixel) and cf_cap_scale (0-1, per
pixel) are written once next to the NetCDF. cf_cap_scale brings the mean CF of the density-corrected
WindTopo series to the compressed value (threshold CF_COMPRESSION_THRESHOLD, cap cf_cap); Stage 2
multiplies the hourly CF of every downscaled year by it.
"""

import logging
import os
import re
import time
from pathlib import Path
from typing import List

import numpy as np
import pandas as pd
import rasterio
import rioxarray
import xarray as xr
from rasterio.enums import Resampling
from rasterio.transform import Affine
from rasterio.warp import reproject

from climate_to_nexus.cached_files import (check_cached_file, get_cache_attributes, read_cache_settings,
                                           write_tif_cache_settings)
from climate_to_nexus.config import PipelineConfig
from climate_to_nexus.constants import (CF_COMPRESSION_THRESHOLD, HUB_HEIGHT_M, WIND_SPEED_VARIABLE,
                                        WINDTOPO_MEAN_TIF_FILE_NAME, WINDTOPO_NC_FILE_NAME)
from climate_to_nexus.power_curves import compute_smooth_power_curve, get_cf_cap_scale, get_mean_capacity_factor

CF_CAP_BLOCK_ROWS = 61    # latitude rows of the WindTopo grid read at once (the chunk height of the NetCDF; about 2.8 GB of hourly speeds)
POWER_CURVE_STEP = 0.01   # wind speed step (m/s) of the smoothed power curve

# =============================================================================
# Step 1 – TIF files → NC
# =============================================================================

def _read_one_tif(tif_path: str) -> xr.DataArray:
    """
    Read a single 6-band WindTopo TIF, reproject to EPSG:4326, rename dims,
    and assign hourly timestamps parsed from the filename.
    """
    fname = os.path.basename(tif_path)

    obs = rioxarray.open_rasterio(
        tif_path, chunks={"band": 6, "x": 512, "y": 512}
    )
    obs = obs.rio.reproject("EPSG:4326", resampling=Resampling.nearest)
    obs = obs.rename({"band": "time", "x": "lon", "y": "lat"})

    match = re.search(r"_(\d{10})_(\d{10})_", fname)
    if not match:
        raise ValueError(f"Cannot parse timestamps from filename: {fname}")
    start_time = pd.to_datetime(match.group(1), format="%Y%m%d%H")
    times = pd.date_range(start=start_time, periods=6, freq="h")
    obs = obs.assign_coords(time=times)
    obs.name = WIND_SPEED_VARIABLE
    return obs


def tifs_to_nc(tif_paths: List[str], out_nc: str, attributes: dict[str, str]) -> None:
    """
    Convert one or more 6-band WindTopo TIFs to a single NetCDF file.
    All TIFs are concatenated along the time dimension before writing.
    """
    logging.info(f"[tifs_to_nc] Processing {len(tif_paths)} file(s)")

    all_das = []
    for idx, p in enumerate(tif_paths, start=1):
        if idx % 50 == 0:
            logging.info(f"Processing: {idx}/{len(tif_paths)}")
        all_das.append(_read_one_tif(p))
    wind = xr.concat(all_das, dim="time").sortby("time")
    all_das = None  # free references

    logging.info(f"  Combined shape: {wind.shape}")

    ds = wind.to_dataset(name=WIND_SPEED_VARIABLE)
    ds.attrs.update(attributes)
    ds["lat"].attrs.update(
        standard_name="latitude", long_name="latitude", units="degrees_north"
    )
    ds["lon"].attrs.update(
        standard_name="longitude", long_name="longitude", units="degrees_east"
    )

    # Remove _FillValue from attrs to avoid conflict with encoding
    ds[WIND_SPEED_VARIABLE].attrs.pop("_FillValue", None)

    Path(out_nc).parent.mkdir(parents=True, exist_ok=True)
    encoding = {
        WIND_SPEED_VARIABLE: {
            "zlib": True,
            "complevel": 5,
            "dtype": "float32",
            "_FillValue": -9999.0,
        }
    }
    logging.info(f"  Writing NC -> {out_nc}")
    ds.to_netcdf(out_nc, engine="netcdf4", encoding=encoding)
    logging.info("  NC saved.")


# =============================================================================
# Step 2 – NC temporal mean → TIF
# =============================================================================

def nc_mean_to_tif(nc_path: str, out_tif: str) -> None:
    """
    Open the NC file, compute the temporal mean over all time steps,
    and save as GeoTIFF.
    """
    logging.info(f"[nc_mean_to_tif] Opening: {nc_path}")

    ds = xr.open_dataset(nc_path)
    da = ds[WIND_SPEED_VARIABLE]
    logging.info(f"  Shape: {da.shape}  dims: {da.dims}")

    logging.info("  Computing temporal mean ...")
    da_mean = da.mean("time").compute()
    logging.info("  Done.")

    da_mean = da_mean.rename({"lat": "y", "lon": "x"})
    da_mean = da_mean.rio.set_spatial_dims(x_dim="x", y_dim="y")
    da_mean = da_mean.rio.write_crs("EPSG:4326")

    Path(out_tif).parent.mkdir(parents=True, exist_ok=True)
    da_mean.rio.to_raster(out_tif)
    logging.info(f"  Mean TIF saved -> {out_tif}")


# =============================================================================
# Step 3 – elevation raster and cf_cap_scale
# =============================================================================

def _get_grid(nc_path: str) -> tuple[Affine, tuple[int, int]]:
    """Return the affine transform (EPSG:4326) and (rows, columns) of the WindTopo NetCDF grid, north to south."""
    with xr.open_dataset(nc_path) as ds:
        lat, lon = ds["lat"].values, ds["lon"].values
    if lat[0] < lat[-1]:
        raise ValueError(f"{nc_path} has south-to-north latitudes; the rasters expect north to south")
    res_x, res_y = lon[1] - lon[0], lat[0] - lat[1]
    return Affine(res_x, 0, lon[0] - res_x / 2, 0, -res_y, lat[0] + res_y / 2), (lat.size, lon.size)


def _write_raster(path: Path, bands: list[np.ndarray], descriptions: list[str], transform: Affine,
                  settings: dict[str, str]) -> None:
    """Write float32 bands (EPSG:4326, NaN = no data) with their descriptions and the settings as tags."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(path, "w", driver="GTiff", height=bands[0].shape[0], width=bands[0].shape[1],
                       count=len(bands), dtype="float32", crs="EPSG:4326", transform=transform, nodata=np.nan,
                       compress="deflate") as raster:
        for number, (band, description) in enumerate(zip(bands, descriptions), start=1):
            raster.write(band.astype("float32"), number)
            raster.set_band_description(number, description)
    write_tif_cache_settings(path, settings)


def write_elevation_raster(dem_dir: Path, nc_path: str, out_tif: Path) -> np.ndarray:
    """Write the mean DEM elevation (m) per WindTopo pixel and return it; later tiles fill the NaN of earlier ones."""
    tiles = sorted(dem_dir.glob("*.tif"))
    if not tiles:
        raise FileNotFoundError(f"No DEM tiles (.tif) found in {dem_dir}")
    transform, shape = _get_grid(nc_path)
    elevation = np.full(shape, np.nan)
    for tile in tiles:
        tile_mean = np.full(shape, np.nan)
        with rasterio.open(tile) as dem:
            reproject(rasterio.band(dem, 1), tile_mean, src_transform=dem.transform, src_crs=dem.crs,
                      src_nodata=dem.nodata, dst_transform=transform, dst_crs="EPSG:4326", dst_nodata=np.nan,
                      resampling=Resampling.average)
        elevation = np.where(np.isnan(elevation), tile_mean, elevation)
    _write_raster(out_tif, [elevation], ["mean elevation of the 30 m DEM cells (m)"], transform,
                  {"dem_dir": dem_dir.as_posix(), "n_tiles": len(tiles)})
    logging.info(f"  Elevation TIF saved -> {out_tif} ({np.nanmin(elevation):.0f} to {np.nanmax(elevation):.0f} m)")
    return elevation


def compute_cf_cap_scale(nc_path: str, elevation: np.ndarray, turbine_type: str,
                         cap: float) -> tuple[np.ndarray, np.ndarray]:
    """Return (mean CF of the density-corrected hourly WindTopo series, cf_cap_scale) per pixel; the NetCDF is read in row blocks."""
    power_curve = compute_smooth_power_curve(turbine_type)[turbine_type.replace("/", "_")]
    mean_cf = np.full(elevation.shape, np.nan)
    with xr.open_dataset(nc_path) as ds:
        wind = ds[WIND_SPEED_VARIABLE]
        n_rows = wind.sizes["lat"]
        time_start = time.time()
        for first in range(0, n_rows, CF_CAP_BLOCK_ROWS):
            rows = slice(first, min(first + CF_CAP_BLOCK_ROWS, n_rows))
            speeds = wind.isel(lat=rows).values
            speeds = speeds.reshape(speeds.shape[0], -1)
            altitude = elevation[rows].ravel() + HUB_HEIGHT_M
            valid = np.isfinite(speeds[0])
            no_elevation = valid & np.isnan(altitude)
            if no_elevation.any():
                raise ValueError(f"{no_elevation.sum()} WindTopo pixels in rows {rows.start}-{rows.stop} have no DEM elevation")
            block_cf = np.full(speeds.shape[1], np.nan)
            if valid.any():
                block_cf[valid] = get_mean_capacity_factor(speeds[:, valid], altitude[valid], power_curve,
                                                           POWER_CURVE_STEP)
            mean_cf[rows] = block_cf.reshape(-1, elevation.shape[1])
            if (first // CF_CAP_BLOCK_ROWS) % 10 == 0:
                logging.info(f"  cf_cap_scale: rows {rows.stop}/{n_rows}, {(time.time() - time_start) / 60:.1f} min")
    return mean_cf, get_cf_cap_scale(mean_cf, CF_COMPRESSION_THRESHOLD, cap)


def write_cf_cap_scale(nc_path: str, elevation: np.ndarray, out_tif: Path, turbine_type: str, cap: float,
                       settings: dict[str, str]) -> None:
    """Write cf_cap_scale (band 1) and the mean CF before compression (band 2) per WindTopo pixel."""
    mean_cf, scale = compute_cf_cap_scale(nc_path, elevation, turbine_type, cap)
    transform, _ = _get_grid(nc_path)
    _write_raster(out_tif, [scale, mean_cf],
                  ["cf_cap_scale (-)", f"mean CF of the density-corrected WindTopo series, {turbine_type} (-)"],
                  transform, settings)
    valid = np.isfinite(mean_cf)
    logging.info(f"  cf_cap_scale TIF saved -> {out_tif}")
    logging.info(f"  max mean CF {np.nanmax(mean_cf):.3f} before, {np.nanmax(mean_cf * scale):.3f} after the cap; "
                 f"{(scale[valid] < 1).mean() * 100:.1f} % of {valid.sum()} pixels have cf_cap_scale < 1")


def _with_test_suffix(path: Path, test_mode: bool) -> Path:
    """Return path with _test before the extension in test mode."""
    return path.with_name(f"{path.stem}_test{path.suffix}") if test_mode else path


# =============================================================================
# Main
# =============================================================================

def main(config: PipelineConfig) -> None:
    """Write the WindTopo NetCDF, its mean TIF, the elevation raster and cf_cap_scale; each is skipped if it exists."""
    test_mode = not config.processing.windtopo_full_year
    recompute = config.processing.recompute_cached_files

    tif_dir = config.paths.wind_historical_tif_dir
    nc_dir  = config.paths.wind_historical_nc_dir
    suffix  = "_test" if test_mode else ""
    out_nc  = nc_dir / WINDTOPO_NC_FILE_NAME.replace(".nc", f"{suffix}.nc")
    out_tif = nc_dir / WINDTOPO_MEAN_TIF_FILE_NAME.replace(".tif", f"{suffix}.tif")

    cache_settings = {"source_tif_dir": tif_dir.as_posix()}
    if check_cached_file(out_nc, cache_settings, recompute):
        logging.info(f"WindTopo NC already exists - skipping NC and mean TIF: {out_nc}")
    else:
        tif_files = sorted(tif_dir.glob("*.tif"))
        if not tif_files:
            raise FileNotFoundError(f"No .tif files found in {tif_dir}")

        if test_mode:
            tif_files = tif_files[:1]
            logging.info(f"TEST MODE: 1 file -> {tif_files[0].name}")
        else:
            logging.info(f"FULL MODE: {len(tif_files)} files")

        tifs_to_nc([str(p) for p in tif_files], str(out_nc), get_cache_attributes(cache_settings))
        nc_mean_to_tif(str(out_nc), str(out_tif))

    elevation_tif = _with_test_suffix(config.paths.elevation_tif, test_mode)
    if elevation_tif.exists() and not recompute:
        logging.info(f"Elevation TIF already exists - skipping: {elevation_tif}")
        with rasterio.open(elevation_tif) as raster:
            elevation = raster.read(1).astype("float64")
    else:
        elevation = write_elevation_raster(config.paths.dem_dir, str(out_nc), elevation_tif)

    turbine_type = config.processing.turbine_type
    scale_settings = {"cf_cap": config.processing.cf_cap, "cf_threshold": CF_COMPRESSION_THRESHOLD,
                      "hub_height_m": HUB_HEIGHT_M, "turbine_type": turbine_type}
    scale_tif = _with_test_suffix(config.paths.cf_cap_scale_tif, test_mode)
    if scale_tif.exists() and not recompute and read_cache_settings(scale_tif) == {
            key: str(value) for key, value in scale_settings.items()}:
        logging.info(f"cf_cap_scale TIF already exists with the same settings - skipping: {scale_tif}")
    else:
        write_cf_cap_scale(str(out_nc), elevation, scale_tif, turbine_type, config.processing.cf_cap, scale_settings)

    logging.info("=" * 60)
    logging.info("Done.")
    logging.info(f"  NC           : {out_nc}")
    logging.info(f"  TIF          : {out_tif}")
    logging.info(f"  elevation    : {elevation_tif}")
    logging.info(f"  cf_cap_scale : {scale_tif}")
    logging.info("=" * 60)
