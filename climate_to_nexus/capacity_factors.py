"""
Stage 2: hourly capacity factors from the downscaled wind speeds.

Author: Yann Yasser Haddad (integrated by Jara Spaete)

Applies the smoothed power curve of turbine_type to every hour and pixel and writes one NetCDF per
RCP and climate year (capacity_factor, 0-1) to wind_capacity_factor_dir/temp. Stages 3 and 4 read
them with read_capacity_factors.

The power curve of each pixel is corrected to the air density at its hub altitude (DEM elevation plus
HUB_HEIGHT_M, Stage 0 elevation raster), and the hourly CF is multiplied by the cf_cap_scale of its pixel.
"""

import logging
import time
from pathlib import Path

import numpy as np
import pandas as pd
import dask
import rasterio
import xarray as xr
from dask.diagnostics import ProgressBar

from climate_to_nexus.cached_files import check_cached_file, get_cache_attributes, read_cache_settings
from climate_to_nexus.config import PipelineConfig
from climate_to_nexus.constants import (
    CAPACITY_FACTOR_VARIABLE,
    CF_COMPRESSION_THRESHOLD,
    HUB_HEIGHT_M,
    WIND_SPEED_VARIABLE,
    CAPACITY_FACTOR_YEAR_FILE_NAME,
    DOWNSCALED_FILE_NAME,
)
from climate_to_nexus.power_curves import (
    compute_smooth_power_curve,
    compute_wind_power_at_altitude,
)
BC_SUBDAILY_CHUNKS = {"time": 2920, "lat": 128, "lon": 128}
PROGRESS_INTERVAL_S = 60   # seconds between two updates of the Dask progress bar


def get_nc_encoding(sizes: dict[str, int]) -> dict:
    """Return the NetCDF encoding of a (time, lat, lon) variable; chunks never exceed the dimension sizes."""
    return {
        "zlib": True,
        "complevel": 3,
        "chunksizes": tuple(min(BC_SUBDAILY_CHUNKS[dim], sizes[dim]) for dim in ("time", "lat", "lon")),
    }


def read_pixel_raster(path: Path, lat: np.ndarray, lon: np.ndarray) -> np.ndarray:
    """Return band 1 of a Stage 0 raster (EPSG:4326) on the (lat, lon) grid of a wind file; raise if the grids differ."""
    with rasterio.open(path) as raster:
        values = raster.read(1).astype("float64")
        transform = raster.transform
    raster_lat = transform.f + (np.arange(values.shape[0]) + 0.5) * transform.e
    raster_lon = transform.c + (np.arange(values.shape[1]) + 0.5) * transform.a
    if values.shape != (lat.size, lon.size) or not (np.allclose(raster_lat, lat, atol=1e-6)
                                                     and np.allclose(raster_lon, lon, atol=1e-6)):
        raise ValueError(f"{path} is not on the grid of the downscaled wind files")
    return values


def get_cache_settings(config: PipelineConfig) -> dict[str, str]:
    """Return the settings that decide the values of the capacity factor files."""
    return {"turbine_type": config.processing.turbine_type, "cf_cap": config.processing.cf_cap,
            "cf_threshold": CF_COMPRESSION_THRESHOLD, "hub_height_m": HUB_HEIGHT_M}


def write_capacity_factor_year(in_path: Path, out_path: Path, power_curve: pd.Series, var_name: str,
                               turbine_type: str, elevation_m: np.ndarray, cf_cap_scale: np.ndarray,
                               cache_settings: dict[str, str]) -> None:
    """Write the hourly capacity factors (time, lat, lon) of one downscaled wind file; NaN pixels stay NaN.

    elevation_m and cf_cap_scale are (lat, lon) rasters on the grid of the wind file.
    """
    ds_wind = xr.open_dataset(in_path).chunk(BC_SUBDAILY_CHUNKS)

    # Build valid spatial mask from first timestep
    valid_mask = ds_wind[WIND_SPEED_VARIABLE].isel(time=0).notnull().compute()
    n_lat, n_lon = len(ds_wind.lat), len(ds_wind.lon)
    valid_idx = np.where(valid_mask.values.ravel())[0]
    row_idx, col_idx = np.unravel_index(valid_idx, (n_lat, n_lon))
    n_valid = len(valid_idx)
    hub_altitude = elevation_m[row_idx, col_idx] + HUB_HEIGHT_M
    scale = cf_cap_scale[row_idx, col_idx]
    if np.isnan(hub_altitude).any() or np.isnan(scale).any():
        raise ValueError(f"{np.isnan(hub_altitude).sum()} pixels with wind data have no elevation or cf_cap_scale")
    logging.info(f"  Valid spatial pixels: {n_valid}/{n_lat*n_lon} ({n_valid/(n_lat*n_lon)*100:.1f}%)")

    # Stack to (time, pixel), keep only valid pixels
    da_wind_valid = (
        ds_wind[WIND_SPEED_VARIABLE]
        .stack(pixel=("lat", "lon"))
        .isel(pixel=valid_idx)
        .reset_index("pixel")
        .assign_coords(
            lat=("pixel", ds_wind.lat.values[row_idx]),
            lon=("pixel", ds_wind.lon.values[col_idx]),
        )
        .chunk({"time": BC_SUBDAILY_CHUNKS["time"], "pixel": -1})
    )

    logging.info("  Computing wind power ...")
    with ProgressBar(dt=PROGRESS_INTERVAL_S):
        da_power_valid = compute_wind_power_at_altitude(
            da_wind_valid,
            xr.DataArray(hub_altitude, dims="pixel"),
            xr.DataArray(scale, dims="pixel"),
            power_curve,
            var_name,
            step=0.01,
        )
        da_power_valid.name = var_name

        # Reconstruct full (time, lat, lon) grid — invalid pixels → NaN
        da_power_full = (
            da_power_valid
            .set_index(pixel=["lat", "lon"])
            .unstack("pixel")
            .reindex(lat=ds_wind.lat, lon=ds_wind.lon)
            .transpose("time", "lat", "lon")
        )

        da_power_full.attrs["turbine_type"] = turbine_type
        capacity_factor_dataset = da_power_full.to_dataset(name=CAPACITY_FACTOR_VARIABLE)
        capacity_factor_dataset.attrs.update(get_cache_attributes(cache_settings))
        capacity_factor_dataset.to_netcdf(
            out_path, encoding={CAPACITY_FACTOR_VARIABLE: get_nc_encoding(dict(da_power_full.sizes))})
    logging.info(f"  Saved: {out_path}")
    ds_wind.close()


def main(config: PipelineConfig) -> None:
    """Write hourly capacity factors per RCP and climate year to capacity_factor_year_dir (one NetCDF each)."""
    wind_downscaled_dir = config.wind_downscaled_output_dir
    wind_capacity_factor_dir = config.capacity_factor_year_dir

    dask_threads = config.performance.dask_threads
    dask_settings = {"scheduler": "threads", "num_workers": dask_threads, "array.chunk-size": "400MiB"}
    logging.info(f"Dask: {dask_threads} threads")

    time_start = time.time()
    logging.info("Computing the smoothed power curve...")

    turbine_type = config.processing.turbine_type
    cache_settings = get_cache_settings(config)
    scale_settings = read_cache_settings(config.paths.cf_cap_scale_tif)
    if scale_settings != {key: str(value) for key, value in cache_settings.items()}:
        raise ValueError(f"{config.paths.cf_cap_scale_tif} was made with other settings than this run "
                         f"(stored, current): {scale_settings}, {cache_settings}. Rerun Stage 0 with recompute_cached_files = true.")
    power_curve_smoothed = compute_smooth_power_curve(turbine_type)
    var_name = turbine_type.replace("/", "_")
    wind_capacity_factor_dir.mkdir(parents=True, exist_ok=True)

    first_rcp = config.processing.rcps[0]
    first_wind_path = wind_downscaled_dir / DOWNSCALED_FILE_NAME.format(
        rcp=first_rcp, climate_year=config.get_climate_years(first_rcp)[0])
    if not first_wind_path.exists():
        raise FileNotFoundError(f"Downscaled wind speed not found: {first_wind_path}")
    with xr.open_dataset(first_wind_path) as ds_first:
        grid_lat, grid_lon = ds_first.lat.values, ds_first.lon.values
    elevation_m = read_pixel_raster(config.paths.elevation_tif, grid_lat, grid_lon)
    cf_cap_scale = read_pixel_raster(config.paths.cf_cap_scale_tif, grid_lat, grid_lon)

    with dask.config.set(dask_settings):
        for rcp in config.processing.rcps:
            climate_years = config.get_climate_years(rcp)
            logging.info(f"RCP {rcp}: climate years = {climate_years}")

            # One year at a time to stay memory-safe; years with a valid cached file are skipped.
            for climate_year in climate_years:
                per_year_path = wind_capacity_factor_dir / \
                    CAPACITY_FACTOR_YEAR_FILE_NAME.format(rcp=rcp, climate_year=climate_year)

                if check_cached_file(per_year_path, cache_settings, config.processing.recompute_cached_files):
                    logging.info(f"  SKIP {rcp} {climate_year} - {per_year_path.name} already exists")
                    continue

                in_path = wind_downscaled_dir / \
                    DOWNSCALED_FILE_NAME.format(rcp=rcp, climate_year=climate_year)
                if not in_path.exists():
                    raise FileNotFoundError(f"Downscaled wind speed for {rcp} {climate_year} not found: {in_path}")

                logging.info(f"  Processing {rcp} {climate_year} ...")
                write_capacity_factor_year(in_path, per_year_path, power_curve_smoothed[var_name], var_name,
                                           turbine_type, elevation_m, cf_cap_scale, cache_settings)

    logging.info(f"Time to compute the capacity factors: {(time.time() - time_start) / 60:.1f} minutes")


def read_capacity_factors(config: PipelineConfig, rcp: str) -> xr.DataArray:
    """Open the hourly capacity factors of all climate years of one RCP lazily, concatenated along time.

    Raises if a year file is missing or was computed for another turbine type.
    """
    paths = [config.capacity_factor_year_dir / CAPACITY_FACTOR_YEAR_FILE_NAME.format(rcp=rcp, climate_year=year)
             for year in config.get_climate_years(rcp)]
    missing = [str(path) for path in paths if not path.exists()]
    if missing:
        raise FileNotFoundError(f"Capacity factor files missing (run Stage 2): {missing}")
    capacity_factors = xr.open_mfdataset(paths, combine="by_coords")
    turbine_type = capacity_factors[CAPACITY_FACTOR_VARIABLE].attrs.get("turbine_type")
    if turbine_type != config.processing.turbine_type:
        raise ValueError(f"The capacity factor files of {rcp} are for turbine_type '{turbine_type}', "
                         f"not '{config.processing.turbine_type}'")
    return capacity_factors[CAPACITY_FACTOR_VARIABLE]
