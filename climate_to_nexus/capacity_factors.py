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

import netCDF4
import numpy as np
import pandas as pd
import dask
import rasterio
import xarray as xr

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
BAND_ROWS = BC_SUBDAILY_CHUNKS["lat"]          # latitude rows computed and written together
TIME_CHUNK_HOURS = BC_SUBDAILY_CHUNKS["time"]  # hours computed and written together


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
    partial_path = out_path.with_name(out_path.name + ".partial")
    with xr.open_dataset(in_path) as ds_wind:
        wind = ds_wind[WIND_SPEED_VARIABLE]
        n_time, n_lat, n_lon = wind.sizes["time"], wind.sizes["lat"], wind.sizes["lon"]
        valid_grid = wind.isel(time=0).notnull().values
        if np.isnan(elevation_m[valid_grid]).any() or np.isnan(cf_cap_scale[valid_grid]).any():
            raise ValueError(f"{(np.isnan(elevation_m) | np.isnan(cf_cap_scale))[valid_grid].sum()} pixels with "
                             "wind data have no elevation or cf_cap_scale")
        logging.info(f"  Valid spatial pixels: {valid_grid.sum()}/{n_lat * n_lon} ({valid_grid.mean() * 100:.1f}%)")

        with netCDF4.Dataset(partial_path, "w") as out:
            _create_output(out, ds_wind, turbine_type, cache_settings, n_time)
            variable = out[CAPACITY_FACTOR_VARIABLE]
            time_start = time.time()
            for row_start in range(0, n_lat, BAND_ROWS):
                rows = slice(row_start, min(row_start + BAND_ROWS, n_lat))
                if valid_grid[rows].any():
                    for hour_start in range(0, n_time, TIME_CHUNK_HOURS):
                        hours = slice(hour_start, min(hour_start + TIME_CHUNK_HOURS, n_time))
                        variable[hours, rows, :] = _compute_band(
                            wind.isel(time=hours, lat=rows), valid_grid[rows], elevation_m[rows], cf_cap_scale[rows],
                            power_curve, var_name)
                else:
                    variable[:, rows, :] = np.nan
                logging.info(f"  Rows {rows.start}-{rows.stop} of {n_lat} done "
                             f"({(time.time() - time_start) / 60:.1f} minutes)")
    partial_path.replace(out_path)
    logging.info(f"  Saved: {out_path}")


def _create_output(out: netCDF4.Dataset, ds_wind: xr.Dataset, turbine_type: str,
                   cache_settings: dict[str, str], n_time: int) -> None:
    """Create the (time, lat, lon) capacity factor variable with the coordinates and attributes of the wind file."""
    sizes = {"time": n_time, "lat": ds_wind.sizes["lat"], "lon": ds_wind.sizes["lon"]}
    for dim, size in sizes.items():
        out.createDimension(dim, size)
    times, units, calendar = xr.coding.times.encode_cf_datetime(ds_wind.time.values)
    time_variable = out.createVariable("time", times.dtype, ("time",))
    time_variable[:] = times
    time_variable.units, time_variable.calendar = units, calendar
    for dim in ("lat", "lon"):
        coordinate = out.createVariable(dim, "f8", (dim,))
        coordinate[:] = ds_wind[dim].values
        coordinate.setncatts({key: str(value) for key, value in ds_wind[dim].attrs.items()})
    variable = out.createVariable(CAPACITY_FACTOR_VARIABLE, "f8", ("time", "lat", "lon"), zlib=True,
                                  complevel=get_nc_encoding(sizes)["complevel"],
                                  chunksizes=get_nc_encoding(sizes)["chunksizes"], fill_value=np.nan)
    variable.turbine_type = turbine_type
    out.setncatts(get_cache_attributes(cache_settings))


def _compute_band(wind: xr.DataArray, valid_rows: np.ndarray, elevation_m: np.ndarray, cf_cap_scale: np.ndarray,
                  power_curve: pd.Series, var_name: str) -> np.ndarray:
    """Return the capacity factors (time, lat, lon) of a block of rows; pixels without data are NaN."""
    n_time, n_lat, n_lon = wind.shape
    valid_idx = np.where(valid_rows.ravel())[0]
    speeds = wind.values.reshape(n_time, -1)[:, valid_idx]
    pixel_wind = xr.DataArray(speeds, dims=("time", "pixel")).chunk({"time": BC_SUBDAILY_CHUNKS["time"], "pixel": -1})
    power = compute_wind_power_at_altitude(
        pixel_wind,
        xr.DataArray(elevation_m.ravel()[valid_idx] + HUB_HEIGHT_M, dims="pixel"),
        xr.DataArray(cf_cap_scale.ravel()[valid_idx], dims="pixel"),
        power_curve, var_name, step=0.01).values
    block = np.full((n_time, n_lat * n_lon), np.nan)
    block[:, valid_idx] = power
    return block.reshape(n_time, n_lat, n_lon)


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
