import os
import time

import numpy as np
import dask
import xarray as xr
from dask.diagnostics import ProgressBar

from climate_to_nexus.config import PipelineConfig
from climate_to_nexus.constants import (
    CAPACITY_FACTOR_VARIABLE,
    WIND_SPEED_VARIABLE,
    CAPACITY_FACTOR_YEAR_FILE_NAME,
    DOWNSCALED_FILE_NAME,
)
from climate_to_nexus.power_curves import (
    compute_smooth_power_curve,
    compute_wind_power,
)
BC_SUBDAILY_CHUNKS = {"time": 2920, "lat": 128, "lon": 128}


def get_nc_encoding(sizes: dict[str, int]) -> dict:
    """Return the NetCDF encoding of a (time, lat, lon) variable; chunks never exceed the dimension sizes."""
    return {
        "zlib": True,
        "complevel": 3,
        "chunksizes": tuple(min(BC_SUBDAILY_CHUNKS[dim], sizes[dim]) for dim in ("time", "lat", "lon")),
    }


def main(config: PipelineConfig) -> None:
    """Write hourly capacity factors per RCP and climate year to capacity_factor_year_dir (one NetCDF each)."""
    wind_downscaled_dir = config.paths.wind_downscaled_dir
    wind_capacity_factor_dir = config.capacity_factor_year_dir

    os.environ["OMP_NUM_THREADS"] = os.environ.get("OMP_NUM_THREADS", "1")
    os.environ["MKL_NUM_THREADS"] = os.environ.get("MKL_NUM_THREADS", "1")
    os.environ["OPENBLAS_NUM_THREADS"] = os.environ.get("OPENBLAS_NUM_THREADS", "1")
    os.environ["NUMEXPR_NUM_THREADS"] = os.environ.get("NUMEXPR_NUM_THREADS", "1")

    dask_workers = config.performance.dask_num_workers
    dask_threads = config.performance.dask_threads_per_worker
    dask.config.set({"logging.distributed": "error"})
    dask.config.set(num_workers=dask_workers, threads_per_worker=dask_threads)
    dask.config.set({"array.chunk-size": "400MiB"})
    print(f"Dask: {dask_workers} workers × {dask_threads} threads = {dask_workers * dask_threads} total threads")

    time_start = time.time()
    print("Computing the smoothed power curve...")

    turbine_type = config.processing.turbine_type
    power_curve_smoothed = compute_smooth_power_curve(turbine_type)
    var_name = turbine_type.replace("/", "_")
    wind_capacity_factor_dir.mkdir(parents=True, exist_ok=True)

    for rcp in config.processing.rcps:
        climate_years = config.get_climate_years(rcp)
        print(f"\nRCP {rcp}: climate years = {climate_years}")

        # ── Per-year pass ─────────────────────────────────────────────────────────────
        # Process one year at a time to stay memory-safe.
        # Skip years whose per-year output file already exists.
        for climate_year in climate_years:
            per_year_path = wind_capacity_factor_dir / \
                CAPACITY_FACTOR_YEAR_FILE_NAME.format(rcp=rcp, climate_year=climate_year)

            if per_year_path.exists():
                print(f"  SKIP {rcp} {climate_year} — {per_year_path.name} already exists")
                continue

            in_path = wind_downscaled_dir / \
                DOWNSCALED_FILE_NAME.format(rcp=rcp, climate_year=climate_year)
            if not in_path.exists():
                raise FileNotFoundError(f"Downscaled wind speed for {rcp} {climate_year} not found: {in_path}")

            print(f"\n  Processing {rcp} {climate_year} …")
            ds_wind = xr.open_dataset(in_path).chunk(BC_SUBDAILY_CHUNKS)
            wind_var = WIND_SPEED_VARIABLE

            # Build valid spatial mask from first timestep
            valid_mask = ds_wind[wind_var].isel(time=0).notnull().compute()
            n_lat, n_lon = len(ds_wind.lat), len(ds_wind.lon)
            valid_idx = np.where(valid_mask.values.ravel())[0]
            row_idx, col_idx = np.unravel_index(valid_idx, (n_lat, n_lon))
            n_valid = len(valid_idx)
            print(f"  Valid spatial pixels: {n_valid}/{n_lat*n_lon} ({n_valid/(n_lat*n_lon)*100:.1f}%)")

            # Stack to (time, pixel), keep only valid pixels
            da_wind_valid = (
                ds_wind[wind_var]
                .stack(pixel=("lat", "lon"))
                .isel(pixel=valid_idx)
                .reset_index("pixel")
                .assign_coords(
                    lat=("pixel", ds_wind.lat.values[row_idx]),
                    lon=("pixel", ds_wind.lon.values[col_idx]),
                )
                .chunk({"time": BC_SUBDAILY_CHUNKS["time"], "pixel": -1})
            )

            print(f"  Computing wind power …")
            with ProgressBar(dt=60):
                da_power_valid = compute_wind_power(
                    da_wind_valid,
                    power_curve_smoothed[var_name],
                    var_name,
                    step=0.01,
                    parallelized=True,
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
                da_power_full.to_dataset(name=CAPACITY_FACTOR_VARIABLE).to_netcdf(
                    per_year_path, encoding={CAPACITY_FACTOR_VARIABLE: get_nc_encoding(dict(da_power_full.sizes))})
            print(f"  Saved: {per_year_path}")
            ds_wind.close()

    print(
        "Time to compute wind power for all turbines: ",
        (time.time() - time_start) / 60,
        " minutes.",
    )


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
