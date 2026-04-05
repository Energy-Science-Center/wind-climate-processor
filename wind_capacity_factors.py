import os
import time
from pathlib import Path

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

import numpy as np
import dask
import xarray as xr
from dask.diagnostics import ProgressBar

from wind_turbine_utils import (
    CH_TURBINES,
    compute_smooth_power_curve,
    compute_wind_power,
)
BC_SUBDAILY_CHUNKS = {"time": 2920, "lat": 128, "lon": 128}
NC_ENCODING_DEFAULTS = {
    "zlib": True,
    "complevel": 3,
    "chunksizes": tuple(BC_SUBDAILY_CHUNKS.values()),
}


def _deep_merge(base: dict, overrides: dict) -> dict:
    for k, v in overrides.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_merge(base[k], v)
        else:
            base[k] = v
    return base


def load_config():
    path = Path(__file__).parent / "modules_playlist" / "compute_wind_power.toml"
    with open(path, "rb") as f:
        return tomllib.load(f)


def main(overrides: dict = None):
    config = load_config()
    if overrides:
        _deep_merge(config, overrides)

    scenarios = config.get("processing", {}).get("scenarios", ["rcp85"])
    paths = config.get("paths", {})
    wind_downscaled_dir = Path(paths.get("wind_downscaled_dir", "data/1_inputs/climate_wind/downscaled_data"))
    wind_capacity_factor_dir = Path(paths.get("wind_capacity_factor_dir", "data/1_inputs/climate_wind/capacity_factor_1h_250m"))

    os.environ["OMP_NUM_THREADS"] = os.environ.get("OMP_NUM_THREADS", "1")
    os.environ["MKL_NUM_THREADS"] = os.environ.get("MKL_NUM_THREADS", "1")
    os.environ["OPENBLAS_NUM_THREADS"] = os.environ.get("OPENBLAS_NUM_THREADS", "1")
    os.environ["NUMEXPR_NUM_THREADS"] = os.environ.get("NUMEXPR_NUM_THREADS", "1")

    dask_workers = config.get("processing", {}).get("dask_num_workers", 4)
    dask_threads = config.get("processing", {}).get("dask_threads_per_worker", 9)
    dask.config.set({"logging.distributed": "error"})
    dask.config.set(num_workers=dask_workers, threads_per_worker=dask_threads)
    dask.config.set({"array.chunk-size": "400MiB"})
    print(f"Dask: {dask_workers} workers × {dask_threads} threads = {dask_workers * dask_threads} total threads")

    time_start = time.time()
    print("Computing smoothed power curves...")
    power_curves_smoothed = {
        turbine: compute_smooth_power_curve(turbine) for turbine in CH_TURBINES
    }

    turbine_type = config.get("processing", {}).get("turbine_type", "E-92/2350")
    wind_capacity_factor_dir.mkdir(parents=True, exist_ok=True)

    for climate_scenario in scenarios:
        print(f"\nLoading wind data for {climate_scenario}...")

        nc_file = wind_downscaled_dir / f"wind_speed_100m_downscaled_{climate_scenario}.nc"
        if not nc_file.exists():
            print(f"File not found: {nc_file}. Skipping.")
            continue

        ds_wind = xr.open_dataset(nc_file).chunk(BC_SUBDAILY_CHUNKS)
        wind_var = list(ds_wind.data_vars.keys())[0]

        # Build valid spatial mask from first timestep — consistent with
        # wind_bias_correction.py which encodes invalid pixels as NaN
        valid_mask = ds_wind[wind_var].isel(time=0).notnull().compute()
        n_lat, n_lon = len(ds_wind.lat), len(ds_wind.lon)
        valid_idx = np.where(valid_mask.values.ravel())[0]
        row_idx, col_idx = np.unravel_index(valid_idx, (n_lat, n_lon))
        n_valid = len(valid_idx)
        print(f"Valid spatial pixels: {n_valid}/{n_lat*n_lon} ({n_valid/(n_lat*n_lon)*100:.1f}%)")

        # Stack to (time, pixel), keep only valid pixels — skip NaN computation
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

        var_name = turbine_type.replace("/", "_")
        print(f"Computing wind power for {climate_scenario}...")
        with ProgressBar(dt=60):
            da_power_valid = compute_wind_power(
                da_wind_valid,
                power_curves_smoothed[turbine_type][var_name],
                var_name,
                step=0.01,
                parallelized=True,
            )
            da_power_valid.name = var_name

            # Reconstruct full (time, lat, lon) grid — invalid pixels become NaN
            da_power_full = (
                da_power_valid
                .set_index(pixel=["lat", "lon"])
                .unstack("pixel")
                .reindex(lat=ds_wind.lat, lon=ds_wind.lon)
                .transpose("time", "lat", "lon")
            )

            nc_encoding = {var_name: NC_ENCODING_DEFAULTS}
            output_path = wind_capacity_factor_dir / f"wind_power_{climate_scenario}.nc"
            da_power_full.to_dataset(name=var_name).to_netcdf(output_path, encoding=nc_encoding)
            print(f"Saved: {output_path}")

    print(
        "Time to compute wind power for all turbines: ",
        (time.time() - time_start) / 60,
        " minutes.",
    )


if __name__ == "__main__":
    main()
