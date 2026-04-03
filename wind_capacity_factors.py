import os
import time
from datetime import date
from pathlib import Path

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

import dask
import xarray as xr
from dask.diagnostics import ProgressBar

from wind_turbine_utils import (
    CH_TURBINES,
    compute_smooth_power_curve,
    compute_wind_power,
)
import numcodecs

COMPRESSED_ZARR_ENCODING = {
    "compressor": numcodecs.Blosc(cname="zstd", clevel=3, shuffle=numcodecs.Blosc.SHUFFLE)
}
BC_SUBDAILY_CHUNKS = {"time": 2920, "lat": 128, "lon": 128}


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
    path_data_processed = Path(config.get("paths", {}).get("path_data_processed", "data/1_inputs/climate_wind"))

    os.environ["OMP_NUM_THREADS"] = os.environ.get("OMP_NUM_THREADS", "1")
    os.environ["MKL_NUM_THREADS"] = os.environ.get("MKL_NUM_THREADS", "1")
    os.environ["OPENBLAS_NUM_THREADS"] = os.environ.get("OPENBLAS_NUM_THREADS", "1")
    os.environ["NUMEXPR_NUM_THREADS"] = os.environ.get("NUMEXPR_NUM_THREADS", "1")

    dask.config.set({"logging.distributed": "error"})
    dask.config.set(num_workers=15, threads_per_worker=16)
    dask.config.set({"array.chunk-size": "400MiB"})

    time_start = time.time()
    print("Computing smoothed power curves...")
    power_curves_smoothed = {
        turbine: compute_smooth_power_curve(turbine) for turbine in CH_TURBINES
    }

    turbine_type = "E-92/2350"
    path_wind_100m = path_data_processed / "downscaled_data"

    for climate_scenario in scenarios:
        print(f"\nLoading wind data for {climate_scenario}...")

        nc_files = list(path_wind_100m.glob(f"*_{climate_scenario}*_final.nc"))
        if not nc_files:
            print(f"No *_{climate_scenario}*_final.nc files found in {path_wind_100m}. Skipping.")
            continue

        ds_wind = xr.open_mfdataset(
            nc_files,
            combine="by_coords",
            parallel=True,
        ).chunk(BC_SUBDAILY_CHUNKS)
        wind_var = list(ds_wind.data_vars.keys())[0]

        output_path_root = path_data_processed / "capacity_factor_1h_250m"
        output_path_root.mkdir(parents=True, exist_ok=True)

        print(f"Computing wind power for {climate_scenario}...")
        with ProgressBar(dt=60):
            ds_wind_power = compute_wind_power(
                ds_wind[wind_var],
                power_curves_smoothed[turbine_type][turbine_type.replace("/", "_")],
                turbine_type.replace("/", "_"),
                step=0.01,
                parallelized=True,
            ).to_dataset()

            zarr_encoding = {
                var: {
                    "compressor": COMPRESSED_ZARR_ENCODING["compressor"],
                    "chunks": tuple(BC_SUBDAILY_CHUNKS.values()),
                }
                for var in ds_wind_power.data_vars
            }
            output_path = output_path_root / f"wind_power_{climate_scenario}_{date.today():%Y%m%d}.zarr"
            ds_wind_power.to_zarr(output_path, mode="w", encoding=zarr_encoding)
            print(f"Saved: {output_path}")

    print(
        "Time to compute wind power for all turbines: ",
        (time.time() - time_start) / 60,
        " minutes.",
    )


if __name__ == "__main__":
    main()
