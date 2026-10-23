import os
import time
from pathlib import Path

import numpy as np
import dask
import xarray as xr
from dask.diagnostics import ProgressBar

from climate_to_nexus.constants import (
    CAPACITY_FACTOR_FILE_NAME,
    CAPACITY_FACTOR_YEAR_FILE_NAME,
    DOWNSCALED_FILE_NAME,
)
from climate_to_nexus.power_curves import (
    CH_TURBINES,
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


def _deep_merge(base: dict, overrides: dict) -> dict:
    for k, v in overrides.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_merge(base[k], v)
        else:
            base[k] = v
    return base


def main(overrides: dict = None):
    config = {}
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

    perf = config.get("performance", {})
    dask_workers = perf.get("dask_num_workers", 4)
    dask_threads = perf.get("dask_threads_per_worker", 9)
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
    var_name = turbine_type.replace("/", "_")
    wind_capacity_factor_dir.mkdir(parents=True, exist_ok=True)

    # year_map flows in from run_pipeline.toml overrides: {rcp: {nexus_year_str: actual_year}}
    year_map = config.get("year_map", {})

    def _target_years_for(rcp: str) -> list:
        """Return sorted actual source years for this scenario.
        Uses year_map when available (pipeline mode); falls back to
        globbing existing input files (standalone mode)."""
        if rcp in year_map:
            return sorted(set(year_map[rcp].values()))
        per_year_files = sorted(wind_downscaled_dir.glob(
            DOWNSCALED_FILE_NAME.format(rcp=rcp, climate_year="*")))
        return [int(p.stem.split("_")[-1]) for p in per_year_files]

    for climate_scenario in scenarios:
        target_years = _target_years_for(climate_scenario)
        if not target_years:
            print(f"No target years found for {climate_scenario}. Skipping.")
            continue

        print(f"\nScenario {climate_scenario}: target years = {target_years}")

        # ── Per-year pass ─────────────────────────────────────────────────────
        # Process one year at a time to stay memory-safe.
        # Skip years whose per-year output file already exists.
        for year in target_years:
            per_year_path = wind_capacity_factor_dir / \
                CAPACITY_FACTOR_YEAR_FILE_NAME.format(rcp=climate_scenario, climate_year=year)

            if per_year_path.exists():
                print(f"  SKIP {climate_scenario} {year} — {per_year_path.name} already exists")
                continue

            in_path = wind_downscaled_dir / \
                DOWNSCALED_FILE_NAME.format(rcp=climate_scenario, climate_year=year)
            if not in_path.exists():
                print(f"  SKIP {climate_scenario} {year} — input not found: {in_path.name}")
                continue

            print(f"\n  Processing {climate_scenario} {year} …")
            ds_wind = xr.open_dataset(in_path).chunk(BC_SUBDAILY_CHUNKS)
            wind_var = list(ds_wind.data_vars.keys())[0]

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
                    power_curves_smoothed[turbine_type][var_name],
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

                da_power_full.to_dataset(name=var_name).to_netcdf(
                    per_year_path, encoding={var_name: get_nc_encoding(dict(da_power_full.sizes))})
            print(f"  Saved: {per_year_path}")
            ds_wind.close()

        # ── Merge pass ────────────────────────────────────────────────────────
        # Combine all per-year files into one file per RCP.
        # Rebuilds only when a per-year file is newer than the merged file
        # (i.e. a new year was just added).  Uses dask streaming so all years
        # are never loaded into RAM simultaneously.
        all_per_year = sorted(wind_capacity_factor_dir.glob(
            CAPACITY_FACTOR_YEAR_FILE_NAME.format(rcp=climate_scenario, climate_year="*")))
        if not all_per_year:
            print(f"  No per-year output files found for {climate_scenario} — nothing to merge.")
            continue

        merged_path  = wind_capacity_factor_dir / CAPACITY_FACTOR_FILE_NAME.format(rcp=climate_scenario)
        merged_mtime = merged_path.stat().st_mtime if merged_path.exists() else 0
        needs_merge  = any(p.stat().st_mtime > merged_mtime for p in all_per_year)

        if needs_merge:
            print(f"\n  Merging {len(all_per_year)} per-year file(s) → {merged_path.name} …")
            ds_merged = xr.open_mfdataset(
                all_per_year, combine="by_coords").chunk(BC_SUBDAILY_CHUNKS)
            with ProgressBar(dt=60):
                ds_merged.to_netcdf(merged_path, encoding={var_name: get_nc_encoding(dict(ds_merged[var_name].sizes))})
            ds_merged.close()
            print(f"  Saved merged: {merged_path}")
        else:
            print(f"  Merged file up-to-date: {merged_path.name} — skipping merge")

    print(
        "Time to compute wind power for all turbines: ",
        (time.time() - time_start) / 60,
        " minutes.",
    )


if __name__ == "__main__":
    main()
