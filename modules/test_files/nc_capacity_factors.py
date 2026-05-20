"""
Compute 3-hourly capacity factors for turbine E-92/2350 directly from the
3-hourly 11 km raw NC files for selected years.

Note: the source files are 3-hourly (not 1-hourly). The output therefore
contains 3-hourly capacity factors. Interpolation to 1 h would require the
full bias-correction pipeline (wind_bias_correction.interpolate_to_hourly).

Input NC files:
    data/1_inputs/climate_wind/wind_speed_3h_11km/
        wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_rcp26.nc
        wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_rcp85.nc

Years of interest:
    rcp26: 2030, 2039, 2050
    rcp85: 2030, 2042, 2048

Output NC files (one per scenario, containing only the selected years):
    data/1_inputs/climate_wind/wind_speed_3h_11km/capacity_factors/
        cf_E-92_2350_rcp26.nc
        cf_E-92_2350_rcp85.nc

Performance settings from run_pipeline.toml [performance]:
    dask_num_workers        = 4
    dask_threads_per_worker = 9
"""

import os
import sys
import time
from pathlib import Path

# Make repo-root modules (wind_turbine_utils, etc.) importable when the
# script is run from any working directory.
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

import dask
import numpy as np
import xarray as xr
from dask.diagnostics import ProgressBar
from dask.distributed import Client, LocalCluster

from wind_turbine_utils import compute_smooth_power_curve, compute_wind_power

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO_ROOT   = Path(__file__).parent.parent.parent
INPUT_DIR   = REPO_ROOT / "data/1_inputs/climate_wind/wind_speed_3h_11km"
OUTPUT_DIR  = INPUT_DIR / "capacity_factors"

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
TURBINE_TYPE = "E-92/2350"
VAR_NAME     = TURBINE_TYPE.replace("/", "_")   # "E-92_2350"

SCENARIOS: dict[str, list[int]] = {
    "rcp26": [2030, 2039, 2050],
    "rcp85": [2030, 2042, 2048],
}

# Performance (matches run_pipeline.toml [performance])
NUM_WORKERS        = 4
THREADS_PER_WORKER = 9
RAM_PER_WORKER_GB  = 400 // NUM_WORKERS   # = 100 GB

# Chunk along time: 2920 = ~1 year of 3-h steps.
# Grid is 21×46 → keep lat/lon in one chunk (tiny).
CHUNKS = {"time": 2920, "lat": -1, "lon": -1}
NC_ENCODING = {
    VAR_NAME: {
        "zlib": True,
        "complevel": 3,
        "chunksizes": (CHUNKS["time"], 21, 46),
        "dtype": "float32",
    }
}

# Silence MKL/OpenBLAS thread competition with Dask workers
for _env in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env, "1")


def nc_path(rcp: str) -> Path:
    return INPUT_DIR / f"wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_{rcp}.nc"


def process_scenario(
    rcp: str,
    years: list[int],
    power_curve,
    ds_full: xr.Dataset,
) -> None:
    out_path = OUTPUT_DIR / f"cf_{VAR_NAME}_{rcp}.nc"
    if out_path.exists():
        print(f"[{rcp}] Output already exists, skipping → {out_path.name}")
        return

    # ---- select requested years ---------------------------------------------
    da_wind: xr.DataArray = ds_full["wind100m"]
    mask_years = da_wind.time.dt.year.isin(years)
    da_sel = da_wind.sel(time=mask_years).chunk(CHUNKS)
    print(f"[{rcp}] Selected {da_sel.time.size} timesteps for years {years}")

    # ---- build valid-pixel mask from first timestep -------------------------
    valid_mask = da_sel.isel(time=0).notnull().compute()
    n_lat, n_lon = len(da_sel.lat), len(da_sel.lon)
    valid_idx = np.where(valid_mask.values.ravel())[0]
    row_idx, col_idx = np.unravel_index(valid_idx, (n_lat, n_lon))
    n_valid = len(valid_idx)
    print(
        f"[{rcp}] Valid pixels: {n_valid}/{n_lat * n_lon} "
        f"({n_valid / (n_lat * n_lon) * 100:.1f}%)"
    )

    # ---- stack to (time, pixel), keep only valid pixels --------------------
    da_valid = (
        da_sel
        .stack(pixel=("lat", "lon"))
        .isel(pixel=valid_idx)
        .reset_index("pixel")
        .assign_coords(
            lat=("pixel", da_sel.lat.values[row_idx]),
            lon=("pixel", da_sel.lon.values[col_idx]),
        )
        .chunk({"time": CHUNKS["time"], "pixel": -1})
    )

    # ---- compute capacity factors -------------------------------------------
    print(f"[{rcp}] Computing capacity factors …")
    with ProgressBar(dt=30):
        da_cf_valid = compute_wind_power(
            da_valid,
            power_curve[VAR_NAME],
            VAR_NAME,
            step=0.01,
            parallelized=True,
        )
        da_cf_valid.name = VAR_NAME

        # ---- reconstruct full (time, lat, lon) grid -------------------------
        da_cf_full = (
            da_cf_valid
            .set_index(pixel=["lat", "lon"])
            .unstack("pixel")
            .reindex(lat=da_sel.lat, lon=da_sel.lon)
            .transpose("time", "lat", "lon")
        )

        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        da_cf_full.to_dataset(name=VAR_NAME).to_netcdf(out_path, encoding=NC_ENCODING)
        print(f"[{rcp}] Saved → {out_path}")


def main() -> None:
    print(
        f"Starting Dask cluster: {NUM_WORKERS} workers × {THREADS_PER_WORKER} threads "
        f"= {NUM_WORKERS * THREADS_PER_WORKER} total  |  {RAM_PER_WORKER_GB} GB/worker"
    )
    cluster = LocalCluster(
        n_workers=NUM_WORKERS,
        threads_per_worker=THREADS_PER_WORKER,
        memory_limit=f"{RAM_PER_WORKER_GB}GB",
    )
    client = Client(cluster)
    print(f"Dask dashboard: {client.dashboard_link}")
    dask.config.set({"array.chunk-size": "400MiB"})

    try:
        print(f"Building smoothed power curve for {TURBINE_TYPE} …")
        power_curve = compute_smooth_power_curve(TURBINE_TYPE)

        t0 = time.time()
        for rcp, years in SCENARIOS.items():
            path = nc_path(rcp)
            if not path.exists():
                print(f"[{rcp}] NC file not found: {path}  — skipping")
                continue
            print(f"\n[{rcp}] Opening {path.name} …")
            ds = xr.open_dataset(path, chunks=CHUNKS)
            process_scenario(rcp, years, power_curve, ds)
            ds.close()

        elapsed = (time.time() - t0) / 60
        print(f"\nAll done in {elapsed:.1f} min.")
    finally:
        client.close()
        cluster.close()


if __name__ == "__main__":
    main()
