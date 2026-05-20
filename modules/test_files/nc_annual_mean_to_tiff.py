"""
Compute annual-mean wind speed (wind100m) for selected years from the
3-hourly 11 km NC files and write one GeoTIFF per year/scenario.

RCP26 years: 2030, 2039, 2050
RCP85 years: 2030, 2042, 2048

Output: data/1_inputs/climate_wind/wind_speed_3h_11km/annual_means/
        wind100m_<rcp>_<year>_annual_mean.tif
"""

from pathlib import Path
import logging

import dask
from dask.distributed import Client, LocalCluster
import numpy as np
import rioxarray  # noqa: F401 – registers .rio accessor
import xarray as xr

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s — %(levelname)s — %(message)s",
)
log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).parent.parent.parent
INPUT_DIR = REPO_ROOT / "data/1_inputs/climate_wind/wind_speed_3h_11km"
OUTPUT_DIR = INPUT_DIR / "annual_means"

# ---------------------------------------------------------------------------
# Performance settings (match run_pipeline.toml [performance] block)
# ---------------------------------------------------------------------------
NUM_WORKERS          = 4
THREADS_PER_WORKER   = 9
AVAILABLE_RAM_GB     = 400

# Chunk along time so each chunk fits comfortably in RAM across all workers.
# With 400 GB available we can be generous; 8 760 timesteps ≈ one year of
# 3-hourly data (2 920 steps) well within budget.
TIME_CHUNK = 2920  # ~1 year of 3-h steps

# ---------------------------------------------------------------------------
# Scenario → years mapping
# ---------------------------------------------------------------------------
SCENARIOS = {
    "rcp26": [2030, 2039, 2050],
    "rcp85": [2030, 2042, 2048],
}

VAR_NAME = "wind100m"
CRS_EPSG = "EPSG:4326"


def nc_path(rcp: str) -> Path:
    return INPUT_DIR / f"wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_{rcp}.nc"


def process_scenario(rcp: str, years: list[int], ds: xr.Dataset) -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    da: xr.DataArray = ds[VAR_NAME]

    for year in years:
        out_path = OUTPUT_DIR / f"wind100m_{rcp}_{year}_annual_mean.tif"
        if out_path.exists():
            log.info(f"[{rcp}] {year}: already exists, skipping → {out_path.name}")
            continue

        log.info(f"[{rcp}] {year}: selecting timesteps …")
        da_year = da.sel(time=da.time.dt.year == year)

        log.info(f"[{rcp}] {year}: {da_year.time.size} timesteps found — computing annual mean …")
        da_mean: xr.DataArray = da_year.mean(dim="time").compute()

        # Assign spatial metadata so rioxarray can write a valid GeoTIFF
        da_mean = da_mean.rio.set_spatial_dims(x_dim="lon", y_dim="lat")
        da_mean = da_mean.rio.write_crs(CRS_EPSG)

        log.info(f"[{rcp}] {year}: writing → {out_path}")
        da_mean.rio.to_raster(out_path, dtype=np.float32, compress="deflate")
        log.info(f"[{rcp}] {year}: done.")


def main() -> None:
    log.info(
        f"Starting Dask cluster: {NUM_WORKERS} workers × {THREADS_PER_WORKER} threads "
        f"({NUM_WORKERS * THREADS_PER_WORKER} total), RAM budget {AVAILABLE_RAM_GB} GB"
    )
    cluster = LocalCluster(
        n_workers=NUM_WORKERS,
        threads_per_worker=THREADS_PER_WORKER,
        memory_limit=f"{AVAILABLE_RAM_GB // NUM_WORKERS}GB",
    )
    client = Client(cluster)
    log.info(f"Dask dashboard: {client.dashboard_link}")

    try:
        for rcp, years in SCENARIOS.items():
            path = nc_path(rcp)
            log.info(f"Opening {path.name} …")
            ds = xr.open_dataset(
                path,
                chunks={"time": TIME_CHUNK, "lat": -1, "lon": -1},
            )
            process_scenario(rcp, years, ds)
            ds.close()
    finally:
        client.close()
        cluster.close()

    log.info("All done.")


if __name__ == "__main__":
    main()
