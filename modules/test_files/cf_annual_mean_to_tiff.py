"""
Compute annual-mean capacity factors per selected year from the NC files
produced by nc_capacity_factors.py, resample to the WindTopo reference grid,
apply its NaN mask, and write GeoTIFFs + a summary CSV.

Input NC files (from nc_capacity_factors.py):
    data/1_inputs/climate_wind/wind_speed_3h_11km/capacity_factors/
        cf_E-92_2350_rcp26.nc
        cf_E-92_2350_rcp85.nc

Reference / mask raster (band 1):
    data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution_tif/
        CH_OREES_mask_2016_1h_quarterPx_2016010100_2016010105_vel_resX5_wt_100.tif

Output TIFs (in the capacity_factors/ sub-directory):
    cf_E-92_2350_rcp26_2030_annual_mean.tif          (original grid)
    cf_E-92_2350_rcp26_2030_annual_mean_resampled.tif (reference grid, masked)
    … (one pair per scenario/year)

Output CSV:
    data/1_inputs/climate_wind/wind_speed_3h_11km/capacity_factors/
        cf_annual_mean_summary.csv   (columns: rcp, year, mean, min, max, p25, p75, p95)

Performance settings from run_pipeline.toml [performance]:
    dask_num_workers        = 4
    dask_threads_per_worker = 9
    available_ram_gb        = 400
"""

from __future__ import annotations

import logging
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rioxarray as rxr
import xarray as xr
from dask.distributed import Client, LocalCluster
from rasterio.enums import Resampling

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s — %(levelname)s — %(message)s",
)
log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO_ROOT  = Path(__file__).parent.parent.parent
CF_DIR     = REPO_ROOT / "data/1_inputs/climate_wind/wind_speed_3h_11km/capacity_factors"
REF_TIF    = (
    REPO_ROOT
    / "data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution_tif"
    / "CH_OREES_mask_2016_1h_quarterPx_2016010100_2016010105_vel_resX5_wt_100.tif"
)
CSV_OUT    = CF_DIR / "cf_annual_mean_summary.csv"

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
TURBINE_TYPE = "E-92/2350"
VAR_NAME     = TURBINE_TYPE.replace("/", "_")   # "E-92_2350"
CRS_EPSG     = "EPSG:4326"

SCENARIOS: dict[str, list[int]] = {
    "rcp26": [2030, 2039, 2050],
    "rcp85": [2030, 2042, 2048],
}

# Performance
NUM_WORKERS        = 4
THREADS_PER_WORKER = 9
RAM_PER_WORKER_GB  = 400 // NUM_WORKERS   # 100 GB
TIME_CHUNK         = 2920                 # ~1 year of 3-h steps


# ---------------------------------------------------------------------------
# Reference raster helpers
# ---------------------------------------------------------------------------

def load_reference(ref_path: Path):
    """
    Load band 1 of the WindTopo reference TIF.
    Returns (DataArray, uint8 valid-pixel mask) — mirrors
    wind_turbine_placement._load_windtopo_data_mask.
    """
    log.info(f"Loading reference raster: {ref_path.name}")
    da = rxr.open_rasterio(ref_path, masked=True).isel(band=0, drop=True)
    if da.rio.crs is None:
        da = da.rio.write_crs(CRS_EPSG)
    valid_mask = (~np.isnan(da.values)).astype(np.uint8)
    log.info(
        f"Reference grid: {da.shape}  CRS: {da.rio.crs}  "
        f"valid pixels: {valid_mask.sum():,} / {valid_mask.size:,}"
    )
    return da, valid_mask


# ---------------------------------------------------------------------------
# Per-year processing
# ---------------------------------------------------------------------------

def compute_and_save_annual_mean(
    rcp: str,
    year: int,
    ds: xr.Dataset,
    ref_da,
    valid_mask,
) -> float | None:
    """
    1. Select timesteps for *year*.
    2. Compute annual mean CF.
    3. Write raw annual-mean TIF (original 11 km grid).
    4. Resample to reference grid (nearest), apply NaN mask.
    5. Write resampled TIF.
    6. Return mean over masked pixels.
    """
    stem       = f"cf_{VAR_NAME}_{rcp}_{year}_annual_mean"
    raw_path   = CF_DIR / f"{stem}.tif"
    resamp_path = CF_DIR / f"{stem}_resampled.tif"

    # ---- annual mean (Dask-backed) ------------------------------------------
    da: xr.DataArray = ds[VAR_NAME]
    da_year = da.sel(time=da.time.dt.year == year)
    n_steps = da_year.time.size
    if n_steps == 0:
        log.warning(f"[{rcp}] {year}: no timesteps found — skipping")
        return None

    log.info(f"[{rcp}] {year}: {n_steps} timesteps → computing annual mean …")
    da_mean: xr.DataArray = da_year.mean(dim="time").compute()

    # ---- write raw TIF -------------------------------------------------------
    da_mean = da_mean.rio.set_spatial_dims(x_dim="lon", y_dim="lat")
    da_mean = da_mean.rio.write_crs(CRS_EPSG)
    log.info(f"[{rcp}] {year}: writing raw TIF → {raw_path.name}")
    da_mean.rio.to_raster(raw_path, dtype=np.float32, compress="deflate")

    # ---- resample to reference grid (nearest) --------------------------------
    log.info(f"[{rcp}] {year}: resampling to reference grid …")
    da_resampled = da_mean.rio.reproject_match(ref_da, resampling=Resampling.nearest)

    # ---- apply NaN mask (keep only valid reference pixels) ------------------
    da_masked = da_resampled.where(valid_mask == 1)

    # ---- write resampled TIF ------------------------------------------------
    log.info(f"[{rcp}] {year}: writing resampled TIF → {resamp_path.name}")
    da_masked.rio.to_raster(resamp_path, dtype=np.float32, compress="deflate")

    # ---- statistics over masked pixels --------------------------------------
    values = da_masked.values
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        stats = {k: float("nan") for k in ("mean", "min", "max", "p25", "p75", "p95")}
        stats["_values"] = np.array([], dtype=np.float32)
    else:
        p25, p75, p95 = np.percentile(finite, [25, 75, 95])
        stats = {
            "mean": float(finite.mean()),
            "min":  float(finite.min()),
            "max":  float(finite.max()),
            "p25":  float(p25),
            "p75":  float(p75),
            "p95":  float(p95),
            "_values": finite.astype(np.float32),
        }
    log.info(
        f"[{rcp}] {year}: mean CF over {finite.size:,} valid pixels = {stats['mean']:.6f}"
    )
    return stats


# ---------------------------------------------------------------------------
# Distribution plot
# ---------------------------------------------------------------------------

def _plot_distributions(rows: list[dict]) -> None:
    """
    3 subplots — one per year-pair — with rcp26 and rcp85 overlapping in each.
    Each panel shows a semi-transparent histogram + a smooth KDE line per scenario,
    plus a vertical dashed line for the mean.

    Year pairing:
        top:    2030  (rcp26 vs rcp85)
        middle: 2039  (rcp26) vs 2042 (rcp85)
        bottom: 2050  (rcp26) vs 2048 (rcp85)
    """
    from scipy.stats import gaussian_kde

    year_pairs = [
        ("rcp26", 2030, "rcp85", 2030),
        ("rcp26", 2039, "rcp85", 2042),
        ("rcp26", 2050, "rcp85", 2048),
    ]
    row_by_key = {(r["rcp"], r["year"]): r for r in rows}

    COLOR_26 = "#2166ac"   # blue  for rcp26
    COLOR_85 = "#d6604d"   # red   for rcp85

    fig, axes = plt.subplots(3, 1, figsize=(8, 12), sharex=False)

    for ax, (rcp26, y26, rcp85, y85) in zip(axes, year_pairs):
        for rcp, year, color in [(rcp26, y26, COLOR_26), (rcp85, y85, COLOR_85)]:
            row = row_by_key.get((rcp, year))
            if row is None or row["_values"].size == 0:
                continue
            vals = row["_values"]
            label = f"{rcp}  {year}  (mean={row['mean']:.4f})"

            # histogram (density)
            ax.hist(vals, bins=40, density=True, alpha=0.30, color=color)

            # KDE line
            kde = gaussian_kde(vals, bw_method="scott")
            x = np.linspace(vals.min(), vals.max(), 300)
            ax.plot(x, kde(x), color=color, linewidth=2.0, label=label)

            # mean line
            ax.axvline(row["mean"], color=color, linewidth=1.4,
                       linestyle="--", alpha=0.85)

        ax.set_ylabel("Density")
        ax.set_xlabel("Capacity factor (–)")
        ax.legend(fontsize=8)

    fig.suptitle(
        f"Annual-mean CF distributions  |  {TURBINE_TYPE}  |  masked pixels only\n"
        "rcp26 (blue) vs rcp85 (red)",
        fontsize=11,
    )
    fig.tight_layout()

    plot_path = CF_DIR / "cf_annual_mean_distributions.png"
    fig.savefig(plot_path, dpi=150)
    log.info(f"Distribution plot saved → {plot_path}")
    plt.show()


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    CF_DIR.mkdir(parents=True, exist_ok=True)

    log.info(
        f"Starting Dask cluster: {NUM_WORKERS} workers × {THREADS_PER_WORKER} threads "
        f"= {NUM_WORKERS * THREADS_PER_WORKER} total  |  {RAM_PER_WORKER_GB} GB/worker"
    )
    cluster = LocalCluster(
        n_workers=NUM_WORKERS,
        threads_per_worker=THREADS_PER_WORKER,
        memory_limit=f"{RAM_PER_WORKER_GB}GB",
    )
    client = Client(cluster)
    log.info(f"Dask dashboard: {client.dashboard_link}")

    try:
        ref_da, valid_mask = load_reference(REF_TIF)

        rows: list[dict] = []
        for rcp, years in SCENARIOS.items():
            nc_path = CF_DIR / f"cf_{VAR_NAME}_{rcp}.nc"
            if not nc_path.exists():
                log.warning(f"[{rcp}] NC file not found: {nc_path.name} — run nc_capacity_factors.py first")
                for year in years:
                    rows.append({"rcp": rcp, "year": year,
                                 "mean": float("nan"), "min": float("nan"),
                                 "max": float("nan"), "p25": float("nan"),
                                 "p75": float("nan"), "p95": float("nan"),
                                 "_values": np.array([], dtype=np.float32)})
                continue

            log.info(f"[{rcp}] Opening {nc_path.name} …")
            ds = xr.open_dataset(nc_path, chunks={"time": TIME_CHUNK, "lat": -1, "lon": -1})

            for year in years:
                stats = compute_and_save_annual_mean(rcp, year, ds, ref_da, valid_mask)
                rows.append({"rcp": rcp, "year": year, **stats})

            ds.close()
    finally:
        client.close()
        cluster.close()

    csv_rows = [{k: v for k, v in r.items() if k != "_values"} for r in rows]
    df = pd.DataFrame(csv_rows, columns=["rcp", "year", "mean", "min", "max", "p25", "p75", "p95"])
    df.to_csv(CSV_OUT, index=False)
    log.info(f"Summary CSV written → {CSV_OUT}")
    print(df.to_string(index=False))

    _plot_distributions(rows)


if __name__ == "__main__":
    main()
