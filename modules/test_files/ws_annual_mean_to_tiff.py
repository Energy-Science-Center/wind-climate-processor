"""
Compute the annual-mean wind speed at 100 m from a single downscaled NC file,
resample to the WindTopo reference grid, apply its NaN mask, and write GeoTIFFs
+ a summary CSV + a distribution plot.

Input NC file:
    data/1_inputs/climate_wind/downscaled_data/
        wind_speed_100m_downscaled_rcp26_2030.nc
            variable : wind100m
            dims     : time=8760 (hourly), lat=852, lon=1319

Reference / mask raster (band 1):
    data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution_tif/
        CH_OREES_mask_2016_1h_quarterPx_2016010100_2016010105_vel_resX5_wt_100.tif

Outputs (in the same downscaled_data/ directory):
    wind_speed_100m_downscaled_rcp26_2030_annual_mean.tif          (original grid)
    wind_speed_100m_downscaled_rcp26_2030_annual_mean_resampled.tif (reference grid, masked)
    wind_speed_100m_downscaled_rcp26_2030_annual_mean_stats.csv
    wind_speed_100m_downscaled_rcp26_2030_annual_mean_distribution.png
"""

from __future__ import annotations

import logging
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rioxarray as rxr
import xarray as xr
from rasterio.enums import Resampling

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s — %(levelname)s — %(message)s",
)
log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO_ROOT   = Path(__file__).parent.parent.parent
DATA_DIR    = REPO_ROOT / "data/1_inputs/climate_wind/downscaled_data"
NC_FILE     = DATA_DIR / "wind_speed_100m_downscaled_rcp26_2030.nc"
REF_TIF     = (
    REPO_ROOT
    / "data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution_tif"
    / "CH_OREES_mask_2016_1h_quarterPx_2016010100_2016010105_vel_resX5_wt_100.tif"
)

STEM        = NC_FILE.stem                                      # without .nc
RAW_OUT     = DATA_DIR / f"{STEM}_annual_mean.tif"
RESAMP_OUT  = DATA_DIR / f"{STEM}_annual_mean_resampled.tif"
CSV_OUT     = DATA_DIR / f"{STEM}_annual_mean_stats.csv"
PLOT_OUT    = DATA_DIR / f"{STEM}_annual_mean_distribution.png"

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
VAR_NAME  = "wind100m"
CRS_EPSG  = "EPSG:4326"


# ---------------------------------------------------------------------------
# Reference raster helper
# ---------------------------------------------------------------------------

def load_reference(ref_path: Path):
    """
    Load band 1 of the WindTopo reference TIF.
    Returns (DataArray, uint8 valid-pixel mask).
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
# Distribution plot
# ---------------------------------------------------------------------------

def _plot_distribution(values: np.ndarray, mean_val: float) -> None:
    from scipy.stats import gaussian_kde

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.hist(values, bins=40, density=True, alpha=0.30, color="#2166ac")

    kde = gaussian_kde(values, bw_method="scott")
    x = np.linspace(values.min(), values.max(), 300)
    ax.plot(x, kde(x), color="#2166ac", linewidth=2.0,
            label=f"rcp26  2030  (mean={mean_val:.4f} m/s)")
    ax.axvline(mean_val, color="#2166ac", linewidth=1.4, linestyle="--", alpha=0.85)

    ax.set_xlabel("Wind speed at 100 m (m/s)")
    ax.set_ylabel("Density")
    ax.set_title("Annual-mean wind speed distribution  |  rcp26  2030  |  masked pixels only")
    ax.legend(fontsize=9)
    fig.tight_layout()

    fig.savefig(PLOT_OUT, dpi=150)
    log.info(f"Distribution plot saved → {PLOT_OUT.name}")
    plt.show()


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    # ---- load reference raster ----------------------------------------------
    ref_da, valid_mask = load_reference(REF_TIF)

    # ---- open NC file -------------------------------------------------------
    log.info(f"Opening {NC_FILE.name} …")
    ds = xr.open_dataset(NC_FILE)
    da: xr.DataArray = ds[VAR_NAME]
    log.info(f"Variable '{VAR_NAME}': {da.dims} → shape {da.shape}")

    # ---- annual mean --------------------------------------------------------
    log.info("Computing annual mean over time …")
    da_mean: xr.DataArray = da.mean(dim="time").compute()
    log.info(f"Annual mean shape: {da_mean.shape}")

    # ---- set spatial metadata -----------------------------------------------
    da_mean = da_mean.rio.set_spatial_dims(x_dim="lon", y_dim="lat")
    da_mean = da_mean.rio.write_crs(CRS_EPSG)

    # ---- write raw TIF (original grid) --------------------------------------
    log.info(f"Writing raw TIF → {RAW_OUT.name}")
    da_mean.rio.to_raster(RAW_OUT, dtype=np.float32, compress="deflate")

    # ---- resample to reference grid (nearest) --------------------------------
    log.info("Resampling to reference grid …")
    da_resampled = da_mean.rio.reproject_match(ref_da, resampling=Resampling.nearest)

    # ---- apply NaN mask (keep only valid reference pixels) ------------------
    da_masked = da_resampled.where(valid_mask == 1)

    # ---- write resampled + masked TIF ---------------------------------------
    log.info(f"Writing resampled TIF → {RESAMP_OUT.name}")
    da_masked.rio.to_raster(RESAMP_OUT, dtype=np.float32, compress="deflate")

    # ---- statistics over masked pixels --------------------------------------
    values = da_masked.values
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        log.warning("No finite values after masking — all statistics are NaN")
        stats = {k: float("nan") for k in ("mean", "min", "max", "p25", "p75", "p95")}
    else:
        p25, p75, p95 = np.percentile(finite, [25, 75, 95])
        stats = {
            "mean": float(finite.mean()),
            "min":  float(finite.min()),
            "max":  float(finite.max()),
            "p25":  float(p25),
            "p75":  float(p75),
            "p95":  float(p95),
        }
    log.info(
        f"Annual-mean wind speed over {finite.size:,} valid pixels: "
        f"mean={stats['mean']:.4f}  min={stats['min']:.4f}  max={stats['max']:.4f} m/s"
    )

    # ---- write CSV ----------------------------------------------------------
    df = pd.DataFrame([{"rcp": "rcp26", "year": 2030, **stats}],
                      columns=["rcp", "year", "mean", "min", "max", "p25", "p75", "p95"])
    df.to_csv(CSV_OUT, index=False)
    log.info(f"Statistics CSV written → {CSV_OUT.name}")
    print(df.to_string(index=False))

    # ---- distribution plot --------------------------------------------------
    if finite.size > 0:
        _plot_distribution(finite, stats["mean"])

    ds.close()


if __name__ == "__main__":
    main()
