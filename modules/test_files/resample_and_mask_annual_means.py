"""
Resample annual-mean wind TIFs to the resolution of the WindTopo reference
raster, apply its NaN mask, save resampled TIFs, and write a summary CSV.

Input TIFs (from nc_annual_mean_to_tiff.py):
    data/1_inputs/climate_wind/wind_speed_3h_11km/annual_means/
        wind100m_<rcp>_<year>_annual_mean.tif

Reference / mask raster (band 1):
    data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution_tif/
        CH_OREES_mask_2016_1h_quarterPx_2016010100_2016010105_vel_resX5_wt_100.tif

Output TIFs:
    …/annual_means/wind100m_<rcp>_<year>_annual_mean_resampled.tif

Output CSV:
    …/annual_means/annual_mean_summary.csv   (columns: rcp, year, mean)
"""

from pathlib import Path
import logging

import numpy as np
import pandas as pd
import rioxarray as rxr
from rasterio.enums import Resampling

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s — %(levelname)s — %(message)s",
)
log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).parent.parent.parent
INPUT_DIR  = REPO_ROOT / "data/1_inputs/climate_wind/wind_speed_3h_11km/annual_means"
REF_TIF    = (
    REPO_ROOT
    / "data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution_tif"
    / "CH_OREES_mask_2016_1h_quarterPx_2016010100_2016010105_vel_resX5_wt_100.tif"
)
CSV_OUT    = INPUT_DIR / "annual_mean_summary.csv"

# ---------------------------------------------------------------------------
# Scenario → years (must match nc_annual_mean_to_tiff.py)
# ---------------------------------------------------------------------------
SCENARIOS = {
    "rcp26": [2030, 2039, 2050],
    "rcp85": [2030, 2042, 2048],
}


def load_reference(ref_path: Path):
    """
    Load band 1 of the reference TIF.
    Returns a DataArray and a boolean valid-pixel mask (True where NOT NaN).
    Mirrors the approach in wind_turbine_placement._load_windtopo_data_mask.
    """
    log.info(f"Loading reference raster: {ref_path.name}")
    da = rxr.open_rasterio(ref_path, masked=True).isel(band=0, drop=True)
    if da.rio.crs is None:
        da = da.rio.write_crs("EPSG:4326")
    # uint8 mask: 1 = valid data, 0 = was NaN → matches wind_turbine_placement logic
    valid_mask = (~np.isnan(da.values)).astype(np.uint8)
    log.info(
        f"Reference grid: {da.shape}  CRS: {da.rio.crs}  "
        f"valid pixels: {valid_mask.sum():,} / {valid_mask.size:,}"
    )
    return da, valid_mask


def process_one(rcp: str, year: int, ref_da, valid_mask) -> float | None:
    """
    Resample one annual-mean TIF to the reference grid, apply the NaN mask,
    write the resampled TIF, and return the mean over valid pixels.
    """
    src_path = INPUT_DIR / f"wind100m_{rcp}_{year}_annual_mean.tif"
    dst_path = INPUT_DIR / f"wind100m_{rcp}_{year}_annual_mean_resampled.tif"

    if not src_path.exists():
        log.warning(f"[{rcp}] {year}: source TIF not found — {src_path.name}")
        return None

    # ---- resample to reference grid ----------------------------------------
    log.info(f"[{rcp}] {year}: resampling to reference grid (nearest) …")
    da = rxr.open_rasterio(src_path, masked=True).isel(band=0, drop=True)
    if da.rio.crs is None:
        da = da.rio.write_crs("EPSG:4326")

    da_resampled = da.rio.reproject_match(ref_da, resampling=Resampling.nearest)

    # ---- apply NaN mask (keep only valid reference pixels) ------------------
    da_masked = da_resampled.where(valid_mask == 1)

    # ---- save resampled TIF -------------------------------------------------
    log.info(f"[{rcp}] {year}: writing → {dst_path.name}")
    da_masked.rio.to_raster(dst_path, dtype=np.float32, compress="deflate")

    # ---- compute mean over valid pixels -------------------------------------
    values = da_masked.values
    finite = values[np.isfinite(values)]
    mean_val = float(finite.mean()) if finite.size > 0 else float("nan")
    log.info(f"[{rcp}] {year}: mean over {finite.size:,} valid pixels = {mean_val:.4f} m/s")

    return mean_val


def main() -> None:
    INPUT_DIR.mkdir(parents=True, exist_ok=True)

    ref_da, valid_mask = load_reference(REF_TIF)

    rows = []
    for rcp, years in SCENARIOS.items():
        for year in years:
            mean_val = process_one(rcp, year, ref_da, valid_mask)
            rows.append({"rcp": rcp, "year": year, "mean": mean_val})

    df = pd.DataFrame(rows, columns=["rcp", "year", "mean"])
    df.to_csv(CSV_OUT, index=False)
    log.info(f"Summary CSV written → {CSV_OUT}")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
