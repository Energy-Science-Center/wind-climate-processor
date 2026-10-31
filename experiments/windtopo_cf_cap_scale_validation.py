"""
windtopo_cf_cap_scale_validation.py

Validation of the Stage 2 capacity factors with density correction and cf_cap_scale (CF files of the run in the config).
"Before" is the CF of the same downscaled wind speeds with the uncorrected power curve; "after" is the Stage 2 file.
Per RCP and climate year it reports:
  1. maximum mean CF before and after, and the pixels above the cap;
  2. hourly Spearman rank correlation before vs after for a sample of pixels;
  3. mean CF over all valid pixels (equal weights) and full-load hours before vs after;
  4. mean CF per 11 km model cell (mean of the pixel means) vs the CF of the 3-hourly 11 km model speeds.
Mean CF = annual mean of the hourly CF of one pixel (-); full-load hours = mean CF x hours of the year (h).

Usage (from the repository root):
    python -m experiments.windtopo_cf_cap_scale_validation --config modules_playlist/run_pipeline_small.toml --out windtopo_correction/phase4/validation_small
"""

import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.stats import rankdata

from climate_to_nexus.config import PipelineConfig, read_config
from climate_to_nexus.constants import (CAPACITY_FACTOR_VARIABLE, CAPACITY_FACTOR_YEAR_FILE_NAME, CLIMATE_WIND_VARIABLE,
                                        DOWNSCALED_FILE_NAME, WIND_SPEED_VARIABLE)
from climate_to_nexus.downscaling import get_pixel_cell_mapping
from climate_to_nexus.power_curves import compute_smooth_power_curve, get_capacity_factor
from experiments.windtopo_ridge_hourly import md_table

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
log = logging.getLogger(__name__)

BLOCK_ROWS = 16        # latitude rows read at once
SAMPLE_PER_BLOCK = 10  # pixels per block for the rank correlation
STEP = 0.01            # wind speed step (m/s) of the power curve table
MIN_MEAN_CF = 0.02     # pixels below this mean CF are left out of the relative numbers and the rank correlation


def rank_correlation(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Spearman rank correlation along axis 0 of two (time, pixel) arrays; ties get average ranks."""
    ra, rb = rankdata(a, axis=0), rankdata(b, axis=0)
    ra, rb = ra - ra.mean(0), rb - rb.mean(0)
    return (ra * rb).sum(0) / np.sqrt((ra ** 2).sum(0) * (rb ** 2).sum(0))


def read_year(config: PipelineConfig, rcp: str, climate_year: int, curve: pd.Series, rng) -> dict:
    """Return per valid pixel: lat, lon, mean CF before and after, and the rank correlation of a sample."""
    wind_path = config.wind_downscaled_output_dir / DOWNSCALED_FILE_NAME.format(rcp=rcp, climate_year=climate_year)
    cf_path = config.capacity_factor_year_dir / CAPACITY_FACTOR_YEAR_FILE_NAME.format(rcp=rcp, climate_year=climate_year)
    lat, lon, before, after, correlation = [], [], [], [], []
    with xr.open_dataset(wind_path) as wind_ds, xr.open_dataset(cf_path) as cf_ds:
        wind, cf = wind_ds[WIND_SPEED_VARIABLE], cf_ds[CAPACITY_FACTOR_VARIABLE]
        for first in range(0, wind.sizes["lat"], BLOCK_ROWS):
            rows = slice(first, first + BLOCK_ROWS)
            speeds = wind.isel(lat=rows).values
            cf_block = cf.isel(lat=rows).values
            valid = np.isfinite(speeds[0]).ravel()
            if not valid.any():
                continue
            speeds = speeds.reshape(speeds.shape[0], -1)[:, valid]
            cf_block = cf_block.reshape(cf_block.shape[0], -1)[:, valid]
            cf_before = get_capacity_factor(speeds, curve, STEP)
            lat_grid, lon_grid = np.meshgrid(wind.lat.values[rows], wind.lon.values, indexing="ij")
            lat.append(lat_grid.ravel()[valid])
            lon.append(lon_grid.ravel()[valid])
            before.append(cf_before.mean(0))
            after.append(cf_block.mean(0))
            sample = rng.choice(speeds.shape[1], size=min(SAMPLE_PER_BLOCK, speeds.shape[1]), replace=False)
            correlation.append(np.column_stack([rank_correlation(cf_before[:, sample], cf_block[:, sample]),
                                                before[-1][sample]]))
    return {"lat": np.concatenate(lat), "lon": np.concatenate(lon), "before": np.concatenate(before),
            "after": np.concatenate(after), "correlation": np.concatenate(correlation)}


def get_model_cell_cf(config: PipelineConfig, rcp: str, climate_year: int, curve: pd.Series) -> xr.DataArray:
    """Mean CF (-) per 11 km cell of the 3-hourly model speeds of one climate year with the uncorrected power curve."""
    with xr.open_dataset(config.get_climate_file(rcp)) as ds:
        wind = ds[CLIMATE_WIND_VARIABLE]
        wind = wind.sel(time=wind.time.dt.year == climate_year).load()
    return xr.DataArray(get_capacity_factor(wind.values, curve, STEP).mean(0), coords={"lat": wind.lat, "lon": wind.lon},
                        dims=["lat", "lon"])


def get_cell_means(config: PipelineConfig, rcp: str, climate_year: int, curve: pd.Series, year_data: dict) -> pd.DataFrame:
    """Return per 11 km cell with valid pixels: mean of the pixel means before and after, and the model CF."""
    model_cf = get_model_cell_cf(config, rcp, climate_year, curve)
    pixels = pd.DataFrame({"lat": year_data["lat"], "lon": year_data["lon"]})
    grid_lat, grid_lon = np.unique(pixels.lat), np.unique(pixels.lon)
    mask = xr.DataArray(np.zeros((1, grid_lat.size, grid_lon.size)), coords={"time": [0], "lat": grid_lat, "lon": grid_lon},
                        dims=["time", "lat", "lon"])
    mapping = get_pixel_cell_mapping(mask, model_cf.lat.values, model_cf.lon.values)   # every grid point counts as valid
    cell_row = np.searchsorted(grid_lat, pixels.lat)
    cell_col = np.searchsorted(grid_lon, pixels.lon)
    pixels["cell"] = mapping.cell_idx[cell_row * grid_lon.size + cell_col]
    pixels["before"], pixels["after"] = year_data["before"], year_data["after"]
    cells = pixels.groupby("cell").agg(n_pixels=("before", "size"), before=("before", "mean"), after=("after", "mean"))
    cells["model_11km"] = model_cf.values.ravel()[cells.index]
    return cells.reset_index()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    config = read_config(args.config)
    args.out.mkdir(parents=True, exist_ok=True)
    turbine = config.processing.turbine_type
    curve = compute_smooth_power_curve(turbine)[turbine.replace("/", "_")]
    cap = config.processing.cf_cap
    rng = np.random.default_rng(0)

    rows_year, rows_cell = [], []
    for rcp in config.processing.rcps:
        for climate_year in config.get_climate_years(rcp):
            log.info(f"{rcp} {climate_year}")
            data = read_year(config, rcp, climate_year, curve, rng)
            hours = len(pd.date_range(f"{climate_year}-01-01", f"{climate_year}-12-31 23:00", freq="h"))
            usable = data["before"] > MIN_MEAN_CF
            corr = data["correlation"][data["correlation"][:, 1] > MIN_MEAN_CF, 0]
            rows_year.append({
                "rcp": rcp, "year": climate_year, "pixels": len(data["before"]),
                "max mean CF before (-)": data["before"].max(), "max mean CF after (-)": data["after"].max(),
                f"pixels above {cap}": int((data["after"] > cap).sum()),
                "mean CF before (-)": data["before"].mean(), "mean CF after (-)": data["after"].mean(),
                "full-load h before": data["before"].mean() * hours, "full-load h after": data["after"].mean() * hours,
                "change of mean CF (%)": (data["after"].mean() / data["before"].mean() - 1) * 100,
                "median pixel change (%)": float(np.median((data["after"][usable] / data["before"][usable] - 1) * 100)),
                "rank corr. median": float(np.median(corr)), "rank corr. min": float(corr.min()), "rank corr. n": len(corr)})
            cells = get_cell_means(config, rcp, climate_year, curve, data)
            cells.insert(0, "year", climate_year)
            cells.insert(0, "rcp", rcp)
            rows_cell.append(cells)

    years = pd.DataFrame(rows_year)
    cells = pd.concat(rows_cell, ignore_index=True)
    years.to_csv(args.out / "per_year.csv", index=False)
    cells.to_csv(args.out / "per_cell.csv", index=False)
    cells["after / model"] = cells.after / cells.model_11km
    cells["before / model"] = cells.before / cells.model_11km
    cell_summary = cells[cells.model_11km > MIN_MEAN_CF].groupby(["rcp", "year"]).agg(
        cells=("cell", "size"), before_over_model=("before / model", "median"), after_over_model=("after / model", "median"),
        corr_before=("before", lambda s: s.corr(cells.loc[s.index, "model_11km"])),
        corr_after=("after", lambda s: s.corr(cells.loc[s.index, "model_11km"]))).reset_index()

    md = [
        f"# Validation of the capacity factors with density correction and cf_cap_scale: {config.processing.climate_model}",
        "",
        f"Run: {config.capacity_factor_year_dir}. Turbine {turbine}, cap {cap}. Before = uncorrected power curve on the same downscaled "
        "speeds; after = Stage 2 files. Mean CF (-) = annual mean of the hourly CF of one pixel. Means over pixels use equal weights over the "
        "valid WindTopo pixels of the grid. Full-load hours (h) = mean CF x hours of the year. Percentages refer to the value before. "
        f"Rank correlation: Spearman over the hours of a sample of {SAMPLE_PER_BLOCK} pixels per block of {BLOCK_ROWS} rows (pixels with "
        f"mean CF above {MIN_MEAN_CF} before).",
        "",
        "## Per RCP and climate year",
        "",
        md_table(years.round(4)),
        "",
        "## Mean CF per 11 km cell against the CF of the 3-hourly 11 km model speeds",
        "",
        f"Cells with model CF above {MIN_MEAN_CF}. Cell value = mean of the pixel means inside the cell; ratios are medians over cells; "
        "corr. = Pearson correlation over cells. The 11 km model has no ridges and no density at pixel altitude, so it checks the "
        "climate signal only.",
        "",
        md_table(cell_summary.round(3)),
    ]
    (args.out / "summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
