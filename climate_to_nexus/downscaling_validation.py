"""
Stage 1.1 (optional): diagnostics of the downscaled wind speeds.

Author: Jara Spaete

Per RCP and climate year, writes to downscaling_validation_dir:
  wind_means_diagnostic_{rcp}_{climate_year}.nc
      temporal means of simp, corrected and observed wind per pixel (m/s)
  wind_speed_100m_downscaled_{rcp}_{climate_year}_annual_mean.tif and ..._resampled.tif
      annual mean at ~265 m, and resampled to the WindTopo grid
  ..._annual_mean_stats.csv and ..._annual_mean_distribution.png
      mean, std, min, max over the valid pixels and their histogram

Switched on with downscaling_validation = true in [run].
"""

import logging
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rioxarray as rxr
import xarray as xr
from rasterio.enums import Resampling

from climate_to_nexus.config import PipelineConfig
from climate_to_nexus.downscaling import drop_feb29, get_model_at_pixels, get_pixel_cell_mapping, get_valid_pixels
from climate_to_nexus.constants import (
    WIND_SPEED_VARIABLE,
    DOWNSCALED_FILE_NAME,
    DOWNSCALING_DIAGNOSTIC_FILE_NAME,
    MODEL_TARGET_HOURLY_FILE_NAME,
    WINDTOPO_NC_FILE_NAME,
)

log = logging.getLogger(__name__)


def _save_means_diagnostic(
    obs_valid: xr.DataArray,
    simp_valid: xr.DataArray,
    corrected_valid: xr.DataArray,
    obs_da: xr.DataArray,
    row_idx: np.ndarray,
    col_idx: np.ndarray,
    rcp: str,
    year: int,
    out_dir: str,
) -> None:
    """Write the temporal means of simp, corrected and observed wind per pixel (m/s) as one NetCDF."""
    n_lat, n_lon = len(obs_da.lat), len(obs_da.lon)
    means_grid = np.full((3, n_lat, n_lon), np.nan, dtype=np.float32)
    means_grid[0, row_idx, col_idx] = simp_valid.mean(dim="time").values
    means_grid[1, row_idx, col_idx] = corrected_valid.mean(dim="time").values
    means_grid[2, row_idx, col_idx] = obs_valid.mean(dim="time").values

    spatial_coords = {"lat": obs_da.lat, "lon": obs_da.lon}
    spatial_dims = ["lat", "lon"]
    ds = xr.Dataset({
        "mean_simp": xr.DataArray(
            means_grid[0], coords=spatial_coords, dims=spatial_dims,
            attrs={"description": "temporal mean of climate model projection (simp)"}),
        "mean_corrected": xr.DataArray(
            means_grid[1], coords=spatial_coords, dims=spatial_dims,
            attrs={"description": "temporal mean of bias-corrected output"}),
        "mean_obs": xr.DataArray(
            means_grid[2], coords=spatial_coords, dims=spatial_dims,
            attrs={"description": "temporal mean of historical observations"}),
    })
    path = os.path.join(out_dir, DOWNSCALING_DIAGNOSTIC_FILE_NAME.format(rcp=rcp, climate_year=year))
    ds.to_netcdf(path)
    log.info(f"Saved means diagnostic: {path}")


# =============================================================================
# Diagnostic 3 — annual mean TIF + resampled + stats + histogram
# =============================================================================

def _save_annual_mean_diagnostics(
    downscaled_nc_path: str,
    ref_tif_path: str,
    rcp: str,
    year: int,
    out_dir: str,
) -> None:
    """Write the annual mean of a downscaled year as TIF (also on the WindTopo grid), its statistics and a histogram."""
    log.info(f"[{rcp} {year}] Computing annual mean diagnostics...")
    ds = xr.open_dataset(downscaled_nc_path)
    da = ds[WIND_SPEED_VARIABLE]
    da_mean = da.mean(dim="time").compute()
    da_mean = da_mean.rio.set_spatial_dims(x_dim="lon", y_dim="lat").rio.write_crs("EPSG:4326")

    mean_path = os.path.join(out_dir, f"wind_speed_100m_downscaled_{rcp}_{year}_annual_mean.tif")
    da_mean.rio.to_raster(mean_path, dtype=np.float32, compress="deflate")
    log.info(f"  Saved annual mean TIF: {mean_path}")

    ref = rxr.open_rasterio(ref_tif_path, masked=True).isel(band=0, drop=True)
    if ref.rio.crs is None:
        ref = ref.rio.write_crs("EPSG:4326")
    valid_mask = (~np.isnan(ref.values)).astype(np.uint8)

    da_resampled = da_mean.rio.reproject_match(ref, resampling=Resampling.nearest)
    da_masked = da_resampled.where(valid_mask == 1)

    resampled_path = os.path.join(out_dir, f"wind_speed_100m_downscaled_{rcp}_{year}_annual_mean_resampled.tif")
    da_masked.rio.to_raster(resampled_path, dtype=np.float32, compress="deflate")
    log.info(f"  Saved resampled TIF: {resampled_path}")

    values = da_masked.values
    finite = values[np.isfinite(values)]
    stats = {
        "rcp": rcp, "year": year,
        "mean": round(float(finite.mean()), 4) if finite.size else float("nan"),
        "std":  round(float(finite.std()),  4) if finite.size else float("nan"),
        "min":  round(float(finite.min()),  4) if finite.size else float("nan"),
        "max":  round(float(finite.max()),  4) if finite.size else float("nan"),
        "n_valid_pixels": int(finite.size),
    }
    stats_path = os.path.join(out_dir, f"wind_speed_100m_downscaled_{rcp}_{year}_annual_mean_stats.csv")
    pd.DataFrame([stats]).to_csv(stats_path, index=False)
    log.info(f"  Saved stats CSV: {stats_path}")

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist(finite, bins=60, color="steelblue", edgecolor="white", linewidth=0.3)
    ax.set_xlabel("Annual mean wind speed (m/s)")
    ax.set_ylabel("Pixel count")
    ax.set_title(f"Annual mean wind speed distribution — {rcp} {year}")
    ax.axvline(stats["mean"], color="red", linestyle="--", label=f"mean={stats['mean']:.2f} m/s")
    ax.legend()
    fig.tight_layout()
    dist_path = os.path.join(out_dir, f"wind_speed_100m_downscaled_{rcp}_{year}_annual_mean_distribution.png")
    fig.savefig(dist_path, dpi=150)
    plt.close(fig)
    log.info(f"  Saved distribution plot: {dist_path}")

    ds.close()


# =============================================================================
# Main
# =============================================================================

def main(config: PipelineConfig) -> None:
    """Write the downscaling diagnostics (means NetCDF, annual mean TIFs, stats CSV, histogram) per RCP and climate year."""
    wind_downscaled_dir = config.wind_downscaled_output_dir
    wind_historical_nc_dir = config.paths.wind_historical_nc_dir
    model_target_dir = config.model_target_dir
    wind_historical_tif_dir = config.paths.wind_historical_tif_dir
    out_dir = config.downscaling_validation_output_dir
    os.makedirs(out_dir, exist_ok=True)

    # One representative TIF from the historical TIF dir — used as reference grid for resampling
    tif_files = sorted(Path(wind_historical_tif_dir).glob("*.tif"))
    if not tif_files:
        raise FileNotFoundError(f"No TIF files found in {wind_historical_tif_dir}")
    ref_tif = str(tif_files[0])

    wind_historical_nc_path = os.path.join(wind_historical_nc_dir, WINDTOPO_NC_FILE_NAME)

    for rcp in config.processing.rcps:
        climate_years = config.get_climate_years(rcp)
        log.info(f"Validating {rcp}: climate years={climate_years}")

        model_target_path = os.path.join(model_target_dir, MODEL_TARGET_HOURLY_FILE_NAME.format(rcp=rcp))

        # Load obs and build spatial index — needed for means diagnostic
        wind_obs = xr.open_dataset(wind_historical_nc_path, chunks={"time": 500})

        obs_da = drop_feb29(wind_obs[WIND_SPEED_VARIABLE].load())
        model_grid = xr.open_dataset(model_target_path)
        mapping = get_pixel_cell_mapping(obs_da, model_grid.lat.values, model_grid.lon.values)
        obs_valid = get_valid_pixels(obs_da, mapping)

        for climate_year in climate_years:
            log.info(f"  Year {climate_year}...")
            downscaled_nc = os.path.join(wind_downscaled_dir, DOWNSCALED_FILE_NAME.format(rcp=rcp, climate_year=climate_year))
            if not os.path.exists(downscaled_nc):
                raise FileNotFoundError(f"Downscaled NC not found: {downscaled_nc}")

            # Load corrected and simp for this climate year
            ds_corrected = xr.open_dataset(downscaled_nc)
            corrected_da = ds_corrected[WIND_SPEED_VARIABLE]
            corrected_valid = get_valid_pixels(corrected_da, mapping)

            wind_targets = xr.open_dataset(
                os.path.join(model_target_dir, MODEL_TARGET_HOURLY_FILE_NAME.format(rcp=rcp))
            )
            simp_raw = wind_targets.sel(time=wind_targets.time.dt.year == climate_year)
            simp_valid = get_model_at_pixels(simp_raw[WIND_SPEED_VARIABLE], mapping)

            _save_means_diagnostic(
                obs_valid, simp_valid, corrected_valid,
                obs_da, mapping.row_idx, mapping.col_idx, rcp, climate_year, out_dir,
            )

            _save_annual_mean_diagnostics(downscaled_nc, ref_tif, rcp, climate_year, out_dir)

            ds_corrected.close()
            wind_targets.close()

        wind_obs.close()
        model_grid.close()

    log.info(f"Validation complete. Outputs in: {out_dir}")

