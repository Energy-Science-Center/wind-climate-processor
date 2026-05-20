"""
validate_downscaling.py
Author: Jara Spaete

Standalone validation script for Stage 1 (wind bias correction) outputs.
Run after wind_bias_correction.py to inspect correction quality.

Outputs written to: data/2_intermediate_files/wind/downscaling_validation/

Diagnostics produced:
  wind_means_diagnostic_{rcp}_{year}.nc
      Temporal means of simp / bias-corrected / obs for each pixel.
      mean_simp == mean_corrected should hold for signal_preserving_qdm;
      divergence reveals reference-year sampling artefacts in other methods.

  wind_coarse_cell_means_{rcp}_{year}.tif  [coarse_cell_group_scaling only]
      Per-coarse-cell aggregate mean at 11 km resolution.  By construction
      equals mean(simp) for that cell — use to verify spatial alignment.

  wind_speed_100m_downscaled_{rcp}_{year}_annual_mean.tif
      Annual mean of the bias-corrected output at 265 m resolution.

  wind_speed_100m_downscaled_{rcp}_{year}_annual_mean_resampled.tif
      Annual mean resampled to the WindTopo reference grid.

  wind_speed_100m_downscaled_{rcp}_{year}_annual_mean_stats.csv
      Summary statistics (mean, std, min, max) over valid pixels.

  wind_speed_100m_downscaled_{rcp}_{year}_annual_mean_distribution.png
      Histogram of annual mean wind speed over valid pixels.

Usage:
    python validate_downscaling.py

Or toggle via run_pipeline.toml:
    [run]
    validate_downscaling = true
"""

import logging
import os
from pathlib import Path
from typing import Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rioxarray as rxr
import xarray as xr
from rasterio.enums import Resampling
from scipy.spatial import cKDTree

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s — %(levelname)s — %(message)s",
)
log = logging.getLogger(__name__)


def _deep_merge(base: dict, overrides: dict) -> dict:
    for k, v in overrides.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_merge(base[k], v)
        else:
            base[k] = v
    return base


def _load_config(config_path: Optional[str] = None) -> dict:
    if config_path is None:
        config_path = Path(__file__).parent / "modules_playlist" / "climate_wind_downscaling.toml"
    with open(config_path, "rb") as f:
        return tomllib.load(f)


# =============================================================================
# Diagnostic 1 — temporal means NC
# =============================================================================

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
    path = os.path.join(out_dir, f"wind_means_diagnostic_{rcp}_{year}.nc")
    ds.to_netcdf(path)
    log.info(f"Saved means diagnostic: {path}")


# =============================================================================
# Diagnostic 2 — coarse-cell means TIF (coarse_cell_group_scaling only)
# =============================================================================

def _save_coarse_cell_means(
    corrected_valid: xr.DataArray,
    nn_idx: np.ndarray,
    sim_lats_2d: np.ndarray,
    wind_ref: xr.Dataset,
    rcp: str,
    year: int,
    out_dir: str,
) -> None:
    import rioxarray  # noqa: F401
    sim_shape = sim_lats_2d.shape
    coarse_grid = np.full(sim_shape, np.nan, dtype=np.float32)
    for cell_idx in np.unique(nn_idx):
        group = np.where(nn_idx == cell_idx)[0]
        r, c = np.unravel_index(cell_idx, sim_shape)
        coarse_grid[r, c] = corrected_valid.values[:, group].mean()

    da = xr.DataArray(
        coarse_grid, dims=["y", "x"],
        coords={"y": wind_ref.lat.values, "x": wind_ref.lon.values},
        attrs={"description": f"Coarse-cell aggregate mean wind speed (100m), {rcp} {year}",
               "units": "m/s"},
    )
    da = da.rio.set_spatial_dims(x_dim="x", y_dim="y").rio.write_crs("EPSG:4326")
    path = os.path.join(out_dir, f"wind_coarse_cell_means_{rcp}_{year}.tif")
    da.rio.to_raster(path)
    log.info(f"Saved coarse-cell means GeoTIFF: {path}")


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
    log.info(f"[{rcp} {year}] Computing annual mean diagnostics...")
    ds = xr.open_dataset(downscaled_nc_path)
    da = ds[list(ds.data_vars)[0]]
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

def main(overrides: dict = None, config_path: Optional[str] = None) -> None:
    config = _load_config(config_path)
    if overrides:
        _deep_merge(config, overrides)

    proc = config.get("processing", {})
    paths = config.get("paths", {})

    scenarios = proc.get("scenarios") or [proc.get("rcp", "rcp85")]
    year_map = config.get("year_map", {})
    target_years_default = proc.get("target_years", [2030])
    downscaling_method = proc.get("downscaling_method", "delta_method")

    wind_downscaled_dir = paths.get("wind_downscaled_dir", "data/1_inputs/climate_wind/downscaled_data")
    wind_historical_nc_dir = paths.get("wind_historical_nc_dir", "data/1_inputs/climate_wind/historical_1h_265m")
    wind_historical_tif_dir = paths.get("wind_historical_tif_dir", "data/1_inputs/climate_wind/historical_1h_265m_tif")
    out_dir = paths.get("downscaling_validation_dir", "data/2_intermediate_files/wind/downscaling_validation")
    os.makedirs(out_dir, exist_ok=True)

    # One representative TIF from the historical TIF dir — used as reference grid for resampling
    tif_files = sorted(Path(wind_historical_tif_dir).glob("*.tif"))
    if not tif_files:
        raise FileNotFoundError(f"No TIF files found in {wind_historical_tif_dir}")
    ref_tif = str(tif_files[0])

    wind_historical_nc_path = os.path.join(wind_historical_nc_dir, "WindTopo_windspeed_100m_res5x.nc")

    for rcp in scenarios:
        target_years = sorted(set(year_map[rcp].values())) if rcp in year_map else target_years_default
        log.info(f"Validating {rcp}: years={target_years}")

        ref_path = os.path.join(wind_historical_nc_dir, f"wind_simh_1h_{rcp}.nc")

        # Load obs and build spatial index — needed for means diagnostic
        wind_obs = xr.open_dataset(wind_historical_nc_path, chunks={"time": 500})
        wind_obs_renamed = wind_obs.rename({"historical_wind_speed": "wind100m"})

        def _drop_feb29(da):
            mask = ~((da.time.dt.month == 2) & (da.time.dt.day == 29))
            return da.sel(time=mask)

        obs_da = _drop_feb29(wind_obs_renamed["wind100m"].load())
        valid_mask = obs_da.notnull().any(dim="time")
        n_lat, n_lon = len(obs_da.lat), len(obs_da.lon)
        valid_pixel_indices = np.where(valid_mask.values.ravel())[0]
        row_idx, col_idx = np.unravel_index(valid_pixel_indices, (n_lat, n_lon))

        wind_ref = xr.open_dataset(ref_path)
        sim_lats_2d, sim_lons_2d = np.meshgrid(wind_ref.lat.values, wind_ref.lon.values, indexing="ij")
        sim_coords = np.column_stack([sim_lats_2d.ravel(), sim_lons_2d.ravel()])
        tree = cKDTree(sim_coords)

        obs_lats_2d, obs_lons_2d = np.meshgrid(obs_da.lat.values, obs_da.lon.values, indexing="ij")
        obs_coords_valid = np.column_stack([
            obs_lats_2d.ravel()[valid_pixel_indices],
            obs_lons_2d.ravel()[valid_pixel_indices],
        ])
        _, nn_idx = tree.query(obs_coords_valid, workers=-1)

        obs_valid = (obs_da.stack(pixel=("lat", "lon"))
                     .isel(pixel=valid_pixel_indices)
                     .reset_index("pixel"))

        for year in target_years:
            log.info(f"  Year {year}...")
            downscaled_nc = os.path.join(wind_downscaled_dir, f"wind_speed_100m_downscaled_{rcp}_{year}.nc")
            if not os.path.exists(downscaled_nc):
                log.warning(f"  Downscaled NC not found, skipping: {downscaled_nc}")
                continue

            # Load corrected and simp for this year
            ds_corrected = xr.open_dataset(downscaled_nc)
            corrected_da = ds_corrected["wind100m"]
            corrected_valid = (corrected_da.stack(pixel=("lat", "lon"))
                               .isel(pixel=valid_pixel_indices)
                               .reset_index("pixel"))

            wind_targets = xr.open_dataset(
                os.path.join(wind_historical_nc_dir, f"wind_simp_1h_{rcp}.nc")
            )
            simp_raw = wind_targets.sel(time=wind_targets.time.dt.year == year)
            nn_row, nn_col = np.unravel_index(nn_idx, sim_lats_2d.shape)

            def _remap_to_valid(climate_da):
                raw = climate_da.values[:, nn_row, nn_col]
                time_coord = climate_da.time.values
                da = xr.DataArray(raw, coords={"time": time_coord, "pixel": np.arange(len(valid_pixel_indices))},
                                  dims=["time", "pixel"])
                return _drop_feb29(da)

            simp_valid = _remap_to_valid(simp_raw["wind100m"])

            _save_means_diagnostic(
                obs_valid, simp_valid, corrected_valid,
                obs_da, row_idx, col_idx, rcp, year, out_dir,
            )

            if downscaling_method == "coarse_cell_group_scaling":
                _save_coarse_cell_means(
                    corrected_valid, nn_idx, sim_lats_2d, wind_ref, rcp, year, out_dir,
                )

            _save_annual_mean_diagnostics(downscaled_nc, ref_tif, rcp, year, out_dir)

            ds_corrected.close()
            wind_targets.close()

        wind_obs.close()
        wind_ref.close()

    log.info(f"Validation complete. Outputs in: {out_dir}")


if __name__ == "__main__":
    main()
