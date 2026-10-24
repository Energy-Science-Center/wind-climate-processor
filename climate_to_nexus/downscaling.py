"""
Stage 1: bias correction of the climate model wind speeds with pooled percentile QDM.

Author: Jasmine Garland (integrated and changed by Jara Spaete)

Terms (cmethods convention): obs = WindTopo observations, simh = model reference period
(the years reference_years of the same RCP, pooled), simp = model target year. The 3-hourly
model data are interpolated to hourly, corrected per pixel against the observations and written
as one NetCDF per RCP and climate year (wind_speed_100m, m/s). The other methods compared before
are in experiments/downscaling_methods.py.
"""

import numpy as np
import xarray as xr
from scipy.spatial import cKDTree
import pandas as pd
import os
from dataclasses import dataclass
from pathlib import Path
import logging
from scipy import interpolate

from climate_to_nexus.config import PipelineConfig
from climate_to_nexus.constants import (
    CLIMATE_WIND_VARIABLE,
    WIND_SPEED_VARIABLE,
    CLIMATE_3H_FILE_NAME,
    DOWNSCALED_FILE_NAME,
    MODEL_TARGET_HOURLY_FILE_NAME,
    WINDTOPO_NC_FILE_NAME,
)



def drop_feb29(da: xr.DataArray) -> xr.DataArray:
    """Remove Feb 29 from a DataArray so all years are 365-day (8760-hour)."""
    mask = ~((da.time.dt.month == 2) & (da.time.dt.day == 29))
    return da.sel(time=mask)


@dataclass(frozen=True)
class PixelCellMapping:
    """Valid WindTopo pixels and the nearest coarse climate model cell of each of them."""

    valid_pixel_indices: np.ndarray   # flat index (lat, lon) of each pixel with at least one observation
    row_idx: np.ndarray               # its latitude index on the WindTopo grid
    col_idx: np.ndarray               # its longitude index on the WindTopo grid
    cell_idx: np.ndarray              # flat index (lat, lon) of its nearest model cell
    cell_row: np.ndarray              # latitude index of that model cell
    cell_col: np.ndarray              # longitude index of that model cell

    @property
    def n_valid(self) -> int:
        return len(self.valid_pixel_indices)


def get_pixel_cell_mapping(obs: xr.DataArray, model_lat: np.ndarray, model_lon: np.ndarray) -> PixelCellMapping:
    """Return the valid pixels of obs (time, lat, lon) and their nearest model cell (KDTree on lat/lon)."""
    valid_mask = obs.notnull().any(dim="time")
    n_lat, n_lon = len(obs.lat), len(obs.lon)
    valid_pixel_indices = np.where(valid_mask.values.ravel())[0]
    row_idx, col_idx = np.unravel_index(valid_pixel_indices, (n_lat, n_lon))

    model_lats_2d, model_lons_2d = np.meshgrid(model_lat, model_lon, indexing="ij")
    tree = cKDTree(np.column_stack([model_lats_2d.ravel(), model_lons_2d.ravel()]))
    obs_lats_2d, obs_lons_2d = np.meshgrid(obs.lat.values, obs.lon.values, indexing="ij")
    valid_coords = np.column_stack([obs_lats_2d.ravel()[valid_pixel_indices], obs_lons_2d.ravel()[valid_pixel_indices]])
    _, cell_idx = tree.query(valid_coords, workers=-1)
    cell_row, cell_col = np.unravel_index(cell_idx, model_lats_2d.shape)
    return PixelCellMapping(valid_pixel_indices, row_idx, col_idx, cell_idx, cell_row, cell_col)


def get_valid_pixels(da: xr.DataArray, mapping: PixelCellMapping) -> xr.DataArray:
    """Return da (time, lat, lon) on the WindTopo grid as (time, pixel) for the valid pixels."""
    return da.stack(pixel=("lat", "lon")).isel(pixel=mapping.valid_pixel_indices).reset_index("pixel")


def get_model_at_pixels(model: xr.DataArray, mapping: PixelCellMapping) -> xr.DataArray:
    """Return model data (time, lat, lon) of the coarse grid at the valid pixels (time, pixel), 29 February removed."""
    values = model.values[:, mapping.cell_row, mapping.cell_col]
    da = xr.DataArray(values, coords={"time": model.time.values, "pixel": np.arange(mapping.n_valid)},
                      dims=["time", "pixel"])
    return drop_feb29(da)


def get_simulated_wind_data(rcp: str, climate_years: list[int], climate_3h_11km_dir: Path) -> xr.DataArray:
    """Return the 3-hourly wind100m of the climate model for the given years of one RCP, concatenated."""
    # Load datasets
    file_100 = os.path.join(climate_3h_11km_dir, CLIMATE_3H_FILE_NAME.format(rcp=rcp))

    ds_100 = xr.open_dataset(file_100)
    years_in_file = set(int(year) for year in ds_100.time.dt.year.values)
    missing_years = [year for year in climate_years if year not in years_in_file]
    if missing_years:
        raise ValueError(f"Climate years {missing_years} are not in {file_100}")

    wind100m_target_list = []
    for year in climate_years:
        wind100m_year = ds_100[CLIMATE_WIND_VARIABLE].sel(time=ds_100.time.dt.year == year, method="nearest")
        wind100m_target_list.append(wind100m_year)

    wind100m_target = xr.concat(wind100m_target_list, dim="time")
    return wind100m_target


def interpolate_to_hourly(data_3h: xr.DataArray, year: int) -> xr.DataArray:
    """
    Interpolate 3-hourly wind speeds (time, lat, lon) to hourly with a cubic spline; negative results are set to 0.
    """
    target_time = pd.date_range(f"{year}-01-01", f"{year}-12-31T23:00", freq="h")

    def to_doy_hour(time_vals: np.ndarray) -> pd.Index:
        """Return the time as hours counted from the start of the day of year (day of year x 24 + hour)."""
        times = pd.to_datetime(time_vals)
        return times.dayofyear * 24 + times.hour + times.minute / 60

    # Convert time to float coordinates
    source_coords = to_doy_hour(data_3h.time.values)
    target_coords = to_doy_hour(target_time.values)

    # Reshape data to (time, -1) for interpolation
    orig_shape = data_3h.shape
    reshaped = data_3h.values.reshape(orig_shape[0], -1)  # (time, n_pixels)

    # Interpolate along time axis
    interpolator = interpolate.interp1d(
        source_coords,
        reshaped,
        kind="cubic",
        axis=0,
        bounds_error=False,
        fill_value="extrapolate"
    )
    # A cubic spline overshoots around calm hours; wind speeds cannot be negative.
    interpolated_flat = np.clip(interpolator(target_coords), 0.0, None)  # (new_time, n_pixels)

    # Reshape back to (new_time, lat, lon)
    new_shape = (len(target_time),) + orig_shape[1:]
    interpolated = interpolated_flat.reshape(new_shape)

    # Create new DataArray
    interpolated_da = xr.DataArray(
        interpolated,
        coords={'time': target_time, 'lat': data_3h.lat, 'lon': data_3h.lon},
        dims=['time', 'lat', 'lon'],
        name=data_3h.name
    )

    return interpolated_da


def build_pooled_simh(rcp: str, simh_years: list[int], climate_3h_11km_dir: Path) -> tuple[xr.DataArray, list[int]]:
    """
    Load all available years in [simh_years[0], simh_years[1]] from one RCP file,
    interpolate each year to hourly and concatenate them (Feb 29 removed).

    The pooled series replaces the single reference year as QDM baseline, so the
    correction no longer depends on one random model year. Years missing in the
    file (e.g. 2017) are skipped.

    Returns
    -------
    (xr.DataArray (time, lat, lon), list[int])  pooled hourly series and years used
    """
    file_100 = os.path.join(climate_3h_11km_dir, CLIMATE_3H_FILE_NAME.format(rcp=rcp))
    with xr.open_dataset(file_100) as ds:
        wind = ds[CLIMATE_WIND_VARIABLE]
        years_in_file = set(int(y) for y in np.unique(wind.time.dt.year.values))
        years = [y for y in range(simh_years[0], simh_years[1] + 1) if y in years_in_file]
        hourly = [
            interpolate_to_hourly(wind.sel(time=wind.time.dt.year == y).load(), y)
            for y in years
        ]
    return drop_feb29(xr.concat(hourly, dim="time")), years


def apply_pooled_percentile_qdm(obs_px: np.ndarray, simh_cells: np.ndarray, simp_cells: np.ndarray,
                                cell_of_pixel: np.ndarray, n_percentiles: int = 99,
                                max_scaling_factor: float = 10.0, block_size: int = 5000) -> np.ndarray:
    """
    Multiplicative quantile delta mapping on probability percentiles, with a
    multi-year model reference and constant correction beyond the outer percentiles.

    Equivalent form of multiplicative QDM (Cannon et al. 2015):
        out(t) = F_obs⁻¹(ε) · simp(t) / F_simh⁻¹(ε)  =  simp(t) · R(ε)
        ε(t)   = F_simp(simp(t))            rank within the target year itself
        R(τ)   = Q_obs(τ) / Q_simh(τ)        per-pixel correction function

    - Q are percentiles 1..99 % (n_percentiles levels), not value bins as in cmethods.
    - ε is clipped to the outer levels, so R is held constant in the tails (CH2018 setup).
    - simh and simp are identical for all pixels of one coarse cell, so ε and Q_simh
      are computed per cell; only Q_obs is computed per pixel.
    - The output keeps the hourly sequence of the target year (time axis of simp).

    Parameters
    ----------
    obs_px        : np.ndarray (time_obs, n_pixel)   observed reference (may contain NaN)
    simh_cells    : np.ndarray (time_simh, n_cell)   pooled model reference years
    simp_cells    : np.ndarray (time_simp, n_cell)   model target year
    cell_of_pixel : np.ndarray (n_pixel,)            column index into the *_cells arrays
    n_percentiles : int      number of percentile levels between 1 % and 99 %
    max_scaling_factor : float  upper bound for R, guards against near-zero Q_simh
    block_size    : int      pixels processed per block (limits RAM)

    Returns
    -------
    np.ndarray (time_simp, n_pixel) float32
    """
    levels = np.linspace(0.01, 0.99, n_percentiles)
    q_simh = np.quantile(simh_cells, levels, axis=0)  # (L, n_cell)
    q_simp = np.quantile(simp_cells, levels, axis=0)  # (L, n_cell)

    # Rank of each target-year hour within its own year; np.interp clips to the outer levels.
    n_time, n_cell = simp_cells.shape
    eps = np.empty((n_time, n_cell), dtype=np.float64)
    for c in range(n_cell):
        eps[:, c] = np.interp(simp_cells[:, c], q_simp[:, c], levels)

    # Fractional position on the percentile axis → lower index + interpolation weight
    pos = (eps - levels[0]) / (levels[-1] - levels[0]) * (n_percentiles - 1)
    i_lo = np.clip(np.floor(pos).astype(np.int32), 0, n_percentiles - 2)
    w_hi = (pos - i_lo).astype(np.float32)

    n_pixel = obs_px.shape[1]
    out = np.empty((n_time, n_pixel), dtype=np.float32)
    for start in range(0, n_pixel, block_size):
        blk = slice(start, min(start + block_size, n_pixel))
        cells = cell_of_pixel[blk]
        q_obs = np.nanquantile(obs_px[:, blk].astype(np.float64), levels, axis=0)  # (L, nb)
        q_ref = q_simh[:, cells]
        ratio = np.divide(q_obs, q_ref, out=np.ones_like(q_obs), where=q_ref > 0)
        ratio = np.clip(ratio, 0.0, max_scaling_factor).astype(np.float32)

        lo = i_lo[:, cells]
        w = w_hi[:, cells]
        r_t = (np.take_along_axis(ratio, lo, axis=0) * (1 - w)
               + np.take_along_axis(ratio, lo + 1, axis=0) * w)
        out[:, blk] = simp_cells[:, cells] * r_t
    return out


def main(config: PipelineConfig) -> None:
    """
    Bias-correct climate wind speeds against historical observations with pooled_percentile_qdm
    (QDM on percentiles, simh pooled over the reference years of the same RCP) and write one NetCDF
    per climate year. The other methods are in experiments/downscaling_methods.py.
    """
    climate_3h_11km_dir = config.paths.climate_3h_11km_dir
    wind_historical_nc_dir = config.paths.wind_historical_nc_dir
    wind_historical_nc_path = os.path.join(wind_historical_nc_dir, WINDTOPO_NC_FILE_NAME)
    wind_downscaled_dir = config.paths.wind_downscaled_dir

    os.makedirs(wind_historical_nc_dir, exist_ok=True)
    os.makedirs(wind_downscaled_dir, exist_ok=True)

    for rcp in config.processing.rcps:
        climate_years = config.get_climate_years(rcp)
        logging.info(f"Downscaling: rcp={rcp}, climate years={climate_years} (from year_map)")

        nc_enc = {"zlib": True, "complevel": 5, "dtype": "float32", "_FillValue": -9999.0}

        # Step A+B: build wind_simp (simulated projection, hourly) if not present
        targets_path = os.path.join(wind_historical_nc_dir, MODEL_TARGET_HOURLY_FILE_NAME.format(rcp=rcp))

        # Also regenerate if the existing targets file is missing any of the requested years
        # (e.g. a previous run used a different year_map)
        targets_missing_years = False
        if os.path.exists(targets_path):
            with xr.open_dataset(targets_path) as _ds:
                years_in_file = set(_ds.time.dt.year.values)
            missing = [y for y in climate_years if y not in years_in_file]
            if missing:
                logging.warning(
                    f"{targets_path} exists but is missing years {missing} - will regenerate."
                )
                targets_missing_years = True

        if not os.path.exists(targets_path) or targets_missing_years:
            logging.info(f"Intermediate files not found - running Steps A+B for {rcp}...")
            wind_targets_raw = get_simulated_wind_data(rcp, climate_years, climate_3h_11km_dir)

            logging.info(f"Interpolating target years {climate_years} to hourly...")
            wind_targets_hourly_list = []
            for climate_year in climate_years:
                logging.info(f"  Interpolating year {climate_year}...")
                wind_target = wind_targets_raw.sel(time=wind_targets_raw.time.dt.year == climate_year)
                wind_targets_hourly_list.append(interpolate_to_hourly(wind_target, climate_year))
            wind_targets_hourly = xr.concat(wind_targets_hourly_list, dim="time")
            wind_targets_hourly.rename(WIND_SPEED_VARIABLE).to_netcdf(
                targets_path, encoding={WIND_SPEED_VARIABLE: nc_enc})
            logging.info(f"Saved: {targets_path}")

        if not os.path.exists(wind_historical_nc_path):
            raise FileNotFoundError(
                f"WindTopo NetCDF not found: {wind_historical_nc_path}. Run Stage 0 (windtopo_nc) first."
            )

        logging.info("Loading datasets...")
        try:
            # chunks on the large obs file keeps it out of RAM until needed
            wind_obs = xr.open_dataset(wind_historical_nc_path, chunks={"time": 500})
            wind_targets = xr.open_dataset(targets_path)
            logging.info("All datasets loaded successfully")
        except Exception as e:
            raise RuntimeError(f"Failed to load datasets for {rcp}: {e}") from e

        obs_lat_min, obs_lat_max = float(wind_obs.lat.min()), float(wind_obs.lat.max())
        obs_lon_min, obs_lon_max = float(wind_obs.lon.min()), float(wind_obs.lon.max())
        ref_lat_min, ref_lat_max = float(wind_targets.lat.min()), float(wind_targets.lat.max())
        ref_lon_min, ref_lon_max = float(wind_targets.lon.min()), float(wind_targets.lon.max())

        logging.info(
            f"Obs grid : lat [{obs_lat_min:.3f}, {obs_lat_max:.3f}]  "
            f"lon [{obs_lon_min:.3f}, {obs_lon_max:.3f}]  "
            f"({len(wind_obs.lat)}x{len(wind_obs.lon)} pts)"
        )
        logging.info(
            f"Model grid : lat [{ref_lat_min:.3f}, {ref_lat_max:.3f}]  "
            f"lon [{ref_lon_min:.3f}, {ref_lon_max:.3f}]  "
            f"({len(wind_targets.lat)}x{len(wind_targets.lon)} pts)"
        )
        logging.info("Grids differ in resolution - nearest-neighbour remapping climate model onto obs grid.")

        # Warn if obs extends significantly outside the climate model domain
        margin = 0.5  # degrees
        if (obs_lat_min < ref_lat_min - margin or obs_lat_max > ref_lat_max + margin or
                obs_lon_min < ref_lon_min - margin or obs_lon_max > ref_lon_max + margin):
            logging.warning(
                "Obs domain extends beyond climate model domain by more than 0.5 deg. "
                "Edge points will be extrapolated to nearest climate model cell."
            )

        # Step 1: load obs and compute valid mask first — before touching climate data
        obs_da = drop_feb29(wind_obs[WIND_SPEED_VARIABLE].load())  # load once, reused every year

        # The pixel-to-cell mapping does not change with time: computed once per RCP.
        logging.info("Building KDTree spatial remap (valid pixels only)...")
        mapping = get_pixel_cell_mapping(obs_da, wind_targets.lat.values, wind_targets.lon.values)
        n_lat, n_lon = len(obs_da.lat), len(obs_da.lon)
        logging.info(f"Valid obs grid points: {mapping.n_valid}/{n_lat * n_lon} "
                     f"({mapping.n_valid / (n_lat * n_lon) * 100:.1f}%)")
        obs_valid = get_valid_pixels(obs_da, mapping)

        # pooled_percentile_qdm works per coarse cell: keep only the cells that own valid pixels.
        used_cells, cell_of_pixel = np.unique(mapping.cell_idx, return_inverse=True)
        simh_pooled, simh_years_used = build_pooled_simh(rcp, config.processing.reference_years, climate_3h_11km_dir)
        simh_cells = simh_pooled.values.reshape(len(simh_pooled.time), -1)[:, used_cells]
        logging.info(f"Pooled simh for {rcp}: years {simh_years_used} "
                     f"({len(simh_pooled.time)} h, {len(used_cells)} coarse cells)")
        del simh_pooled

        # Step 3: process each year and write to its own file immediately.
        # Each full spatial grid is ~37 GB; never hold more than one year in RAM.
        nc_enc_out = {WIND_SPEED_VARIABLE: {"zlib": True, "complevel": 5, "dtype": "float32", "_FillValue": -9999.0}}
        years_written = []

        for climate_year in climate_years:
            logging.info(f"Processing year {climate_year}...")
            simp_raw = wind_targets.sel(time=wind_targets.time.dt.year == climate_year)
            simp_valid = get_model_at_pixels(simp_raw[WIND_SPEED_VARIABLE], mapping)

            logging.info("Applying pooled_percentile_qdm...")
            simp_da = drop_feb29(simp_raw[WIND_SPEED_VARIABLE])
            simp_cells = simp_da.values.reshape(len(simp_da.time), -1)[:, used_cells]
            corrected = apply_pooled_percentile_qdm(
                obs_px=obs_valid.values, simh_cells=simh_cells, simp_cells=simp_cells,
                cell_of_pixel=cell_of_pixel, n_percentiles=config.processing.n_percentiles,
            )
            wind_corrected_valid = xr.DataArray(corrected, dims=["time", "pixel"])

            n_time = len(simp_valid.time)
            full_vals = np.full((n_time, n_lat, n_lon), np.nan, dtype=np.float32)
            full_vals[:, mapping.row_idx, mapping.col_idx] = wind_corrected_valid.values

            wind_corrected = xr.DataArray(
                full_vals,
                coords={"time": simp_valid.time, "lat": obs_da.lat, "lon": obs_da.lon},
                dims=["time", "lat", "lon"],
                name=WIND_SPEED_VARIABLE
            )

            valid_vals = full_vals[:, mapping.row_idx, mapping.col_idx]
            logging.info(f"Bias correction successful! shape={wind_corrected.shape}, "
                  f"range={np.nanmin(valid_vals):.2f}-{np.nanmax(valid_vals):.2f}")

            out_path = os.path.join(wind_downscaled_dir, DOWNSCALED_FILE_NAME.format(rcp=rcp, climate_year=climate_year))
            wind_corrected.to_dataset(name=WIND_SPEED_VARIABLE).to_netcdf(out_path, encoding=nc_enc_out)
            years_written.append(climate_year)
            logging.info(f"Saved: {out_path}")

            del full_vals, wind_corrected  # free ~37 GB before next year

        logging.info(f"Saved {len(years_written)} year(s) for {rcp}: {years_written}")
