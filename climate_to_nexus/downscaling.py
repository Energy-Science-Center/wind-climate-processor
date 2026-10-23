import numpy as np
import xarray as xr
from scipy.spatial import cKDTree
import pandas as pd
import os
import logging
from scipy import interpolate
from cmethods import adjust

from climate_to_nexus.constants import (
    CLIMATE_3H_FILE_NAME,
    DOWNSCALED_FILE_NAME,
    MODEL_REFERENCE_HOURLY_FILE_NAME,
    MODEL_TARGET_HOURLY_FILE_NAME,
    WINDTOPO_NC_FILE_NAME,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s — %(levelname)s — %(message)s",
)


def _drop_feb29(da: xr.DataArray) -> xr.DataArray:
    """Remove Feb 29 from a DataArray so all years are 365-day (8760-hour)."""
    mask = ~((da.time.dt.month == 2) & (da.time.dt.day == 29))
    return da.sel(time=mask)


def _deep_merge(base: dict, overrides: dict) -> dict:
    for k, v in overrides.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_merge(base[k], v)
        else:
            base[k] = v
    return base




def get_simulated_wind_data(rcp, year_ref, years_target, climate_3h_11km_dir):
    """
    Get simulated wind data for a specific RCP scenario.
    Returns the wind100m DataArray for the year 2018.
    """
    # Load datasets
    file_100 = os.path.join(climate_3h_11km_dir, CLIMATE_3H_FILE_NAME.format(rcp=rcp))

    ds_100 = xr.open_dataset(file_100)

    wind100m_ref = ds_100["wind100m"].sel(time=ds_100.time.dt.year == year_ref, method="nearest")
    wind100m_target_list = []
    for year in years_target:
        wind100m_year = ds_100["wind100m"].sel(time=ds_100.time.dt.year == year, method="nearest")
        wind100m_target_list.append(wind100m_year)

    wind100m_target = xr.concat(wind100m_target_list, dim="time")
    return wind100m_ref, wind100m_target


def interpolate_to_hourly(data_3h, year):
    """
    Interpolate 3-hourly wind data to hourly resolution using cubic spline interpolation.
    Supports 3D input: [time, lat, lon].
    """
    target_time = pd.date_range(f"{year}-01-01", f"{year}-12-31T23:00", freq="h")

    def to_doy_hour(time_vals):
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
    interpolated_flat = interpolator(target_coords)  # (new_time, n_pixels)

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


def apply_delta_mapping(obs, simh, simp, variable_name):
    """
    Apply delta mapping (DM) to a single variable.

    Scales the observed distribution by the ratio of the simulated projected
    mean to the simulated historical mean (multiplicative delta):
        corrected(t) = obs(t) * (mean(simp) / mean(simh))

    Parameters:
    -----------
    obs : xarray.DataArray
        Observed/reference data (typical years)
    simh : xarray.DataArray
        Simulated historical data (control period)
    simp : xarray.DataArray
        Simulated data to be adjusted (projection period)
    variable_name : str
        Name of the variable being processed

    Returns:
    --------
    xarray.DataArray
        Bias-corrected data
    """
    try:
        dm_adjusted = adjust(
            method="delta_method",
            obs=obs,
            simh=simh,
            simp=simp,
            kind="*"  # Multiplicative: corrected = obs * (mean(simp) / mean(simh))
        )

        if hasattr(dm_adjusted, 'shape'):
            return dm_adjusted
        elif hasattr(dm_adjusted, 'data_vars'):
            var_name = list(dm_adjusted.data_vars.keys())[0]
            return dm_adjusted[var_name]
        else:
            return None

    except Exception as e:
        print(f"Error in delta mapping for {variable_name}: {str(e)}")
        return None


def apply_delta_quantile_mapping(obs, simh, simp, variable_name, n_quantiles=100):
    """
    Apply delta quantile mapping to a single variable.
    
    Parameters:
    -----------
    obs : xarray.DataArray
        Observed/reference data (typical years)
    simh : xarray.DataArray  
        Simulated historical data (control period)
    simp : xarray.DataArray
        Simulated data to be adjusted (projection period)
    variable_name : str
        Name of the variable being processed
    n_quantiles : int
        Number of quantiles for mapping
        
    Returns:
    --------
    xarray.DataArray
        Bias-corrected data
    """
    try:
        # Apply delta quantile mapping using cmethods
        qdm_adjusted = adjust(
            method="quantile_delta_mapping",
            obs=obs,
            simh=simh,
            simp=simp,
            n_quantiles=n_quantiles,
            kind="*"  # Additive correction for solar irradiance
        )
        
        # Handle both DataArray and Dataset returns from cmethods
        if hasattr(qdm_adjusted, 'shape'):
            return qdm_adjusted
        elif hasattr(qdm_adjusted, 'data_vars'):
            # If it's a Dataset, get the first (and should be only) variable
            var_name = list(qdm_adjusted.data_vars.keys())[0]
            result = qdm_adjusted[var_name]
            return result
        else:
            return None
        
    except Exception as e:
        print(f"Error in delta quantile mapping for {variable_name}: {str(e)}")
        return None


def apply_signal_preserving_qdm(obs, simp, n_quantiles=100):
    """
    Map obs values to simp's quantile distribution, pixel by pixel, then
    rescale so the output mean exactly equals the climate model projected mean.

    Step 1 — quantile mapping (obs → simp distribution):
        corrected_raw(t) = F_simp⁻¹( F_obs( obs(t) ) )

    Step 2 — exact mean preservation:
        corrected(t) = corrected_raw(t) × ( mean(simp) / mean(corrected_raw) )

    No simh used, so the correction is independent of single-year sampling
    noise in the reference year. RCP85 and RCP26 only diverge where their
    projected means actually differ.

    Parameters
    ----------
    obs  : xr.DataArray  shape (time_obs, pixel)  — observed reference
    simp : xr.DataArray  shape (time_simp, pixel) — climate model projection
    n_quantiles : int    — number of quantile levels for interpolation

    Returns
    -------
    xr.DataArray  shape (time_obs, pixel), same coords as obs
    """
    levels = np.linspace(0, 1, n_quantiles)
    obs_vals  = obs.values.astype(np.float64)   # (n_time_obs,  n_pixels)
    simp_vals = simp.values.astype(np.float64)  # (n_time_simp, n_pixels)
    n_pixels  = obs_vals.shape[1]

    out = np.empty_like(obs_vals)
    for j in range(n_pixels):
        q_obs  = np.quantile(obs_vals[:, j],  levels)
        q_simp = np.quantile(simp_vals[:, j], levels)

        # Step 1: rank each obs value in the obs distribution, map to simp quantiles
        ranks = np.interp(obs_vals[:, j], q_obs, levels)
        raw   = np.interp(ranks, levels, q_simp)

        # Step 2: exact mean preservation — rescale so mean(output) = mean(simp)
        simp_mean = np.mean(simp_vals[:, j])
        raw_mean  = np.mean(raw)
        out[:, j] = raw * (simp_mean / raw_mean) if raw_mean != 0 else raw

    return xr.DataArray(out.astype(np.float32), coords=obs.coords, dims=obs.dims)


def build_pooled_simh(rcp, simh_years, climate_3h_11km_dir):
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
        wind = ds["wind100m"]
        years_in_file = set(int(y) for y in np.unique(wind.time.dt.year.values))
        years = [y for y in range(simh_years[0], simh_years[1] + 1) if y in years_in_file]
        hourly = [
            interpolate_to_hourly(wind.sel(time=wind.time.dt.year == y).load(), y)
            for y in years
        ]
    return _drop_feb29(xr.concat(hourly, dim="time")), years


def apply_pooled_percentile_qdm(obs_px, simh_cells, simp_cells, cell_of_pixel, n_percentiles=99,
                                max_scaling_factor=10.0, block_size=5000):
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


def apply_coarse_cell_group_scaling(obs_valid, simp_valid, nn_idx):
    """
    Scale observed fine-resolution pixels in groups, one group per coarse cell.

    For each coarse 11km cell, all fine 265m pixels belonging to it are scaled
    by a single factor so their aggregate (spatial+temporal) mean matches the
    climate model's projected mean for that cell.  Relative spatial differences
    within a cell are preserved; the overall level is set by the climate model,
    making the result insensitive to whether the single observed year was
    atypically calm or windy.

    Parameters
    ----------
    obs_valid  : xr.DataArray (time, pixel)  — observed reference (1 year, fine grid)
    simp_valid : xr.DataArray (time, pixel)  — climate model projection remapped to
                 fine pixels (pixels sharing a coarse cell have identical values)
    nn_idx     : np.ndarray (pixel,)         — flat coarse-grid index for each pixel

    Returns
    -------
    xr.DataArray  same shape as obs_valid
    """
    obs_np  = obs_valid.values.astype(np.float64)   # (n_time, n_valid)
    simp_np = simp_valid.values.astype(np.float64)  # (n_time, n_valid)
    out     = obs_np.copy()

    for cell_idx in np.unique(nn_idx):
        group_pixels = np.where(nn_idx == cell_idx)[0]
        obs_group_mean = obs_np[:, group_pixels].mean()
        # All pixels in the group share the same simp time series (same nearest coarse cell)
        simp_mean = simp_np[:, group_pixels[0]].mean()
        if obs_group_mean > 0:
            out[:, group_pixels] = obs_np[:, group_pixels] * (simp_mean / obs_group_mean)

    return xr.DataArray(out.astype(np.float32), coords=obs_valid.coords, dims=obs_valid.dims)


def main(overrides: dict = None):
    """
    Bias-correct climate wind speeds against historical observations.
    Method is controlled by [processing] downscaling_method in the TOML:
      "delta_method"              — Delta Mapping (simpler, uses simh)
      "quantile_delta_mapping"    — Quantile Delta Mapping (uses simh)
      "signal_preserving_qdm"     — Obs→simp quantile mapping, no simh, mean-preserving
      "pooled_percentile_qdm"     — QDM on percentiles, simh pooled over simh_years of the same RCP
    Configured via modules_playlist/climate_wind_downscaling.toml; pipeline
    overrides are merged on top.
    """
    config = {}
    if overrides:
        _deep_merge(config, overrides)

    proc = config.get("processing", {})
    paths = config.get("paths", {})
    # Accept either pipeline-style 'scenarios' list or standalone 'rcp' string
    scenarios = proc.get("scenarios") or [proc.get("rcp", "rcp85")]
    ref_year = proc.get("ref_year", 2016)
    target_years_default = proc.get("target_years", [2030])
    year_map = config.get("year_map", {})  # {rcp: {nexus_year: source_year}} from pipeline TOML
    downscaling_method = proc.get("downscaling_method", "delta_method")

    climate_3h_11km_dir = paths.get("climate_3h_11km_dir", "data/1_inputs/climate_wind/wind_speed_3h_11km")
    wind_historical_nc_dir = paths.get("wind_historical_nc_dir", "data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution")
    wind_historical_nc_path = os.path.join(wind_historical_nc_dir, WINDTOPO_NC_FILE_NAME)
    wind_downscaled_dir = paths.get("wind_downscaled_dir", "data/1_inputs/climate_wind/downscaled_data")

    os.makedirs(wind_historical_nc_dir, exist_ok=True)
    os.makedirs(wind_downscaled_dir, exist_ok=True)

    for rcp in scenarios:
        # Derive target years: prefer year_map[rcp] values (pipeline mode), else fall back to
        # the flat target_years list (standalone mode).
        if rcp in year_map:
            target_years = sorted(set(year_map[rcp].values()))
            logging.info(f"Downscaling: scenario={rcp}, years={target_years} (from year_map)")
        else:
            target_years = target_years_default
            logging.info(f"Downscaling: scenario={rcp}, years={target_years}")

        nc_enc = {"zlib": True, "complevel": 5, "dtype": "float32", "_FillValue": -9999.0}

        # Step A+B: build wind_simh (simulated historical) and wind_simp (simulated projected) if not present
        ref_path = os.path.join(wind_historical_nc_dir, MODEL_REFERENCE_HOURLY_FILE_NAME.format(rcp=rcp))
        targets_path = os.path.join(wind_historical_nc_dir, MODEL_TARGET_HOURLY_FILE_NAME.format(rcp=rcp))

        # Also regenerate if the existing targets file is missing any of the requested years
        # (e.g. a previous run used different target_years)
        targets_missing_years = False
        if os.path.exists(targets_path):
            with xr.open_dataset(targets_path) as _ds:
                years_in_file = set(_ds.time.dt.year.values)
            missing = [y for y in target_years if y not in years_in_file]
            if missing:
                logging.warning(
                    f"{targets_path} exists but is missing years {missing} — will regenerate."
                )
                targets_missing_years = True

        if not os.path.exists(ref_path) or not os.path.exists(targets_path) or targets_missing_years:
            print(f"Intermediate files not found — running Steps A+B for {rcp}...")
            wind_ref_raw, wind_targets_raw = get_simulated_wind_data(rcp, ref_year, target_years, climate_3h_11km_dir)

            print(f"Interpolating reference year {ref_year} to hourly...")
            wind_ref_hourly = interpolate_to_hourly(wind_ref_raw, ref_year)
            wind_ref_hourly.to_netcdf(ref_path, encoding={"wind100m": nc_enc})
            print(f"Saved: {ref_path}")

            print(f"Interpolating target years {target_years} to hourly...")
            wind_targets_hourly_list = []
            for year in target_years:
                print(f"  Interpolating year {year}...")
                wind_target = wind_targets_raw.sel(time=wind_targets_raw.time.dt.year == year)
                wind_targets_hourly_list.append(interpolate_to_hourly(wind_target, year))
            wind_targets_hourly = xr.concat(wind_targets_hourly_list, dim="time")
            wind_targets_hourly.to_netcdf(targets_path, encoding={"wind100m": nc_enc})
            print(f"Saved: {targets_path}")

        if not os.path.exists(wind_historical_nc_path):
            raise FileNotFoundError(
                f"WindTopo NetCDF not found: {wind_historical_nc_path}. Run Stage 0 (windtopo_nc) first."
            )

        print("Loading datasets...")
        try:
            # chunks on the large obs file keeps it out of RAM until needed
            wind_obs = xr.open_dataset(wind_historical_nc_path, chunks={"time": 500})
            wind_targets = xr.open_dataset(targets_path)
            wind_ref = xr.open_dataset(ref_path)
            print("All datasets loaded successfully")
        except Exception as e:
            raise RuntimeError(f"Failed to load datasets for {rcp}: {e}") from e

        obs_lat_min, obs_lat_max = float(wind_obs.lat.min()), float(wind_obs.lat.max())
        obs_lon_min, obs_lon_max = float(wind_obs.lon.min()), float(wind_obs.lon.max())
        ref_lat_min, ref_lat_max = float(wind_ref.lat.min()), float(wind_ref.lat.max())
        ref_lon_min, ref_lon_max = float(wind_ref.lon.min()), float(wind_ref.lon.max())

        logging.info(
            f"Obs grid : lat [{obs_lat_min:.3f}, {obs_lat_max:.3f}]  "
            f"lon [{obs_lon_min:.3f}, {obs_lon_max:.3f}]  "
            f"({len(wind_obs.lat)}×{len(wind_obs.lon)} pts)"
        )
        logging.info(
            f"Ref grid : lat [{ref_lat_min:.3f}, {ref_lat_max:.3f}]  "
            f"lon [{ref_lon_min:.3f}, {ref_lon_max:.3f}]  "
            f"({len(wind_ref.lat)}×{len(wind_ref.lon)} pts)"
        )
        logging.info("Grids differ in resolution — nearest-neighbour remapping climate model onto obs grid.")

        # Warn if obs extends significantly outside the climate model domain
        margin = 0.5  # degrees
        if (obs_lat_min < ref_lat_min - margin or obs_lat_max > ref_lat_max + margin or
                obs_lon_min < ref_lon_min - margin or obs_lon_max > ref_lon_max + margin):
            logging.warning(
                "Obs domain extends beyond climate model domain by more than 0.5°. "
                "Edge points will be extrapolated to nearest climate model cell."
            )

        # Step 1: load obs and compute valid mask first — before touching climate data
        wind_obs_renamed = wind_obs.rename({"historical_wind_speed": "wind100m"})
        obs_da = _drop_feb29(wind_obs_renamed["wind100m"].load())  # load once, reused every year

        valid_mask = obs_da.notnull().any(dim="time")
        n_valid = int(valid_mask.sum())
        n_total = valid_mask.size
        logging.info(f"Valid obs grid points: {n_valid}/{n_total} ({n_valid/n_total*100:.1f}%)")

        n_lat, n_lon = len(obs_da.lat), len(obs_da.lon)
        valid_pixel_indices = np.where(valid_mask.values.ravel())[0]
        row_idx, col_idx = np.unravel_index(valid_pixel_indices, (n_lat, n_lon))

        # Step 2: build KDTree only for the valid obs pixels — skips the 93% with no data.
        # The spatial mapping is time-invariant so we compute it once and reuse it.
        logging.info("Building KDTree spatial remap (valid pixels only)...")
        sim_lats_2d, sim_lons_2d = np.meshgrid(
            wind_ref.lat.values, wind_ref.lon.values, indexing="ij"
        )
        sim_coords = np.column_stack([sim_lats_2d.ravel(), sim_lons_2d.ravel()])
        tree = cKDTree(sim_coords)

        obs_lats_2d, obs_lons_2d = np.meshgrid(
            wind_obs.lat.values, wind_obs.lon.values, indexing="ij"
        )
        obs_coords_valid = np.column_stack([
            obs_lats_2d.ravel()[valid_pixel_indices],
            obs_lons_2d.ravel()[valid_pixel_indices],
        ])
        _, nn_idx = tree.query(obs_coords_valid, workers=-1)  # use all CPU cores
        nn_row, nn_col = np.unravel_index(nn_idx, sim_lats_2d.shape)
        logging.info(f"KDTree remap built for {n_valid} valid pixels.")

        def _remap_to_valid(climate_da):
            """Remap (time, lat_sim, lon_sim) → DataArray (time, pixel) for valid pixels only."""
            raw = climate_da.values[:, nn_row, nn_col]  # (time, n_valid)
            time_coord = climate_da.time.values
            da = xr.DataArray(raw, coords={"time": time_coord, "pixel": np.arange(n_valid)},
                              dims=["time", "pixel"])
            return _drop_feb29(da)

        simh_valid = _remap_to_valid(wind_ref["wind100m"])
        obs_valid = (obs_da.stack(pixel=("lat", "lon"))
                     .isel(pixel=valid_pixel_indices)
                     .reset_index("pixel"))

        # pooled_percentile_qdm works per coarse cell: keep only the cells that own valid pixels.
        if downscaling_method == "pooled_percentile_qdm":
            used_cells, cell_of_pixel = np.unique(nn_idx, return_inverse=True)
            simh_years = proc.get("simh_years", [ref_year, ref_year])
            simh_pooled, simh_years_used = build_pooled_simh(rcp, simh_years, climate_3h_11km_dir)
            simh_cells = simh_pooled.values.reshape(len(simh_pooled.time), -1)[:, used_cells]
            logging.info(f"Pooled simh for {rcp}: years {simh_years_used} "
                         f"({len(simh_pooled.time)} h, {len(used_cells)} coarse cells)")
            del simh_pooled

        # Step 3: process each year and write to its own file immediately.
        # Each full spatial grid is ~37 GB; never hold more than one year in RAM.
        nc_enc_out = {"wind100m": {"zlib": True, "complevel": 5, "dtype": "float32", "_FillValue": -9999.0}}
        years_written = []

        for year in target_years:
            print(f"\nProcessing year {year}...")
            simp_raw = wind_targets.sel(time=wind_targets.time.dt.year == year)
            simp_valid = _remap_to_valid(simp_raw["wind100m"])

            print(f"Applying {downscaling_method}...")
            if downscaling_method == "delta_method":
                wind_corrected_valid = apply_delta_mapping(
                    obs=obs_valid, simh=simh_valid, simp=simp_valid, variable_name="wind100m"
                )
            elif downscaling_method == "quantile_delta_mapping":
                n_quantiles = proc.get("n_quantiles", 100)
                wind_corrected_valid = apply_delta_quantile_mapping(
                    obs=obs_valid, simh=simh_valid, simp=simp_valid,
                    variable_name="wind100m", n_quantiles=n_quantiles
                )
            elif downscaling_method == "signal_preserving_qdm":
                n_quantiles = proc.get("n_quantiles", 100)
                wind_corrected_valid = apply_signal_preserving_qdm(
                    obs=obs_valid, simp=simp_valid, n_quantiles=n_quantiles
                )
            elif downscaling_method == "coarse_cell_group_scaling":
                wind_corrected_valid = apply_coarse_cell_group_scaling(
                    obs_valid=obs_valid, simp_valid=simp_valid, nn_idx=nn_idx
                )
            elif downscaling_method == "pooled_percentile_qdm":
                simp_da = _drop_feb29(simp_raw["wind100m"])
                simp_cells = simp_da.values.reshape(len(simp_da.time), -1)[:, used_cells]
                corrected = apply_pooled_percentile_qdm(
                    obs_px=obs_valid.values, simh_cells=simh_cells, simp_cells=simp_cells,
                    cell_of_pixel=cell_of_pixel, n_percentiles=proc.get("n_percentiles", 99),
                )
                wind_corrected_valid = xr.DataArray(corrected, dims=["time", "pixel"])
            else:
                raise ValueError(f"Unknown downscaling_method: '{downscaling_method}'. "
                                 "Use 'delta_method', 'quantile_delta_mapping', "
                                 "'signal_preserving_qdm', 'coarse_cell_group_scaling', "
                                 "or 'pooled_percentile_qdm'.")

            if wind_corrected_valid is not None:
                n_time = len(simp_valid.time)
                full_vals = np.full((n_time, n_lat, n_lon), np.nan, dtype=np.float32)
                full_vals[:, row_idx, col_idx] = wind_corrected_valid.values

                wind_corrected = xr.DataArray(
                    full_vals,
                    coords={"time": simp_valid.time, "lat": obs_da.lat, "lon": obs_da.lon},
                    dims=["time", "lat", "lon"],
                    name="wind100m"
                )

                valid_vals = full_vals[:, row_idx, col_idx]
                print(f"Bias correction successful! shape={wind_corrected.shape}, "
                      f"range={np.nanmin(valid_vals):.2f}–{np.nanmax(valid_vals):.2f}")

                out_path = os.path.join(wind_downscaled_dir, DOWNSCALED_FILE_NAME.format(rcp=rcp, climate_year=year))
                wind_corrected.to_dataset(name="wind100m").to_netcdf(out_path, encoding=nc_enc_out)
                years_written.append(year)
                print(f"Saved: {out_path}")

                del full_vals, wind_corrected  # free ~37 GB before next year
            else:
                print(f"Bias correction failed for year {year}")

        if years_written:
            print(f"\nSaved {len(years_written)} year(s) for {rcp}: {years_written}")
        else:
            print(f"No years corrected successfully for {rcp} — nothing saved.")


if __name__ == "__main__":
    main()