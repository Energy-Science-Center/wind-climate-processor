"""Downscaling methods compared with pooled_percentile_qdm and no longer used by the pipeline.

Kept for experiments/compare_downscaling_region.py. obs, simh and simp follow the cmethods terms:
observations, model reference period and model target period.
"""

import logging
import os

import numpy as np
import rioxarray  # noqa: F401  (registers .rio)
import xarray as xr
from cmethods import adjust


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


# Diagnostic of apply_coarse_cell_group_scaling (was in downscaling_validation.py).
def _save_coarse_cell_means(
    corrected_valid: xr.DataArray,
    nn_idx: np.ndarray,
    sim_lats_2d: np.ndarray,
    wind_ref: xr.Dataset,
    rcp: str,
    year: int,
    out_dir: str,
) -> None:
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
    logging.info(f"Saved coarse-cell means GeoTIFF: {path}")
