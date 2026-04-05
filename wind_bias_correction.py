import numpy as np
import xarray as xr
import rioxarray
from scipy.spatial import cKDTree
import re
import pandas as pd
import os
from pathlib import Path
from tqdm import tqdm  # optional for progress bar
import logging
from scipy import interpolate
from cmethods import adjust
import time

import matplotlib.pyplot as plt

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s — %(levelname)s — %(message)s",
)

REF_HEIGTH_100 = 100  # m
REF_HEIGTH_150 = 150  # m
TARGET_HEIGHT_10 = 10  # m


def _deep_merge(base: dict, overrides: dict) -> dict:
    for k, v in overrides.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_merge(base[k], v)
        else:
            base[k] = v
    return base


def load_config():
    path = Path(__file__).parent / "modules_playlist" / "climate_wind_downscaling.toml"
    with open(path, "rb") as f:
        return tomllib.load(f)


def get_simulated_wind_data(rcp, year_ref, years_target, climate_3h_11km_dir):
    """
    Get simulated wind data for a specific RCP scenario.
    Returns the wind100m DataArray for the year 2018.
    """
    # Load datasets
    file_100 = os.path.join(climate_3h_11km_dir, "wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_" + rcp + ".nc")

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


def get_point_mapping_simulated_to_observed_new(tiff_path, sim_data):
    """
    Find the nearest observation grid point in the high spatial historical wind data for each simulated grid point.
    """
    logging.info(f"Creating mapping from simulated to observed grid points")

    # Load and reproject observed file to match simulated CRS (assumed EPSG:4326)
    obs = rioxarray.open_rasterio(tiff_path)
    obs = obs.rio.reproject("EPSG:4326")
    print(f"crs observed: {obs.rio.crs}, crs simulated: {sim_data.rio.crs}")

    # Get simulated lat/lon coordinates
    lats, lons = np.meshgrid(sim_data.lat.values, sim_data.lon.values, indexing="ij")
    sim_coords = np.column_stack([lats.ravel(), lons.ravel()])

    # Get observed lat/lon coordinates from raster
    obs_lat = obs.y.values
    obs_lon = obs.x.values
    xx, yy = np.meshgrid(obs_lon, obs_lat)
    obs_latlon = np.column_stack([yy.ravel(), xx.ravel()])  # shape (n_pixels, 2)

    # Build KDTree and match
    tree = cKDTree(obs_latlon)
    dists, indices = tree.query(sim_coords)

    # Need number of rows and cols for index unraveling
    nrows, ncols = obs.shape[-2], obs.shape[-1]
    matched_obs_indices = np.column_stack(np.unravel_index(indices, (nrows, ncols)))

    # Build mapping dict
    mapping = {
        (lat, lon): (int(row), int(col))
        for (lat, lon), (row, col) in zip(sim_coords, matched_obs_indices)
    }
    
    logging.info(f"Created mapping with {len(mapping)} points")
    logging.info(f"Max distance: {dists.max():.6f} degrees")
    logging.info(f"Mean distance: {dists.mean():.6f} degrees")
    
    return mapping


def extract_historical_wind_speed_one_file(file_path, mapping_info):
    """
    Extract matched observation points from a single 6-layer TIFF file.

    Parameters:
    -----------
    file_path : str
        Path to the .tif file.
    mapping_info : dict
        Mapping from (lat, lon) → (row, col) in observation grid.

    Returns:
    --------
    xarray.DataArray
        Shape: (time=6, lat, lon) — hourly values for matched points.
    """
    # Load the full 6-layer .tif file
    obs = rioxarray.open_rasterio(file_path)

    obs = obs.rio.reproject("EPSG:4326")  # Ensure same CRS
    # print(obs)
    layer0 = obs.isel(band=0)  # Select the first time step (0-based index)

    # Count NaN and non-NaN values
    n_nan = np.isnan(layer0).sum().item()
    n_valid = np.isfinite(layer0).sum().item()
    ratio = n_valid / (n_nan + n_valid) if (n_nan + n_valid) > 0 else 0.0

    # print(f"NaN values: {n_nan}")
    # print(f"Valid values: {n_valid}")
    # print(f"Ratio of valid values: {ratio:.2%}")

    # Parse timestamps from filename
    match = re.search(r'_(\d{10})_(\d{10})_', file_path)
    if not match:
        raise ValueError(f"Could not extract timestamps from filename: {file_path}")
    start_str, end_str = match.groups()
    start_time = pd.to_datetime(start_str, format="%Y%m%d%H")
    times = pd.date_range(start=start_time, periods=6, freq="h")

    # Get lat/lon from mapping keys and convert to sorted arrays
    sim_lats = sorted(set(lat for lat, _ in mapping_info.keys()))
    sim_lons = sorted(set(lon for _, lon in mapping_info.keys()))
    
    # Create empty array to hold the data
    data = np.full((6, len(sim_lats), len(sim_lons)), np.nan, dtype=np.float32)

    # Build index maps for array placement
    lat_idx = {lat: i for i, lat in enumerate(sim_lats)}
    lon_idx = {lon: j for j, lon in enumerate(sim_lons)}

    for (lat, lon), (row, col) in mapping_info.items():
        vals = obs[:, row, col].values  # shape: (6,)
        i = lat_idx[lat]
        j = lon_idx[lon]
        data[:, i, j] = vals

    # Create DataArray
    da = xr.DataArray(
        data,
        coords={
            "time": times,
            "lat": sim_lats,
            "lon": sim_lons
        },
        dims=["time", "lat", "lon"],
        name="wind_obs"
    )
    
    return da


def extract_historical_wind_data(wind_ref, wind_historical_tif_dir, wind_historical_nc_path, save_to_file=None):
    """
    Extract historical wind speed data from multiple GeoTIFF files and map them to a reference grid."""

    ########### 1. List all files
    file_list = sorted([
        os.path.join(wind_historical_tif_dir, f) for f in os.listdir(wind_historical_tif_dir)
        if f.endswith(".tif")
    ])

    print(f"Found {len(file_list)} TIFF files.")

    ############# 2. Create mapping_info to map historical grid points to simulated grid points
    sample_file = file_list[0]
    mapping_info = get_point_mapping_simulated_to_observed_new(sample_file, wind_ref)
    check_mapping_accuracy(sample_file, wind_ref, mapping_info, wind_historical_nc_dir=os.path.dirname(wind_historical_nc_path))

    ############ 3. Loop through all files and extract hourly data
    all_dataarrays = []
    logging.info(f"Extracting wind speed from {len(file_list)} historical files...")
    for file_path in tqdm(file_list, desc="Processing files"):
        try:
            da = extract_historical_wind_speed_one_file(file_path, mapping_info)
            all_dataarrays.append(da)
        except Exception as e:
            print(f"Error processing {file_path}: {e}")
            break  # Stop on first error to avoid partial results

    ############# 4. Concatenate all hourly DataArrays into one
    wind_obs_all = xr.concat(all_dataarrays, dim="time")
    wind_obs_all = wind_obs_all.sortby("time")

    ########### 5. Save to file if requested
    if save_to_file:
        # Find grid cells that are always NaN
        valid_mask = wind_obs_all.notnull().any(dim="time")

        # Select only those lat/lon with at least one valid value
        wind_obs_trimmed = wind_obs_all.where(valid_mask, drop=True)
        print(f"Trimmed wind observations shape: {wind_obs_trimmed.shape}")
        print(f"Trimmed wind observations: {wind_obs_trimmed}")

        wind_obs_trimmed.to_netcdf(wind_historical_nc_path, encoding={
            "wind_obs": {
                "zlib": True,
                "complevel": 5,
                "dtype": "float32",
                "_FillValue": -9999.0
            }
        })
    return wind_obs_all


def check_mapping_accuracy(tiff_path, sim_data, mapping, wind_historical_nc_dir):
    """
    Plot simulated grid points and matched observation grid points to verify spatial alignment.
    """
    # Load reprojected observation grid
    obs = rioxarray.open_rasterio(tiff_path)
    obs = obs.rio.reproject("EPSG:4326")

    # Get observation coordinate grid
    obs_lat = obs.y.values
    obs_lon = obs.x.values
    xx, yy = np.meshgrid(obs_lon, obs_lat)

    # Plot with improved visibility
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 8))
    
    # ========== Plot 1: Overview ==========
    # Plot sample of observation grid points (not all - too dense)
    step = max(1, len(obs_lat) // 50)  # Sample every N points
    ax1.scatter(xx[::step, ::step], yy[::step, ::step], 
               s=3, color="lightgray", alpha=0.5, label="Observation Grid (sample)")

    # Plot simulated points
    sim_lats, sim_lons = zip(*mapping.keys())
    ax1.scatter(sim_lons, sim_lats, color="blue", label="Simulated Grid", s=20, alpha=0.8)

    # Plot matched observed points
    matched_rows, matched_cols = zip(*mapping.values())
    matched_obs_lats = obs_lat[list(matched_rows)]
    matched_obs_lons = obs_lon[list(matched_cols)]
    ax1.scatter(matched_obs_lons, matched_obs_lats, 
               color="red", label="Matched Observed Points", s=15, alpha=0.8)

    ax1.set_title("Overview: Simulated vs. Matched Observed Points")
    ax1.set_xlabel("Longitude")
    ax1.set_ylabel("Latitude")
    ax1.legend()
    ax1.grid(True, alpha=0.3)

    # ========== Plot 2: Detailed view of a subset ==========
    # Focus on a smaller region for detail
    sim_lats_arr = np.array(sim_lats)
    sim_lons_arr = np.array(sim_lons)
    
    # Find center and create zoom window
    center_lat = np.mean(sim_lats_arr)
    center_lon = np.mean(sim_lons_arr)
    lat_range = np.ptp(sim_lats_arr)
    lon_range = np.ptp(sim_lons_arr)
    
    # Define zoom window (50% of total range)
    zoom_factor = 0.5
    lat_min = center_lat - lat_range * zoom_factor / 2
    lat_max = center_lat + lat_range * zoom_factor / 2
    lon_min = center_lon - lon_range * zoom_factor / 2
    lon_max = center_lon + lon_range * zoom_factor / 2
    
    # Plot observation grid in zoom area
    mask_obs_lat = (obs_lat >= lat_min) & (obs_lat <= lat_max)
    mask_obs_lon = (obs_lon >= lon_min) & (obs_lon <= lon_max)
    
    xx_zoom = xx[np.ix_(mask_obs_lat, mask_obs_lon)]
    yy_zoom = yy[np.ix_(mask_obs_lat, mask_obs_lon)]
    
    ax2.scatter(xx_zoom, yy_zoom, s=8, color="lightgray", alpha=0.7, label="Observation Grid")
    
    # Plot simulated points in zoom area
    mask_sim = ((sim_lats_arr >= lat_min) & (sim_lats_arr <= lat_max) & 
                (sim_lons_arr >= lon_min) & (sim_lons_arr <= lon_max))
    
    if np.any(mask_sim):
        ax2.scatter(sim_lons_arr[mask_sim], sim_lats_arr[mask_sim], 
                   color="blue", label="Simulated Grid", s=50, alpha=0.8, edgecolors='black')
        
        # Plot corresponding matched points
        matched_lats_arr = np.array(matched_obs_lats)
        matched_lons_arr = np.array(matched_obs_lons)
        ax2.scatter(matched_lons_arr[mask_sim], matched_lats_arr[mask_sim], 
                   color="red", label="Matched Observed", s=40, alpha=0.8, edgecolors='black')
        
        # Draw lines connecting simulated to matched points
        for i in np.where(mask_sim)[0]:
            ax2.plot([sim_lons_arr[i], matched_lons_arr[i]], 
                    [sim_lats_arr[i], matched_lats_arr[i]], 
                    'k--', alpha=0.3, linewidth=0.5)

    ax2.set_title("Detailed View: Matching Connections")
    ax2.set_xlabel("Longitude")
    ax2.set_ylabel("Latitude")
    ax2.legend()
    ax2.grid(True, alpha=0.3)
    ax2.set_xlim(lon_min, lon_max)
    ax2.set_ylim(lat_min, lat_max)

    plt.tight_layout()
    
    # Save file
    plt.savefig(f"{wind_historical_nc_dir}/mapping_accuracy_check.png", dpi=300, bbox_inches='tight')
    logging.info(f"Mapping accuracy check saved")
    
    # Print some statistics
    print(f"\nMapping Statistics:")
    print(f"Number of simulated points: {len(mapping)}")
    print(f"Simulated grid bounds: lat {min(sim_lats):.3f} to {max(sim_lats):.3f}, "
          f"lon {min(sim_lons):.3f} to {max(sim_lons):.3f}")
    print(f"Observation grid bounds: lat {obs_lat.min():.3f} to {obs_lat.max():.3f}, "
          f"lon {obs_lon.min():.3f} to {obs_lon.max():.3f}")
    print(f"Observation grid shape: {obs.shape}")

    plt.show()


def validate_data_alignment(obs, simh, simp):
    """
    Check for data alignment issues before bias correction
    """
    print("\n=== DATA VALIDATION ===")
    
    # Check shapes
    print(f"Observed data shape: {obs.shape}")
    print(f"Simulated historical shape: {simh.shape}")  
    print(f"Simulated projection shape: {simp.shape}")
    
    # Check for NaN values
    obs_nan_pct = (obs.isnull().sum() / obs.size * 100).values
    simh_nan_pct = (simh.isnull().sum() / simh.size * 100).values
    simp_nan_pct = (simp.isnull().sum() / simp.size * 100).values
    
    print(f"NaN percentage - Obs: {obs_nan_pct:.1f}%, SimH: {simh_nan_pct:.1f}%, SimP: {simp_nan_pct:.1f}%")
    
    # Check coordinate alignment
    print(f"Obs lat range: {obs.lat.min().values:.3f} to {obs.lat.max().values:.3f}")
    print(f"Obs lon range: {obs.lon.min().values:.3f} to {obs.lon.max().values:.3f}")
    print(f"SimH lat range: {simh.lat.min().values:.3f} to {simh.lat.max().values:.3f}")
    print(f"SimH lon range: {simh.lon.min().values:.3f} to {simh.lon.max().values:.3f}")
    
    # Check data ranges
    print(f"Obs data range: {obs.min().values:.2f} to {obs.max().values:.2f}")
    print(f"SimH data range: {simh.min().values:.2f} to {simh.max().values:.2f}")
    print(f"SimP data range: {simp.min().values:.2f} to {simp.max().values:.2f}")
    
    # Check time overlap
    if hasattr(obs, 'time') and hasattr(simh, 'time'):
        obs_years = set(obs.time.dt.year.values)
        simh_years = set(simh.time.dt.year.values)
        overlap = obs_years.intersection(simh_years)
        print(f"Time overlap: {len(overlap)} years ({min(overlap) if overlap else 'None'} to {max(overlap) if overlap else 'None'})")
    
    # Identify problematic grid points
    valid_obs = obs.notnull().any(dim='time') if 'time' in obs.dims else obs.notnull()
    valid_simh = simh.notnull().any(dim='time') if 'time' in simh.dims else simh.notnull()
    valid_both = valid_obs & valid_simh
    
    n_valid_points = valid_both.sum().values
    n_total_points = valid_both.size
    
    print(f"Grid points with valid data in both datasets: {n_valid_points}/{n_total_points} ({n_valid_points/n_total_points*100:.1f}%)")
    
    if n_valid_points == 0:
        print("ERROR: No grid points have valid data in both datasets!")
        return False
    elif n_valid_points < n_total_points * 0.5:
        print("WARNING: Less than 50% of grid points have valid data in both datasets")
    
    return True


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


def main(overrides: dict = None):
    """
    Bias-correct climate wind speeds against historical observations (QDM).
    Configured via modules_playlist/climate_wind_downscaling.toml; pipeline
    overrides are merged on top.
    """
    config = load_config()
    if overrides:
        _deep_merge(config, overrides)

    proc = config.get("processing", {})
    paths = config.get("paths", {})
    # Accept either pipeline-style 'scenarios' list or standalone 'rcp' string
    scenarios = proc.get("scenarios") or [proc.get("rcp", "rcp85")]
    ref_year = proc.get("ref_year", 2016)
    target_years = proc.get("target_years", [2030])

    climate_3h_11km_dir = paths.get("climate_3h_11km_dir", "data/1_inputs/climate_wind/wind_speed_3h_11km")
    wind_historical_tif_dir = paths.get("wind_historical_tif_dir", "data/1_inputs/historical/historical/WindTopo_windspeed_100m_res5x")
    wind_historical_nc_dir = paths.get("wind_historical_nc_dir", "data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution")
    wind_historical_nc_path = os.path.join(wind_historical_nc_dir, "WindTopo_windspeed_100m_res5x.nc")
    wind_downscaled_dir = paths.get("wind_downscaled_dir", "data/1_inputs/climate_wind/downscaled_data")

    os.makedirs(wind_historical_nc_dir, exist_ok=True)
    os.makedirs(wind_downscaled_dir, exist_ok=True)

    for rcp in scenarios:
        logging.info(f"Downscaling: scenario={rcp}, years={target_years}")

        nc_enc = {"zlib": True, "complevel": 5, "dtype": "float32", "_FillValue": -9999.0}

        # Step A+B: build wind_simh (simulated historical) and wind_simp (simulated projected) if not present
        ref_path = os.path.join(wind_historical_nc_dir, f"wind_simh_1h_{rcp}.nc")
        targets_path = os.path.join(wind_historical_nc_dir, f"wind_simp_1h_{rcp}.nc")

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

        # Step C: build wind_obs if not present
        if not os.path.exists(wind_historical_nc_path):
            print("Historical summary not found — running Step C...")
            wind_ref_tmp = xr.open_dataset(ref_path)
            extract_historical_wind_data(wind_ref_tmp["wind100m"], wind_historical_tif_dir, wind_historical_nc_path, save_to_file=True)
            print(f"Saved: {wind_historical_nc_path}")

        print("Loading datasets...")
        try:
            wind_obs = xr.open_dataset(wind_historical_nc_path)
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

        simh = wind_ref.interp(lat=wind_obs.lat, lon=wind_obs.lon, method="nearest")
        wind_obs_renamed = wind_obs.rename({"historical_wind_speed": "wind100m"})
        obs_da = wind_obs_renamed["wind100m"]
        simh_da = simh["wind100m"]

        # Build valid mask: pixels where obs has at least one non-NaN time step
        valid_mask = obs_da.notnull().any(dim="time")
        n_valid = int(valid_mask.sum())
        n_total = valid_mask.size
        logging.info(f"Valid obs grid points: {n_valid}/{n_total} ({n_valid/n_total*100:.1f}%)")

        # Determine indices of valid pixels in the flattened lat×lon grid
        n_lat, n_lon = len(obs_da.lat), len(obs_da.lon)
        valid_pixel_indices = np.where(valid_mask.values.ravel())[0]
        row_idx, col_idx = np.unravel_index(valid_pixel_indices, (n_lat, n_lon))

        # Stack spatial dims and select only valid pixels so cmethods never sees all-NaN slices
        obs_valid = (obs_da.stack(pixel=("lat", "lon"))
                     .isel(pixel=valid_pixel_indices)
                     .reset_index("pixel"))
        simh_valid = (simh_da.stack(pixel=("lat", "lon"))
                      .isel(pixel=valid_pixel_indices)
                      .reset_index("pixel"))

        corrected_years = []
        for year in target_years:
            print(f"\nProcessing year {year}...")
            simp = wind_targets.sel(time=wind_targets.time.dt.year == year)
            simp = simp.interp(lat=wind_obs.lat, lon=wind_obs.lon, method="nearest")
            simp_da = simp["wind100m"]

            simp_valid = (simp_da.stack(pixel=("lat", "lon"))
                          .isel(pixel=valid_pixel_indices)
                          .reset_index("pixel"))

            print("\nApplying delta quantile mapping...")
            wind_corrected_valid = apply_delta_quantile_mapping(
                obs=obs_valid,
                simh=simh_valid,
                simp=simp_valid,
                variable_name="wind100m"
            )

            if wind_corrected_valid is not None:
                # Reconstruct full spatial grid; invalid pixels stay NaN
                full_vals = np.full((len(simp_valid.time), n_lat, n_lon), np.nan, dtype=np.float32)
                full_vals[:, row_idx, col_idx] = wind_corrected_valid.values

                wind_corrected = xr.DataArray(
                    full_vals,
                    coords={"time": simp_da.time, "lat": obs_da.lat, "lon": obs_da.lon},
                    dims=["time", "lat", "lon"],
                    name="wind100m"
                )

                print("Bias correction successful!")
                print(f"Corrected data shape: {wind_corrected.shape}")
                valid_vals = wind_corrected.values[np.isfinite(wind_corrected.values)]
                if len(valid_vals) > 0:
                    print(f"Corrected data range: {valid_vals.min():.2f} to {valid_vals.max():.2f}")

                corrected_years.append(wind_corrected)
            else:
                print(f"Bias correction failed for year {year}")

        if corrected_years:
            wind_all_years = xr.concat(corrected_years, dim="time").to_dataset(name="wind100m")
            out_path = os.path.join(wind_downscaled_dir, f"wind_speed_100m_downscaled_{rcp}.nc")
            wind_all_years.to_netcdf(
                out_path,
                encoding={
                    "wind100m": {
                        "zlib": True,
                        "complevel": 5,
                        "dtype": "float32",
                        "_FillValue": -9999.0
                    }
                }
            )
            print(f"Saved: {out_path}")
        else:
            print(f"No years corrected successfully for {rcp} — nothing saved.")


if __name__ == "__main__":
    main()