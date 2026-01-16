import numpy as np
import xarray as xr
import rioxarray
import re
import pandas as pd
import os
import logging
import time

import matplotlib.pyplot as plt

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s — %(levelname)s — %(message)s",
)


WIND_HISTORICAL_DIR = "C:\\Users\\jspaete\\Documents\\Code\\s2z_final_js\\data\\input\\wind\\historical\\WindTopo_windspeed_100m_res5x"
WIND_OUTPUT_FILE = f"H:/repos/s2z_climate_to_nexus/data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution/WindTopo_windspeed_100m_res5x.nc"


def extract_historical_wind_speed_one_file(file_path):
    """
    Extract matched observation points from a single 6-layer TIFF file.

    Parameters:
    -----------
    file_path : str
        Path to the .tif file.

    Returns:
    --------
    xarray.DataArray
        Shape: (time=6, lat, lon) — hourly values for all points.
    """
    # Load the full 6-layer .tif file
    obs = rioxarray.open_rasterio(file_path)

    obs = obs.rio.reproject("EPSG:4326")  # Ensure same CRS


    # Parse timestamps from filename
    match = re.search(r'_(\d{10})_(\d{10})_', file_path)
    if not match:
        raise ValueError(f"Could not extract timestamps from filename: {file_path}")
    start_str, end_str = match.groups()
    start_time = pd.to_datetime(start_str, format="%Y%m%d%H")
    times = pd.date_range(start=start_time, periods=6, freq="h")


    # Create DataArray
    da = xr.DataArray(
        obs.values,
        coords={
            "time": times,
            "lat": obs.rio.y,
            "lon": obs.rio.x
        },
        dims=["time", "lat", "lon"],
        name="historical_wind_speed"
    )
    
    return da



def extract_historical_wind_data(save_to_file=True):
    """
    Extract historical wind speed data from multiple GeoTIFF files and map them to a reference grid."""

    ########### 1. List all files
    file_list = sorted([
        os.path.join(WIND_HISTORICAL_DIR, f) for f in os.listdir(WIND_HISTORICAL_DIR)
        if f.endswith(".tif")
    ])

    print(f"Found {len(file_list)} TIFF files.")



    ############ 3. Loop through all files and extract hourly data
    all_dataarrays = []
    logging.info(f"Extracting wind speed from {len(file_list)} historical files...")
    for file_path in file_list:
        try:
            da = extract_historical_wind_speed_one_file(file_path)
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


        wind_obs_trimmed.to_netcdf(WIND_OUTPUT_FILE, encoding={
            "historical_wind_speed": {
                "zlib": True,
                "complevel": 5,
                "dtype": "float32",
                "_FillValue": -9999.0
            }
        })
    return wind_obs_all




def main():
    """
    Main function to extract and process historical wind data.
    """

    extract_historical_wind_data()


if __name__ == "__main__":
    main()