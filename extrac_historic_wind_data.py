# import numpy as np
# import xarray as xr
# import rioxarray
# import re
# import pandas as pd
# import os
# import logging
# import time

# import matplotlib.pyplot as plt

# logging.basicConfig(
#     level=logging.INFO,
#     format="%(asctime)s — %(levelname)s — %(message)s",
# )


# WIND_HISTORICAL_DIR = "C:\\Users\\jspaete\\Documents\\Code\\s2z_final_js\\data\\input\\wind\\historical\\WindTopo_windspeed_100m_res5x"
# WIND_OUTPUT_FILE = f"H:/repos/s2z_climate_to_nexus/data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution/WindTopo_windspeed_100m_res5x.nc"


# def extract_historical_wind_speed_one_file(file_path):
#     """
#     Extract matched observation points from a single 6-layer TIFF file.

#     Parameters:
#     -----------
#     file_path : str
#         Path to the .tif file.

#     Returns:
#     --------
#     xarray.DataArray
#         Shape: (time=6, lat, lon) — hourly values for all points.
#     """
#     # Load the full 6-layer .tif file
#     obs = rioxarray.open_rasterio(file_path)

#     obs = obs.rio.reproject("EPSG:4326")  # Ensure same CRS


#     # Parse timestamps from filename
#     match = re.search(r'_(\d{10})_(\d{10})_', file_path)
#     if not match:
#         raise ValueError(f"Could not extract timestamps from filename: {file_path}")
#     start_str, end_str = match.groups()
#     start_time = pd.to_datetime(start_str, format="%Y%m%d%H")
#     times = pd.date_range(start=start_time, periods=6, freq="h")


#     # Create DataArray
#     da = xr.DataArray(
#         obs.values,
#         coords={
#             "time": times,
#             "lat": obs.rio.y,
#             "lon": obs.rio.x
#         },
#         dims=["time", "lat", "lon"],
#         name="historical_wind_speed"
#     )
    
#     return da



# def extract_historical_wind_data(save_to_file=True):
#     """
#     Extract historical wind speed data from multiple GeoTIFF files and map them to a reference grid."""

#     ########### 1. List all files
#     file_list = sorted([
#         os.path.join(WIND_HISTORICAL_DIR, f) for f in os.listdir(WIND_HISTORICAL_DIR)
#         if f.endswith(".tif")
#     ])

#     print(f"Found {len(file_list)} TIFF files.")



#     ############ 3. Loop through all files and extract hourly data
#     all_dataarrays = []
#     logging.info(f"Extracting wind speed from {len(file_list)} historical files...")
#     for file_path in file_list:
#         try:
#             da = extract_historical_wind_speed_one_file(file_path)
#             all_dataarrays.append(da)
#         except Exception as e:
#             print(f"Error processing {file_path}: {e}")
#             break  # Stop on first error to avoid partial results

#     ############# 4. Concatenate all hourly DataArrays into one
#     wind_obs_all = xr.concat(all_dataarrays, dim="time")
#     wind_obs_all = wind_obs_all.sortby("time")

#     ########### 5. Save to file if requested
#     if save_to_file:
#         # Find grid cells that are always NaN
#         valid_mask = wind_obs_all.notnull().any(dim="time")

#         # Select only those lat/lon with at least one valid value
#         wind_obs_trimmed = wind_obs_all.where(valid_mask, drop=True)
#         print(f"Trimmed wind observations shape: {wind_obs_trimmed.shape}")
#         print(f"Trimmed wind observations: {wind_obs_trimmed}")


#         wind_obs_trimmed.to_netcdf(WIND_OUTPUT_FILE, encoding={
#             "historical_wind_speed": {
#                 "zlib": True,
#                 "complevel": 5,
#                 "dtype": "float32",
#                 "_FillValue": -9999.0
#             }
#         })
#     return wind_obs_all




# def main():
#     """
#     Main function to extract and process historical wind data.
#     """

#     extract_historical_wind_data()


# if __name__ == "__main__":
#     main()


import os
import re
import logging
import numpy as np
import pandas as pd
import xarray as xr
import rioxarray
from rasterio.enums import Resampling
from dask.diagnostics import ProgressBar

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s — %(levelname)s — %(message)s",
)

WIND_HISTORICAL_DIR = r"C:\Users\jspaete\Documents\Code\s2z_final_js\data\input\wind\historical\WindTopo_windspeed_100m_res5x"
WIND_OUTPUT_FILE = r"H:\repos\s2z_climate_to_nexus\data\1_inputs\climate_wind\historical_high_temporal_spatial_resolution\WindTopo_windspeed_100m_res5x.nc"


def extract_historical_wind_speed_one_file(file_path):
    """
    Read one 6-band GeoTIFF and return DataArray with time, lat, lon.
    Uses lazy operations to keep data chunked and avoid loading into memory.
    """
    obs = rioxarray.open_rasterio(
        file_path,
        chunks={"band": 6, "x": 512, "y": 512},
    )

    # Use lazy reproject with Dask to avoid loading full array
    try:
        obs = obs.rio.reproject("EPSG:4326", resampling=Resampling.nearest)
    except Exception as e:
        logging.warning(f"Reprojection failed for {file_path}: {e}. Using original CRS.")
    
    obs = obs.rename({"band": "time", "x": "lon", "y": "lat"})
    match = re.search(r'_(\d{10})_(\d{10})_', os.path.basename(file_path))
    if not match:
        raise ValueError(f"Cannot extract timestamp from {file_path}")

    start_time = pd.to_datetime(match.group(1), format="%Y%m%d%H")
    times = pd.date_range(start=start_time, periods=6, freq="h")

    obs = obs.assign_coords(time=times)

    obs.name = "historical_wind_speed"
    return obs


def extract_historical_wind_data(save_to_file=True):
    file_list = [
        os.path.join(WIND_HISTORICAL_DIR, f)
        for f in os.listdir(WIND_HISTORICAL_DIR)
        if f.endswith(".tif")
    ]

    # Extract timestamps from filenames and sort
    def get_timestamp(file_path):
        match = re.search(r'_(\d{10})_', os.path.basename(file_path))
        if match:
            return pd.to_datetime(match.group(1), format="%Y%m%d%H")
        return pd.Timestamp.max

    file_list = sorted(file_list, key=get_timestamp)
    
    
    logging.info(f"Found {len(file_list)} TIFF files")

    all_dataarrays = []
    for idx, file_path in enumerate(file_list, start=1):
        if idx % 50 == 0:
            logging.info(f"Processing: {idx}/{len(file_list)}")
        da = extract_historical_wind_speed_one_file(file_path)
        all_dataarrays.append(da)

    # Concatenate without sorting since files are already in chronological order
    wind_obs_all = xr.concat(all_dataarrays, dim="time")
    
    # Clear the list to free memory immediately after concat
    all_dataarrays = None

    if save_to_file:
        # Compute valid mask on chunked data to avoid loading full array
        # This computes which lat/lon cells have at least one valid (non-NaN) value
        valid_mask = wind_obs_all.notnull().any(dim="time")
        if hasattr(valid_mask.data, 'compute'):
            valid_mask = valid_mask.compute()
        
        # Use isel with boolean indexing on the computed mask to avoid memory explosion
        # Convert boolean mask to indices for memory-efficient selection
        lat_valid = valid_mask.any(dim="lon")
        lon_valid = valid_mask.any(dim="lat")
        
        if hasattr(lat_valid.data, 'compute'):
            lat_valid = lat_valid.compute()
        if hasattr(lon_valid.data, 'compute'):
            lon_valid = lon_valid.compute()
        
        lat_indices = np.where(lat_valid.values)[0]
        lon_indices = np.where(lon_valid.values)[0]
        
        logging.info(f"Selecting {len(lat_indices)} valid latitudes and {len(lon_indices)} valid longitudes")
        
        # Use isel with indices instead of where to avoid memory issues
        wind_obs_trimmed = wind_obs_all.isel(lat=lat_indices, lon=lon_indices)
        
        # Keep dtype as-is; encoding handles conversion to float32 during write
        # This avoids loading full array into memory for type conversion

        # Remove _FillValue from attrs to avoid conflict with encoding
        if "_FillValue" in wind_obs_trimmed.attrs:
            del wind_obs_trimmed.attrs["_FillValue"]

        os.makedirs(os.path.dirname(WIND_OUTPUT_FILE), exist_ok=True)

        encoding = {
            "historical_wind_speed": {
                "zlib": True,
                "complevel": 5,
                "dtype": "float32",
                "_FillValue": -9999.0,
            }
        }

        # Build Dataset so we can attach CF grid mapping (spatial_ref)
        ds_out = wind_obs_trimmed.to_dataset(name="historical_wind_speed")

        # Coordinate metadata for CF compliance
        if "lat" in ds_out.coords:
            ds_out["lat"].attrs.setdefault("standard_name", "latitude")
            ds_out["lat"].attrs.setdefault("long_name", "latitude")
            ds_out["lat"].attrs.setdefault("units", "degrees_north")
        if "lon" in ds_out.coords:
            ds_out["lon"].attrs.setdefault("standard_name", "longitude")
            ds_out["lon"].attrs.setdefault("long_name", "longitude")
            ds_out["lon"].attrs.setdefault("units", "degrees_east")

        # CF grid mapping for geographic CRS (EPSG:4326)
        crs_wkt = None
        try:
            if hasattr(wind_obs_trimmed.rio, "crs") and wind_obs_trimmed.rio.crs:
                crs_wkt = wind_obs_trimmed.rio.crs.to_wkt()
        except Exception:
            pass

        spatial_attrs = {
            "grid_mapping_name": "latitude_longitude",
            "epsg_code": "EPSG:4326",
            "semi_major_axis": 6378137.0,
            "inverse_flattening": 298.257223563,
            "longitude_of_prime_meridian": 0.0,
            "spatial_ref": "EPSG:4326",
        }
        if crs_wkt:
            spatial_attrs["crs_wkt"] = crs_wkt

        ds_out["spatial_ref"] = xr.DataArray(0, attrs=spatial_attrs)
        ds_out["historical_wind_speed"].attrs["grid_mapping"] = "spatial_ref"

        with ProgressBar():
            ds_out.to_netcdf(
                WIND_OUTPUT_FILE,
                engine="netcdf4",
                encoding=encoding,
            )

    return wind_obs_all


def main():
    extract_historical_wind_data(save_to_file=True)


if __name__ == "__main__":
    main()
