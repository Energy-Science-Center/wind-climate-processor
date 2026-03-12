import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
import logging
import rioxarray as rxr
from pathlib import Path
import logging
import numpy as np
from dask.distributed import Client
import numpy as np
import multiprocessing as mp
from dask import compute
from rasterio.enums import Resampling

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')


FILE_DIR_DOWNSCALED_WIND_SPEED = "data/1_inputs/climate_wind/downscaled_data"
FILE_NAME = "2050_rcp26_final.nc"

OUT_DIR = "data/4_plots/coarse_wind_speed"

TARGET_CRS = 'EPSG:4257'

YEAR_MAP = {
    "rcp26": {2030: 2030, 2039: 2040, 2050: 2050},
    "rcp85": {2030: 2030, 2042: 2040, 2048: 2050},
}

FILE_PATH_HISTORICAL_WIND_SPEED = "data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution/WindTopo_windspeed_100m_res5x.nc"


def apply_historical_wind_mask(da):
    """Load Historic Wind Zones.
    Load the first time step of the historical wind speed data to get the lat/lon grid. 
    create a valid mask, where the wind zones map is not null, and greater than zero.
    Select from the dataarray only the vailid points. Then return the dataarray with only lat and lon in the valid dataset."""
    # load historical data and take first timestep
    ds_mask = xr.open_dataset(FILE_PATH_HISTORICAL_WIND_SPEED)
    logging.info(
        f"HIST full size  → sizes={ds_mask.sizes}, "
        f"nbytes≈{ds_mask.nbytes / 1e9:.2f} GB"
    )
    hist = ds_mask["historical_wind_speed"].isel(time=0, drop=True)


    # build a boolean mask of valid values
    valid = (~hist.isnull()) & (hist > 0)

    # align mask to target grid (nearest-neighbor) and apply
    mask_on_da = valid.reindex_like(da.isel(time=0, drop=True), method="nearest")
    ds_mask.close()

    # mask invalid regions to NaN
    da_masked = da.where(mask_on_da, drop=False)
    
    logging.info(
        f"Mask coverage  → valid points: {mask_on_da.sum().item()} / {mask_on_da.size}"
    )
    
    return da_masked



def prepare_wind_stats_resample_mask_and_export(file_name):
    """
    Steps:
    1) choose available year from file_name (YYYY prefix)
    2) select that year from dataset
    3) select only valid pixels according to wind zones map
    4) compute per-(lat,lon) mean/min/max/std over time and store as Dataset vars
    5) compute global mean/min/max/mean of std over cropped data
    6) write annual mean GeoTIFF of cropped data for mean and min map
    7) write CSV with stats
    """
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)

    file_path = Path(FILE_DIR_DOWNSCALED_WIND_SPEED, file_name)
    year = int(str(file_name)[:4])

    logging.info(f"Loading dataset: {file_path}")
    ds_in = xr.open_dataset(file_path).chunk({"time": -1, "lat": 200, "lon": 200})
    wind_var = list(ds_in.data_vars)[0]  # auto-detect variable name
    da_year = ds_in[wind_var].sel(time=str(year))
    
    logging.info(
        f"BEFORE crop → shape={da_year.shape}, "
        f"sizes={da_year.sizes}, "
        f"nbytes≈{da_year.nbytes / 1e9:.2f} GB"
    )

    # (1) ensure the year actually exists (avoid silent empty selections)
    if da_year.sizes.get("time", 0) == 0:
        raise ValueError(f"No data found for year={year} in file {file_name}")
    
    da_crop = apply_historical_wind_mask(da_year)
    logging.info(
        f"AFTER crop  → shape={da_crop.shape}, "
        f"sizes={da_crop.sizes}, "
        f"nbytes≈{da_crop.nbytes / 1e9:.2f} GB"
    )


    logging.info("cropped data")



    # (2) per-pixel stats over time (lazy)
    mean_map = da_crop.mean("time", skipna=True)

    min_map  = da_crop.min("time",  skipna=True)
    max_map  = da_crop.max("time",  skipna=True)
    stad_map = da_crop.std("time", skipna=True)
    logging.info("mean, min, max dask maps computed")

    # Compute together (single scheduler run; avoids triple overhead)
    mean_map, min_map, max_map, stad_map = compute(mean_map, min_map, max_map, stad_map)


    ds_stats = xr.Dataset({"mean": mean_map, "min": min_map, "max": max_map, "std": stad_map})


    # (5) global stats over cropped (fine grid => duplicates count more)
    mean_all = ds_stats["mean"].mean(("lat", "lon"), skipna=True).item()
    min_all  = ds_stats["min"].min(("lat", "lon"), skipna=True).item()
    max_all  = ds_stats["max"].max(("lat", "lon"), skipna=True).item()
    std_all  = ds_stats["std"].mean(("lat", "lon"), skipna=True).item()
    logging.info("mean, min, max all calculated")


    # (7) CSV
    df = pd.DataFrame([{
        "file": str(file_name),
        "year": year,
        "mean": mean_all,
        "min":  min_all,
        "max":  max_all,
        "std":  std_all,
    }])

    csv_file = Path(OUT_DIR, f"wind_speed_stats_{year}_{Path(file_name).stem}.csv")
    df.to_csv(csv_file, index=False)
    logging.info(f"Saved CSV: {csv_file}")

    # (6) GeoTIFF of cropped annual mean
    mean_tif = (
        mean_map
        .rename({"lat": "y", "lon": "x"})
        .rio.set_spatial_dims(x_dim="x", y_dim="y")
        .rio.write_crs(mean_map.rio.crs or TARGET_CRS)
    )

    min_tif = (
        min_map
        .rename({"lat": "y", "lon": "x"})
        .rio.set_spatial_dims(x_dim="x", y_dim="y")
        .rio.write_crs(min_map.rio.crs or TARGET_CRS)
    )

    tif_file = Path(OUT_DIR, f"wind_speed_min_cropped_{year}_{Path(file_name).stem}.tif")
    min_tif.rio.to_raster(tif_file)
    tif_file = Path(OUT_DIR, f"wind_speed_mean_cropped_{year}_{Path(file_name).stem}.tif")
    mean_tif.rio.to_raster(tif_file)
    logging.info(f"Saved GeoTIFF: {tif_file}")

    return mean_map, df






if __name__ == "__main__":
    mp.freeze_support()
    client = Client(processes=False, threads_per_worker=16, memory_limit="200GB")
    print(client)

    prepare_wind_stats_resample_mask_and_export(FILE_NAME)
