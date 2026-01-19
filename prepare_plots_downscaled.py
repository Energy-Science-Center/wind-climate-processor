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

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

FILE_PATH_WIND_ZONES_CURRENT = "H:/repos/s2z_BIO2NexusE/data/3_final_files/wind/mask_biodiversity/final_mask_legal_lakes/CH3Div_pa_current_adjusted_wind_mask.tif"
FILE_DIR_DOWNSCALED_WIND_SPEED = "data/2_intermediate_files/wind/downscaled_wind_speed"
FILE_NAME = "2039_rcp26_final.nc"

OUT_DIR = "data/4_plots/coarse_wind_speed"

TARGET_CRS = 'EPSG:4257'

YEAR_MAP = {
    "rcp26": {2030: 2030, 2039: 2040, 2050: 2050},
    "rcp85": {2030: 2030, 2042: 2040, 2048: 2050},
}


def resample_and_crop_to_wind_zones_coarse_map(da):
    mask = rxr.open_rasterio(FILE_PATH_WIND_ZONES_CURRENT).squeeze(drop=True)

    if mask.rio.crs is None:
        mask = mask.rio.write_crs(TARGET_CRS)
    if mask.rio.crs.to_string() != TARGET_CRS:
        mask = mask.rio.reproject(TARGET_CRS)

    mask = mask.rename({"y": "lat", "x": "lon"})

    valid_mask = (
        (~mask.isnull()) &
        (mask > -900) &
        (mask != 0)
    )

    # resample to same resolution as mask
    da_resample = da.resample(lat=target_lat, lon= target_lon).nearest()


    return da_resample.where(valid_mask)


def prepare_and_plot_historical_wind_speed(file_name):
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)
    file_path = Path(FILE_DIR_DOWNSCALED_WIND_SPEED, file_name)
    logging.info("Loading historical wind speed data...")
    year = int(file_name[:4])

    ds = xr.open_dataset(file_path).chunk(
        {
            "time": -1,   # single pass over time
            "lat": 200,
            "lon": 200,
        }
    )

    logging.info(f"Dataset loaded: {ds}")

    wind_var = list(ds.data_vars)[0]  # auto-detect variable name

    da_year = ds[wind_var].sel(time=str(year))

    # new x-array dataset with lat, lon and different variables, variables are "mean", "max", "min"
    ds = ...

    # resample and crop dataset
    ds_croped = resample_and_crop_to_wind_zones_coarse_map(ds)

    mean_all = ds_croped["mean"].mean(("lat", "lon"), skipna=True).item()
    min_all  = ds_croped["min"].min(("lat", "lon"), skipna=True).item()
    max_all  = ds_croped["max"].max(("lat", "lon"), skipna=True).item()

    # ---- CSV ----
    df_annual = pd.DataFrame(
        [{
            "year": year,
            "mean": mean_all,
            "min":  min_all,
            "max":  max_all,
        }]
    )

    csv_file = f"{OUT_DIR}/historical_wind_speed_annual_summary.csv"
    df_annual.to_csv(csv_file, index=False)
    logging.info(f"Saved CSV: {csv_file}")

    # ---- GeoTIFF ----
    annual_da = (
        ds_croped["mean"]
        .expand_dims(year=[year])
        .rename({"lat": "y", "lon": "x"})
        .rio.set_spatial_dims(x_dim="x", y_dim="y")
        .rio.write_crs(ds.rio.crs or TARGET_CRS)
    )

    tif_file = f"{OUT_DIR}/historical_wind_speed_annual_mean_{year}.tif"
    annual_da.sel(year=year).rio.to_raster(tif_file)
    logging.info(f"Saved GeoTIFF: {tif_file}")




if __name__ == "__main__":
    mp.freeze_support()
    client = Client(processes=False, threads_per_worker=16)
    print(client)
    prepare_and_plot_historical_wind_speed()
