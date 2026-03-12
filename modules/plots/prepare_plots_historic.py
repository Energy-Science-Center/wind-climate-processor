import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
import logging
import rioxarray as rxr
from pathlib import Path
import logging
import pickle
import numpy as np
from dask.distributed import Client
import numpy as np
import multiprocessing as mp
from dask import compute


# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

FILE_PATH_WIND_ZONES_CURRENT = "H:/repos/s2z_BIO2NexusE/data/3_final_files/wind/mask_biodiversity/final_mask_legal_lakes/CH3Div_pa_current_adjusted_wind_mask.tif"
FILE_PATH_HISTORICAL_WIND_SPEED = "data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution/WindTopo_windspeed_100m_res5x.nc"

OUT_DIR = "data/4_plots/coarse_wind_speed"

TARGET_CRS = 'EPSG:4257'

def prepare_and_plot_historical_wind_speed():
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)
    logging.info("Loading historical wind speed data...")
    #ds = xr.open_dataset(FILE_PATH_HISTORICAL_WIND_SPEED)

    ds = xr.open_dataset(FILE_PATH_HISTORICAL_WIND_SPEED)
    # add chunks for dask
    ds = ds.chunk({
        "time": -1,      # one chunk → one pass over time
        "lat": 200,
        "lon": 200
    })

    logging.info("Loaded historical wind speed data.")
    

    # print out the chunks info
    logging.info(f"Dataset: {ds}")

    years = [2016]

    # select years
    ds_sel = ds.sel(time=ds["time"].dt.year.isin(years))

    annual_rows = []
    annual_means_list = []

    for y in years:
        ds_year = ds_sel["historical_wind_speed"].sel(time=str(y))

       # 1) reduce time first (small result)
        annual_mean_map = ds_year.mean(dim="time", skipna=True)   # (lat, lon)
        annual_min_map  = ds_year.min(dim="time", skipna=True)
        annual_max_map  = ds_year.max(dim="time", skipna=True)
        logging.info(f"annual_mean_map: {annual_mean_map}")
        # annual_mean = annual_mean_map.compute()
        # annual_min = annual_min_map.compute()
        # annual_max = annual_max_map.compute()
        annual_mean, annual_min, annual_max = compute(
            annual_mean_map,
            annual_min_map,
            annual_max_map,
        )
        logging.info(f"computed annual mean/min/max maps: {annual_mean}")

        mean_all_map = annual_mean.mean(dim=("lat", "lon"), skipna=True)
        min_all_map = annual_min.min(dim=("lat", "lon"), skipna=True)
        max_all_map = annual_max.max(dim=("lat", "lon"), skipna=True)


        logging.info(f"mean all_map: {mean_all_map}")


        mean_all = mean_all_map.compute().item()
        min_all = min_all_map.compute().item()
        max_all = max_all_map.compute().item()
        logging.info(f"mean_all: {mean_all}")



        annual_rows.append({
            "year": y,
            "mean": float(mean_all),
            "min":  float(min_all),
            "max":  float(max_all),
        })

        annual_means_list.append(annual_mean_map)



    # ---- CSV with annual overview ----
    df_annual = pd.DataFrame(annual_rows)
    csv_file = f"{OUT_DIR}/historical_wind_speed_annual_summary.csv"
    df_annual.to_csv(csv_file, index=False)
    logging.info(f"Saved annual summary CSV to {csv_file}")

    # ---- GeoTIFF with annual spatial means ----
    annual_da = xr.concat(annual_means_list, dim="year")
    annual_da = annual_da.assign_coords(year=years)
    annual_da.name = "annual_wind_speed"

    annual_da = annual_da.rename({"lat": "y", "lon": "x"})
    annual_da = annual_da.rio.set_spatial_dims(x_dim="x", y_dim="y")
    crs = ds_sel.rio.crs if ds_sel.rio.crs is not None else TARGET_CRS
    annual_da = annual_da.rio.write_crs(crs)

    for y in years:
        tif_file = f"{OUT_DIR}/historical_wind_speed_annual_mean_{y}.tif"
        annual_da.sel(year=y).rio.to_raster(tif_file)
        logging.info(f"Saved annual mean TIF for year {y} to {tif_file}")

def compute_historical_spatiotemporal_std_safe(
    years,
    out_csv=None,
):
    """
    Memory-safe spatiotemporal std for historical data.
    Computes std over (time, lat, lon) per year and writes CSV.
    """

    if out_csv is None:
        out_csv = Path(
            OUT_DIR, "historical_wind_speed_spatiotemporal_std.csv"
        )

    ds = xr.open_dataset(FILE_PATH_HISTORICAL_WIND_SPEED).chunk({
        "time": 720,
        "lat": 100,
        "lon": 100,
    })

    da = ds["historical_wind_speed"]

    # --- load mask once ---
    mask = rxr.open_rasterio(FILE_PATH_WIND_ZONES_CURRENT).squeeze(drop=True)
    mask = mask.rename({"y": "lat", "x": "lon"})

    rows = []

    for y in years:
        da_year = da.sel(time=str(y))

        # interpolate mask to data grid
        mask_coarse = mask.interp(
            lat=da_year["lat"],
            lon=da_year["lon"],
            method="nearest",
        )

        valid_mask = (
            (~mask_coarse.isnull()) &
            (mask_coarse > -900) &
            (mask_coarse != 0)
        )

        da_masked = da_year.where(valid_mask)

        # ---- SAFE TWO-PASS STD ----
        mean = da_masked.mean(
            dim=("time", "lat", "lon"),
            skipna=True,
        )

        mean_sq = (da_masked ** 2).mean(
            dim=("time", "lat", "lon"),
            skipna=True,
        )

        mean, mean_sq = compute(mean, mean_sq)

        std_val = np.sqrt(mean_sq.item() - mean.item() ** 2)

        rows.append({
            "year": y,
            "std": float(std_val),
        })

    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False)

    return df


if __name__ == "__main__":
    mp.freeze_support()
    client = Client(processes=False, threads_per_worker=16)
    print(client)
    # prepare_and_plot_historical_wind_speed()
    compute_historical_spatiotemporal_std_safe([2016])


