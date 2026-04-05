import pandas as pd
import xarray as xr
import logging
import rioxarray as rxr
from pathlib import Path
from dask.distributed import Client
import multiprocessing as mp
from dask import compute

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

FILE_PATH_FINE_CAPACITY_FACTOR = "data/1_inputs/climate_wind/capacity_factor_1h_250m"
FILE_PATH_HISTORICAL_WIND_SPEED = "data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution/WindTopo_windspeed_100m_res5x.nc"


OUT_DIR = "data/4_plots/coarse_wind_speed"
#RCPS = ['rcp26', 'rcp85']
RCPS = ['rcp26']  # TESTING
TARGET_CRS = 'EPSG:4257'

YEAR_MAP = {
    "rcp26": {2030: 2030, 2039: 2040, 2050: 2050},
    "rcp85": {2030: 2030, 2042: 2040, 2048: 2050},
}

    
def load_fine_capacity_factor(rcp):
    nc_path = Path(FILE_PATH_FINE_CAPACITY_FACTOR) / f"wind_power_{rcp}.nc"
    zarr_path = Path(FILE_PATH_FINE_CAPACITY_FACTOR) / f"wind_power_{rcp}.zarr"
    if nc_path.exists():
        return xr.open_dataset(str(nc_path))
    return xr.open_zarr(str(zarr_path))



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

def prepare_wind_stats_resample_mask_and_export(rcp):
    """
    Steps:
    1) choose available year from file_name (YYYY prefix)
    2) compute per-(lat,lon) mean/min/max over time and store as Dataset vars
    3) upsample to mask resolution (nearest -> duplicates count more)
    4) mask invalid pixels
    5) compute global mean/min/max over cropped data
    6) write annual mean GeoTIFF of cropped data
    7) write CSV with stats
    """
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)


    logging.info(f"Loading dataset:")
    ds = load_fine_capacity_factor(rcp)
    print(ds)
    years = list(YEAR_MAP[rcp].keys())

    # 1–2) select only required years
    ds_sel = ds.sel(time=ds["time"].dt.year.isin(years))
    
    ds_crop = apply_historical_wind_mask(ds_sel["E-92_2350"])
    logging.info(f"Cropped fine wind speed data.")

    # 



    rows = []
    for year in years:
        da_year = ds_crop.sel(time=str(year))
        logging.info(
            f"BEFORE crop → shape={da_year.shape}, "
            f"sizes={da_year.sizes}, "
            f"nbytes≈{da_year.nbytes / 1e9:.2f} GB"
        )

        # (1) ensure the year actually exists (avoid silent empty selections)
        if da_year.sizes.get("time", 0) == 0:
            raise ValueError(f"No data found for year={year} in file")
        


        logging.info("cropped data")



        # (2) per-pixel stats over time (lazy)
        mean_map = da_year.mean("time", skipna=True)
        min_map  = da_year.min("time",  skipna=True)
        max_map  = da_year.max("time",  skipna=True)
        std_map = da_year.std("time", skipna=True)
        logging.info("mean, min, max dask maps computed")

        # Compute together (single scheduler run; avoids triple overhead)
        mean_map, min_map, max_map, std_map = compute(mean_map, min_map, max_map, std_map)


        ds_stats = xr.Dataset({"mean": mean_map, "min": min_map, "max": max_map, "std": std_map})



        # (5) global stats over cropped (fine grid => duplicates count more)
        mean_all = ds_stats["mean"].mean(("lat", "lon"), skipna=True).item()
        min_all  = ds_stats["min"].min(("lat", "lon"), skipna=True).item()
        max_all  = ds_stats["max"].max(("lat", "lon"), skipna=True).item()
        std_all = ds_stats["std"].mean(("lat", "lon"), skipna=True).item()
        logging.info("mean, min, max all calculated")

        rows.append({
            "rcp": rcp,
            "year": year,
            "mean": mean_all,
            "min":  min_all,
            "max":  max_all,
            "mean of std": std_all,})
        
        tif_file = f"{OUT_DIR}/capacity_factor_annual_mean_{year}.tif"

        logging.info(f"Saved annual mean TIF for year {year} to {tif_file}")

        # (6) GeoTIFF of cropped annual mean
        mean_tif = (
            mean_map
            .rename({"lat": "y", "lon": "x"})
            .rio.set_spatial_dims(x_dim="x", y_dim="y")
            .rio.write_crs(mean_map.rio.crs or TARGET_CRS)
        )

        tif_file = Path(OUT_DIR, f"capacity_factor_mean_{year}_{rcp}.tif")
        mean_tif.rio.to_raster(tif_file)
        logging.info(f"Saved GeoTIFF: {tif_file}")

    # (7) CSV
    df = pd.DataFrame(rows)

    csv_file = Path(OUT_DIR, f"wind_stats_capacity_factor_mean_{rcp}.csv")
    df.to_csv(csv_file, index=False)
    logging.info(f"Saved CSV: {csv_file}")

    return 




if __name__ == "__main__":
    mp.freeze_support()
    client = Client(
        processes=True,
        n_workers=8,
        threads_per_worker=4,
        memory_limit="50GB"
    )
    print(client)
    for rcp in RCPS:
        prepare_wind_stats_resample_mask_and_export(rcp)
        # compute_spatiotemporal_std_and_export(FILE_NAME)
