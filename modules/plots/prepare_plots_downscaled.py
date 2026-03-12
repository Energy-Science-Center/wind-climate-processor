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

FILE_PATH_WIND_ZONES_CURRENT = "H:/repos/s2z_BIO2NexusE/data/3_final_files/wind/mask_biodiversity/final_mask_legal_lakes/CH3Div_pa_current_adjusted_wind_mask.tif"
FILE_DIR_DOWNSCALED_WIND_SPEED = "data/1_inputs/climate_wind/downscaled_data"
FILE_NAME = "2050_rcp26_final.nc"

OUT_DIR = "data/4_plots/coarse_wind_speed"

TARGET_CRS = 'EPSG:4257'

YEAR_MAP = {
    "rcp26": {2030: 2030, 2039: 2040, 2050: 2050},
    "rcp85": {2030: 2030, 2042: 2040, 2048: 2050},
}
# def build_coarse_mask_like_data(file_name):
#     file_path = Path(FILE_DIR_DOWNSCALED_WIND_SPEED, file_name)

#     # open data (only grid needed)
#     ds = xr.open_dataset(file_path)
#     da = ds[list(ds.data_vars)[0]].isel(time=0)

#     # open fine mask
#     mask = rxr.open_rasterio(FILE_PATH_WIND_ZONES_CURRENT).squeeze(drop=True)

#     # ensure CRS on both
#     if mask.rio.crs is None:
#         mask = mask.rio.write_crs(TARGET_CRS)

#     da = da.rename({"lat": "y", "lon": "x"}).rio.set_spatial_dims(x_dim="x", y_dim="y")
#     if da.rio.crs is None:
#         da = da.rio.write_crs(TARGET_CRS)

#     # --- CASE 1: CRS identical → NO reprojection ---
#     if mask.rio.crs.to_string() == da.rio.crs.to_string():

#         mask_xy = mask.rename({"y": "y", "x": "x"})

#         # grid-aligned sampling (safe AFTER CRS match)
#         mask_coarse = mask_xy.interp_like(da, method="nearest")

#     # --- CASE 2: CRS different → reprojection needed ---
#     else:
#         mask_xy = mask.rio.set_spatial_dims(x_dim="x", y_dim="y")
#         mask_coarse = mask_xy.rio.reproject_match(
#             da,
#             resampling=Resampling.nearest,
#         )

#     # back to lat/lon
#     mask_coarse = mask_coarse.rename({"y": "lat", "x": "lon"})

#     # validity definition (exactly yours)
#     valid_mask = (
#         (~mask_coarse.isnull()) &
#         (mask_coarse > -900) &
#         (mask_coarse != 0)
#     )

#     out = Path(OUT_DIR, "mask_coarse.nc")
#     valid_mask.astype("bool").to_netcdf(out)

#     print(f"Saved coarse mask to {out}")
    

def build_coarse_mask_like_data(file_name):
    file_path = Path(FILE_DIR_DOWNSCALED_WIND_SPEED, file_name)

    # --- open coarse data grid (spatial grid only) ---
    ds = xr.open_dataset(file_path)
    da = ds[list(ds.data_vars)[0]].isel(time=0)

    da_xy = (
        da
        .rename({"lat": "y", "lon": "x"})
        .rio.set_spatial_dims(x_dim="x", y_dim="y")
    )
    if da_xy.rio.crs is None:
        da_xy = da_xy.rio.write_crs(TARGET_CRS)

    # --- open fine mask ---
    mask = rxr.open_rasterio(FILE_PATH_WIND_ZONES_CURRENT).squeeze(drop=True)

    if mask.rio.crs is None:
        mask = mask.rio.write_crs(TARGET_CRS)

    # --- align mask to coarse grid ---
    if mask.rio.crs.to_string() == da_xy.rio.crs.to_string():
        # CRS identical → grid alignment only
        mask_coarse = mask.interp_like(da_xy, method="nearest")
    else:
        # CRS different → true reprojection
        mask_coarse = mask.rio.reproject_match(
            da_xy,
            resampling=Resampling.nearest,
        )

    # --- validity definition (exactly yours) ---
    valid_mask = (
        (~mask_coarse.isnull()) &
        (mask_coarse > -900) &
        (mask_coarse != 0)
    ).fillna(False)

    # --- save NetCDF (boolean) ---
    out_nc = Path(OUT_DIR, "mask_coarse.nc")
    valid_mask.rename({"y": "lat", "x": "lon"}).to_netcdf(out_nc)

    # --- save GeoTIFF (1 = valid, 0 = invalid) ---
    mask_tif = (
        valid_mask
        .fillna(False)
        .astype("uint8")   # 1 = valid, 0 = invalid
        .rename({"y": "y", "x": "x"})
        .rio.set_spatial_dims(x_dim="x", y_dim="y")
        .rio.write_crs(da_xy.rio.crs)
        .rio.write_nodata(0)
    )

    out_tif = Path(OUT_DIR, "mask_coarse.tif")
    mask_tif.rio.to_raster(out_tif)

    print(f"Saved coarse mask NetCDF: {out_nc}")
    print(f"Saved coarse mask GeoTIFF: {out_tif}")




def crop_to_wind_zones_map(da):
    mask = rxr.open_rasterio(FILE_PATH_WIND_ZONES_CURRENT).squeeze(drop=True)

    if mask.rio.crs is None:
        mask = mask.rio.write_crs(TARGET_CRS)
    if mask.rio.crs.to_string() != TARGET_CRS:
        mask = mask.rio.reproject(TARGET_CRS)

    mask = mask.rename({"y": "lat", "x": "lon"})

    mask_coarse = mask.interp(
        lat=da["lat"],
        lon=da["lon"],
        method="nearest",
    )

    valid = (
        (~mask_coarse.isnull()) &
        (mask_coarse > -900) &
        (mask_coarse != 0)
    )

    return da.where(valid)

def crop_to_wind_zones_map_fast(da):
    valid_mask = xr.open_dataarray(Path(OUT_DIR, "mask_coarse.nc"))
    return da.where(valid_mask)

def crop_with_mask_tif(da):
    """
    Crop DataArray using a GeoTIFF mask that is already on the SAME grid.
    Mask must be 1 (valid) / 0 (invalid).
    """

    # open mask
    mask_tif = Path(OUT_DIR, "mask_coarse.tif")
    mask = rxr.open_rasterio(mask_tif).squeeze(drop=True)

    # rename mask dims to match data
    mask = mask.rename({"y": "lat", "x": "lon"})


    # apply mask (broadcasts over time automatically)
    da_masked = da.where(mask == 1)

    return da_masked


def prepare_wind_stats_resample_mask_and_export(file_name):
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
    
    da_crop = crop_with_mask_tif(da_year)
    logging.info(
        f"AFTER crop  → shape={da_crop.shape}, "
        f"sizes={da_crop.sizes}, "
        f"nbytes≈{da_crop.nbytes / 1e9:.2f} GB"
    )
    # valid_after_crop = da_crop.isel(time=0).notnull()
    # valid_tif = (
    #     valid_after_crop
    #     .astype("uint8")          # 1 = valid, 0 = invalid
    #     .rename({"lat": "y", "lon": "x"})
    #     .rio.set_spatial_dims(x_dim="x", y_dim="y")
    #     .rio.write_crs(da_crop.rio.crs or TARGET_CRS)
    #     .rio.write_nodata(0)
    # )

    # out_tif = Path(OUT_DIR, f"valid_mask_after_crop_{year}.tif")
    # valid_tif.rio.to_raster(out_tif)


    logging.info("cropped data")



    # (2) per-pixel stats over time (lazy)
    mean_map = da_crop.mean("time", skipna=True)

    min_map  = da_year.min("time",  skipna=True)
    max_map  = da_year.max("time",  skipna=True)
    logging.info("mean, min, max dask maps computed")

    # Compute together (single scheduler run; avoids triple overhead)
    mean_map, min_map, max_map = compute(mean_map, min_map, max_map)


    ds_stats = xr.Dataset({"mean": mean_map, "min": min_map, "max": max_map})



    # (5) global stats over cropped (fine grid => duplicates count more)
    mean_all = ds_stats["mean"].mean(("lat", "lon"), skipna=True).item()
    min_all  = ds_stats["min"].min(("lat", "lon"), skipna=True).item()
    max_all  = ds_stats["max"].max(("lat", "lon"), skipna=True).item()
    logging.info("mean, min, max all calculated")


    # (7) CSV
    df = pd.DataFrame([{
        "file": str(file_name),
        "year": year,
        "mean": mean_all,
        "min":  min_all,
        "max":  max_all,
        # "n_valid_pixels": n_valid,
    }])

    csv_file = Path(OUT_DIR, f"wind_speed_stats_{year}_{Path(file_name).stem}.csv")
    df.to_csv(csv_file, index=False)
    logging.info(f"Saved CSV: {csv_file}")

    # # (6) GeoTIFF of cropped annual mean
    # mean_tif = (
    #     mean_map
    #     .rename({"lat": "y", "lon": "x"})
    #     .rio.set_spatial_dims(x_dim="x", y_dim="y")
    #     .rio.write_crs(mean_map.rio.crs or TARGET_CRS)
    # )

    # tif_file = Path(OUT_DIR, f"wind_speed_mean_cropped_{year}_{Path(file_name).stem}.tif")
    # mean_tif.rio.to_raster(tif_file)
    # logging.info(f"Saved GeoTIFF: {tif_file}")

    return mean_map, df

def compute_spatiotemporal_std_and_export(
        file_name,
    mask_path=FILE_PATH_WIND_ZONES_CURRENT,
):
    """
    Memory-safe spatiotemporal std:
    - NO 3D resampling
    - mathematically exact
    """

    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)


    out_csv = Path(
        OUT_DIR, f"downscaled_wind_speed_spatiotemporal_std_{file_name}.csv"
    )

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
    
    da_crop = crop_with_mask_tif(da_year)
    logging.info(
        f"AFTER crop  → shape={da_crop.shape}, "
        f"sizes={da_crop.sizes}, "
        f"nbytes≈{da_crop.nbytes / 1e9:.2f} GB"
    )


    logging.info("cropped data")
    std = da_crop.std(   
        dim=("time", "lat", "lon"),
        skipna=True,
    )



    # # ---- SAFE TWO-PASS STD ----
    # mean = da_masked.mean(
    #     dim=("time", "lat", "lon"),
    #     skipna=True,
    # )

    # mean_sq = (da_masked ** 2).mean(
    #     dim=("time", "lat", "lon"),
    #     skipna=True,
    # )

    # mean, mean_sq = compute(mean, mean_sq)

    # std_val = np.sqrt(mean_sq.item() - mean.item() ** 2)
    rows = []
    rows.append({
        "year": year,
        "std": float(std),
    })

    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False)

    return df


def min_of_dataset(file_name):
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
    
    da_crop = crop_with_mask_tif(da_year)
    logging.info(
        f"AFTER crop  → shape={da_crop.shape}, "
        f"sizes={da_crop.sizes}, "
        f"nbytes≈{da_crop.nbytes / 1e9:.2f} GB"
    )


    logging.info("cropped data")



    # (2) per-pixel stats over time (lazy)

    min_map  = da_year.min("time",  skipna=True).compute()
    logging.info("mean, min, max dask maps computed")

    # (6) GeoTIFF of cropped annual mean
    mean_tif = (
        min_map
        .rename({"lat": "y", "lon": "x"})
        .rio.set_spatial_dims(x_dim="x", y_dim="y")
        .rio.write_crs(min_map.rio.crs or TARGET_CRS)
    )

    tif_file = Path(OUT_DIR, f"wind_speed_mean_cropped_{Path(file_name).stem}.tif")
    mean_tif.rio.to_raster(tif_file)
    logging.info(f"Saved GeoTIFF: {tif_file}")


if __name__ == "__main__":
    mp.freeze_support()
    client = Client(processes=False, threads_per_worker=16, memory_limit="200GB")
    print(client)
    #build_coarse_mask_like_data(FILE_NAME)
    min_of_dataset(FILE_NAME)
    # prepare_wind_stats_resample_mask_and_export(FILE_NAME)
    # compute_spatiotemporal_std_and_export(FILE_NAME)
