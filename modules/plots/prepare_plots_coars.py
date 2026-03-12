import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
import logging
import rioxarray as rxr
from pathlib import Path
import logging
from rasterio.enums import Resampling
from dask import compute
import multiprocessing as mp
from dask.distributed import Client
import numpy as np
# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

FILE_PATH_COARSE_WIND_SPEED = "data/1_inputs/climate_wind/wind_speed_3h_11km"
FILE_PATH_WIND_ZONES_CURRENT = "H:/repos/s2z_BIO2NexusE/data/3_final_files/wind/mask_biodiversity/final_mask_legal_lakes/CH3Div_pa_current_adjusted_wind_mask.tif"

OUT_DIR = "data/4_plots/coarse_wind_speed"

#RCPS = ['rcp26', 'rcp85']
RCPS = ['rcp26']  # TESTING
TARGET_CRS = 'EPSG:4257'

YEAR_MAP = {
    "rcp26": {2030: 2030, 2039: 2040, 2050: 2050},
    "rcp85": {2030: 2030, 2042: 2040, 2048: 2050},
}








def load_coarse_wind_speed_data(rcp):
    file_path = (
        f"{FILE_PATH_COARSE_WIND_SPEED}/"
        f"wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_{rcp}_v2.nc"
    )
    return xr.open_dataset(file_path)



def resample_and_crop_to_wind_zones_mask(ds_stats, mask_path=FILE_PATH_WIND_ZONES_CURRENT):
    """
    Inputs
    - ds_stats: xr.Dataset with dims (lat, lon) and variables: mean, min, max
               Must have a CRS set or be assumed TARGET_CRS.
    Output
    - xr.Dataset on mask grid (lat, lon), masked to valid_mask.
    """
    mask = rxr.open_rasterio(mask_path).squeeze(drop=True)

    # Ensure mask CRS
    if mask.rio.crs is None:
        mask = mask.rio.write_crs(TARGET_CRS)
    if mask.rio.crs.to_string() != TARGET_CRS:
        mask = mask.rio.reproject(TARGET_CRS)

    # Convert mask dims to lat/lon for your pipeline
    mask = mask.rename({"y": "lat", "x": "lon"})

    # Define valid mask pixels
    valid_mask = (~mask.isnull()) & (mask > -900) & (mask != 0)

    # Ensure ds_stats has CRS and spatial dims for rio operations
    if ds_stats.rio.crs is None:
        ds_stats = ds_stats.rio.write_crs(TARGET_CRS)

    # rioxarray expects x/y; temporarily rename
    ds_xy = ds_stats.rename({"lat": "y", "lon": "x"}).rio.set_spatial_dims(x_dim="x", y_dim="y")
    mask_xy = mask.rename({"lat": "y", "lon": "x"}).rio.set_spatial_dims(x_dim="x", y_dim="y")

    # Upsample to mask grid (nearest => duplicates coarse values across fine pixels)
    if ds_xy.rio.crs == mask_xy.rio.crs:
        ds_match = ds_xy.interp(
            y=mask_xy["y"],
            x=mask_xy["x"],
            method="nearest",
        )
    else:
        ds_match = ds_xy.rio.reproject_match(
            mask_xy, resampling=Resampling.nearest
        )


    # Back to lat/lon names
    ds_match = ds_match.rename({"y": "lat", "x": "lon"})

    # Apply mask
    ds_crop = ds_match.where(valid_mask)

    return ds_crop

def prepare_and_plot_coarse_wind_speed(rcp):
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)
    logging.info("START prepare_and_plot_coarse_wind_speed")
    logging.info(f"Scenario: {rcp}")

    # ---- load data ----
    logging.info("Loading coarse wind speed data...")
    ds = load_coarse_wind_speed_data(rcp)
    logging.info("Dataset loaded")

    years = list(YEAR_MAP[rcp].keys())
    if 2016 not in years:
        years = [2016] + years
    logging.info(f"Years selected: {years}")

    ds_sel = ds.sel(time=ds["time"].dt.year.isin(years))
    wind_var = list(ds_sel.data_vars)[0]
    logging.info(f"Wind variable: {wind_var}")

    # ---- fine mask for output grid ----
    logging.info("Loading fine wind zone mask for TIF output...")
    mask_fine = rxr.open_rasterio(FILE_PATH_WIND_ZONES_CURRENT).squeeze(drop=True)
    mask_fine = mask_fine.rename({"y": "lat", "x": "lon"})

    annual_rows = []
    annual_mean_maps = []

    for y in years:
        logging.info(f"Year {y}: start")

        da_year = ds_sel[wind_var].sel(time=str(y))

        # ---- time reduction first ----
        logging.info(f"Year {y}: reducing time dimension")
            # (2) per-pixel stats over time (lazy)
        mean_map = da_year.mean("time", skipna=True)
        min_map  = da_year.min("time",  skipna=True)
        max_map  = da_year.max("time",  skipna=True)

        # Compute together (single scheduler run; avoids triple overhead)
        mean_map, min_map, max_map = compute(mean_map, min_map, max_map)

        ds_stats = xr.Dataset({"mean": mean_map, "min": min_map, "max": max_map})

        # Attach CRS if missing
        if ds_stats.rio.crs is None:
            ds_stats = ds_stats.rio.write_crs(TARGET_CRS)

        # (3)+(4) upsample to mask grid + apply mask
        ds_crop = resample_and_crop_to_wind_zones_mask(ds_stats, FILE_PATH_WIND_ZONES_CURRENT)

        # (5) global stats over cropped (fine grid => duplicates count more)
        mean_all = ds_crop["mean"].mean(("lat", "lon"), skipna=True).item()
        min_all  = ds_crop["min"].min(("lat", "lon"), skipna=True).item()
        max_all  = ds_crop["max"].max(("lat", "lon"), skipna=True).item()


        # (7) CSV
        annual_rows.append({
            "year": y,
            "mean": mean_all,
            "min":  min_all,
            "max":  max_all,
        })
        annual_mean_maps.append(ds_crop["mean"])
    df_annual = pd.DataFrame(annual_rows)
    # ---- CSV output ----
    logging.info("Writing annual summary CSV...")
    df_annual = pd.DataFrame(annual_rows)
    csv_file = f"{OUT_DIR}/coarse_wind_speed_annual_summary_{rcp}.csv"
    df_annual.to_csv(csv_file, index=False)
    logging.info(f"Saved CSV: {csv_file}")

    # ---- GeoTIFF output ----
    logging.info("Writing GeoTIFFs...")
    annual_da = xr.concat(annual_mean_maps, dim="year")
    annual_da = annual_da.assign_coords(year=years)
    annual_da.name = "annual_wind_speed"

    annual_da = annual_da.rename({"lat": "y", "lon": "x"})
    annual_da = annual_da.rio.set_spatial_dims(x_dim="x", y_dim="y")
    crs = mask_fine.rio.crs if mask_fine.rio.crs else TARGET_CRS
    annual_da = annual_da.rio.write_crs(crs)

    for y in years:
        out_tif = f"{OUT_DIR}/coarse_wind_speed_annual_mean_{rcp}_{y}.tif"
        annual_da.sel(year=y).rio.to_raster(out_tif)
        logging.info(f"Saved TIF: {out_tif}")

    logging.info("END prepare_and_plot_coarse_wind_speed")


def compute_spatiotemporal_std_and_export(
    rcp,
    out_csv=None,
    mask_path=FILE_PATH_WIND_ZONES_CURRENT,
):
    """
    Memory-safe spatiotemporal std:
    - NO 3D resampling
    - mathematically exact
    """

    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)

    if out_csv is None:
        out_csv = Path(
            OUT_DIR, f"coarse_wind_speed_spatiotemporal_std_{rcp}.csv"
        )

    ds = load_coarse_wind_speed_data(rcp).chunk({
        "time": 720,
        "lat": 100,
        "lon": 100,
    })

    years = list(YEAR_MAP[rcp].keys())
    if 2016 not in years:
        years = [2016] + years

    wind_var = list(ds.data_vars)[0]

    # --- load mask ONCE ---
    mask = rxr.open_rasterio(mask_path).squeeze(drop=True)
    mask = mask.rename({"y": "lat", "x": "lon"})
    valid_mask = (~mask.isnull()) & (mask > -900) & (mask != 0)

    rows = []

    for y in years:
        da = ds[wind_var].sel(time=str(y))

        # apply mask on COARSE grid only
        mask_coarse = mask.interp(
            lat=da["lat"],
            lon=da["lon"],
            method="nearest",
        )

        da_masked = da.where(
            (~mask_coarse.isnull()) &
            (mask_coarse > -900) &
            (mask_coarse != 0)
        )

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



# run for both RCPs
if __name__ == "__main__":
    mp.freeze_support()
    client = Client(processes=False, threads_per_worker=16, memory_limit="200GB")
    print(client)
    for rcp in RCPS:
        #prepare_and_plot_coarse_wind_speed(rcp)
        compute_spatiotemporal_std_and_export(rcp)



