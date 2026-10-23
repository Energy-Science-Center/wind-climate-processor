"""
windtopo_nc_mean.py
Author: Jara Spaete

Purpose:
    Convert WindTopo 6-band GeoTIFF files to a NetCDF file and compute
    the temporal mean as a GeoTIFF.  Used to verify whether the spatial
    shift in the existing WindTopo NC originates from the TIF → NC step.

Modes (controlled by [processing].full_year in the TOML):
    full_year = true  → all TIFs concatenated into one NC, mean over all time steps
    full_year = false → first TIF only (~6 h), for a quick shift check

Pipeline:
    1. Collect TIF files (1 or all, depending on test mode).
    2. Reproject each to EPSG:4326, assign timestamps, concatenate.
    3. Save concatenated DataArray as NetCDF.
    4. Re-open NC, compute temporal mean, save as GeoTIFF.

Configuration: modules_playlist/windtopo_nc.toml
"""

import logging
import os
import re
from pathlib import Path
from typing import List

import pandas as pd
import rioxarray
import xarray as xr
from rasterio.enums import Resampling

from climate_to_nexus.cached_files import check_cached_file, get_cache_attributes
from climate_to_nexus.config import PipelineConfig
from climate_to_nexus.constants import WIND_SPEED_VARIABLE, WINDTOPO_MEAN_TIF_FILE_NAME, WINDTOPO_NC_FILE_NAME

# =============================================================================
# Step 1 – TIF files → NC
# =============================================================================

def _read_one_tif(tif_path: str) -> xr.DataArray:
    """
    Read a single 6-band WindTopo TIF, reproject to EPSG:4326, rename dims,
    and assign hourly timestamps parsed from the filename.
    """
    fname = os.path.basename(tif_path)

    obs = rioxarray.open_rasterio(
        tif_path, chunks={"band": 6, "x": 512, "y": 512}
    )
    obs = obs.rio.reproject("EPSG:4326", resampling=Resampling.nearest)
    obs = obs.rename({"band": "time", "x": "lon", "y": "lat"})

    match = re.search(r"_(\d{10})_(\d{10})_", fname)
    if not match:
        raise ValueError(f"Cannot parse timestamps from filename: {fname}")
    start_time = pd.to_datetime(match.group(1), format="%Y%m%d%H")
    times = pd.date_range(start=start_time, periods=6, freq="h")
    obs = obs.assign_coords(time=times)
    obs.name = WIND_SPEED_VARIABLE
    return obs


def tifs_to_nc(tif_paths: List[str], out_nc: str, attributes: dict[str, str]) -> None:
    """
    Convert one or more 6-band WindTopo TIFs to a single NetCDF file.
    All TIFs are concatenated along the time dimension before writing.
    """
    logging.info(f"[tifs_to_nc] Processing {len(tif_paths)} file(s)")

    all_das = []
    for idx, p in enumerate(tif_paths, start=1):
        if idx % 50 == 0:
            logging.info(f"Processing: {idx}/{len(tif_paths)}")
        all_das.append(_read_one_tif(p))
    wind = xr.concat(all_das, dim="time").sortby("time")
    all_das = None  # free references

    logging.info(f"  Combined shape: {wind.shape}")

    ds = wind.to_dataset(name=WIND_SPEED_VARIABLE)
    ds.attrs.update(attributes)
    ds["lat"].attrs.update(
        standard_name="latitude", long_name="latitude", units="degrees_north"
    )
    ds["lon"].attrs.update(
        standard_name="longitude", long_name="longitude", units="degrees_east"
    )

    # Remove _FillValue from attrs to avoid conflict with encoding
    ds[WIND_SPEED_VARIABLE].attrs.pop("_FillValue", None)

    Path(out_nc).parent.mkdir(parents=True, exist_ok=True)
    encoding = {
        WIND_SPEED_VARIABLE: {
            "zlib": True,
            "complevel": 5,
            "dtype": "float32",
            "_FillValue": -9999.0,
        }
    }
    logging.info(f"  Writing NC -> {out_nc}")
    ds.to_netcdf(out_nc, engine="netcdf4", encoding=encoding)
    logging.info("  NC saved.")


# =============================================================================
# Step 2 – NC temporal mean → TIF
# =============================================================================

def nc_mean_to_tif(nc_path: str, out_tif: str) -> None:
    """
    Open the NC file, compute the temporal mean over all time steps,
    and save as GeoTIFF.
    """
    logging.info(f"[nc_mean_to_tif] Opening: {nc_path}")

    ds = xr.open_dataset(nc_path)
    da = ds[WIND_SPEED_VARIABLE]
    logging.info(f"  Shape: {da.shape}  dims: {da.dims}")

    logging.info("  Computing temporal mean ...")
    da_mean = da.mean("time").compute()
    logging.info("  Done.")

    da_mean = da_mean.rename({"lat": "y", "lon": "x"})
    da_mean = da_mean.rio.set_spatial_dims(x_dim="x", y_dim="y")
    da_mean = da_mean.rio.write_crs("EPSG:4326")

    Path(out_tif).parent.mkdir(parents=True, exist_ok=True)
    da_mean.rio.to_raster(out_tif)
    logging.info(f"  Mean TIF saved -> {out_tif}")


# =============================================================================
# Main
# =============================================================================

def main(config: PipelineConfig) -> None:
    """Write the WindTopo NetCDF and its temporal mean TIF; skipped if the NetCDF exists."""
    test_mode = not config.processing.windtopo_full_year

    tif_dir = config.paths.wind_historical_tif_dir
    nc_dir  = config.paths.wind_historical_nc_dir
    suffix  = "_test" if test_mode else ""
    out_nc  = nc_dir / WINDTOPO_NC_FILE_NAME.replace(".nc", f"{suffix}.nc")
    out_tif = nc_dir / WINDTOPO_MEAN_TIF_FILE_NAME.replace(".tif", f"{suffix}.tif")

    cache_settings = {"source_tif_dir": tif_dir.as_posix()}
    if check_cached_file(out_nc, cache_settings, config.processing.recompute_cached_files):
        logging.info(f"WindTopo NC already exists - skipping Stage 0: {out_nc}")
        return

    tif_files = sorted(tif_dir.glob("*.tif"))
    if not tif_files:
        raise FileNotFoundError(f"No .tif files found in {tif_dir}")

    if test_mode:
        tif_files = tif_files[:1]
        logging.info(f"TEST MODE: 1 file -> {tif_files[0].name}")
    else:
        logging.info(f"FULL MODE: {len(tif_files)} files")

    tifs_to_nc([str(p) for p in tif_files], str(out_nc), get_cache_attributes(cache_settings))
    nc_mean_to_tif(str(out_nc), str(out_tif))

    logging.info("=" * 60)
    logging.info("Done.")
    logging.info(f"  NC  : {out_nc}")
    logging.info(f"  TIF : {out_tif}")
    logging.info("=" * 60)
