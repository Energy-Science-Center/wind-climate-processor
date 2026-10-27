"""The Switzerland extent used to crop the capacity factor data, and the grid check between stages."""

import logging
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import rioxarray as rxr
import xarray as xr

from climate_to_nexus.constants import WINDTOPO_BOUNDS_BUFFER_DEG

# Two grids are the same if their coordinates differ by less than this (degrees, about 0.1 m).
GRID_COORDINATE_TOLERANCE_DEG = 1e-6


@dataclass(frozen=True)
class LatLonBounds:
    """A latitude/longitude box in degrees (EPSG:4326)."""

    lat_min: float
    lat_max: float
    lon_min: float
    lon_max: float


def read_windtopo_bounds(windtopo_mask: Path) -> LatLonBounds:
    """Return the extent of the WindTopo mask TIF plus WINDTOPO_BOUNDS_BUFFER_DEG on every side."""
    da = rxr.open_rasterio(windtopo_mask, masked=True)
    if da.rio.crs is None:
        da = da.rio.write_crs("EPSG:4326")
    elif da.rio.crs.to_epsg() != 4326:
        da = da.rio.reproject("EPSG:4326")
    left, bottom, right, top = da.rio.bounds()
    buffer = WINDTOPO_BOUNDS_BUFFER_DEG
    bounds = LatLonBounds(bottom - buffer, top + buffer, left - buffer, right + buffer)
    logging.info(
        f"WindTopo bounds (buffered): lat=[{bounds.lat_min:.3f}, {bounds.lat_max:.3f}]"
        f"  lon=[{bounds.lon_min:.3f}, {bounds.lon_max:.3f}]"
    )
    return bounds


def crop_to_bounds(da: xr.DataArray, bounds: LatLonBounds) -> xr.DataArray:
    """Return da (dims lat, lon) inside bounds; latitude may be ascending or descending."""
    lats = da["lat"].values
    if lats[0] > lats[-1]:
        return da.sel(lat=slice(bounds.lat_max, bounds.lat_min), lon=slice(bounds.lon_min, bounds.lon_max))
    return da.sel(lat=slice(bounds.lat_min, bounds.lat_max), lon=slice(bounds.lon_min, bounds.lon_max))


def check_same_grid(first: xr.DataArray, second: xr.DataArray, description: str) -> None:
    """Raise if the lat/lon coordinates of two arrays differ in length, order or value."""
    for dim in ("lat", "lon"):
        first_coords, second_coords = first[dim].values, second[dim].values
        if first_coords.shape != second_coords.shape or not np.allclose(
                first_coords, second_coords, rtol=0, atol=GRID_COORDINATE_TOLERANCE_DEG):
            raise ValueError(f"{description}: the {dim} coordinates differ, so grid cell indices do not match")
