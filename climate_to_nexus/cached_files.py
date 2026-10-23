"""Reuse of files that a stage skips when they already exist (cached files).

A cached file records the settings it was made with (NetCDF attributes or GeoTIFF tags, each key
prefixed with CACHE_KEY_PREFIX). It is reused only if these match the current settings.
"""

import logging
from pathlib import Path

import rasterio
import xarray as xr

CACHE_KEY_PREFIX = "cache_"


def get_cache_attributes(settings: dict[str, str]) -> dict[str, str]:
    """Return the settings as NetCDF attributes / GeoTIFF tags."""
    return {CACHE_KEY_PREFIX + key: str(value) for key, value in settings.items()}


def read_cache_settings(path: Path) -> dict[str, str]:
    """Return the settings recorded in a cached NetCDF or GeoTIFF (without the key prefix)."""
    if path.suffix.lower() == ".nc":
        with xr.open_dataset(path) as dataset:
            stored = dict(dataset.attrs)
    else:
        with rasterio.open(path) as raster:
            stored = raster.tags()
    return {key.removeprefix(CACHE_KEY_PREFIX): str(value) for key, value in stored.items()
            if key.startswith(CACHE_KEY_PREFIX)}


def write_tif_cache_settings(path: Path, settings: dict[str, str]) -> None:
    """Record the settings in the tags of an existing GeoTIFF."""
    with rasterio.open(path, "r+") as raster:
        raster.update_tags(**get_cache_attributes(settings))


def check_cached_file(path: Path, settings: dict[str, str], recompute_cached_files: bool) -> bool:
    """Return True if path exists and may be reused; raise if it was made with other settings.

    A file without any record (written before records existed) is reused with a warning.
    """
    if not path.exists() or recompute_cached_files:
        return False
    stored = read_cache_settings(path)
    if not stored:
        logging.warning(f"{path.name} has no record of its settings; reused as it is")
        return True
    different = {key: (stored.get(key), str(value)) for key, value in settings.items() if stored.get(key) != str(value)}
    if different:
        raise ValueError(f"{path} was made with other settings (stored, current): {different}. "
                         f"Set recompute_cached_files = true or delete the file.")
    return True
