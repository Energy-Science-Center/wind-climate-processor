"""Crop the external pipeline inputs to a small box for fast test runs.

Only the external inputs are cropped: the 3-hourly climate NetCDFs, the WindTopo GeoTIFFs and the
placement masks. Every later file is produced by running the pipeline on the cropped inputs.
Files are opened lazily and only the window of the box is read, so the full files are never loaded.

Run from the repository root:
    python -m tools.make_small_dataset modules_playlist/run_pipeline_small.toml
"""

import argparse
import logging
import tomllib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import rasterio
import xarray as xr
from rasterio.windows import Window, from_bounds

log = logging.getLogger(__name__)


@dataclass(frozen=True)
class SmallDatasetSettings:
    """Box, sources and target of the small dataset ([small_dataset] in the small playlist)."""

    lat_range: tuple[float, float]
    lon_range: tuple[float, float]
    climate_margin_deg: float  # extra margin so every WindTopo pixel keeps its nearest 11 km cell
    source_climate_3h_11km_dir: Path
    source_wind_historical_tif_dir: Path
    source_placement_masks_dir: Path
    target_dir: Path

    @property
    def target_climate_dir(self) -> Path:
        return self.target_dir / "wind_speed_3h_11km"

    @property
    def target_tif_dir(self) -> Path:
        return self.target_dir / "historical_1h_265m_tif"

    @property
    def target_masks_dir(self) -> Path:
        return self.target_dir / "placement_masks"


def read_settings(config_path: Path) -> SmallDatasetSettings:
    """Read the [small_dataset] section of a playlist TOML."""
    with open(config_path, "rb") as f:
        section = tomllib.load(f)["small_dataset"]
    return SmallDatasetSettings(
        lat_range=tuple(section["lat"]),
        lon_range=tuple(section["lon"]),
        climate_margin_deg=section["climate_margin_deg"],
        source_climate_3h_11km_dir=Path(section["source_climate_3h_11km_dir"]),
        source_wind_historical_tif_dir=Path(section["source_wind_historical_tif_dir"]),
        source_placement_masks_dir=Path(section["source_placement_masks_dir"]),
        target_dir=Path(section["target_dir"]),
    )


def write_cropped_climate_files(settings: SmallDatasetSettings) -> None:
    """Write every climate NetCDF cropped to the box plus the climate margin, all time steps kept."""
    settings.target_climate_dir.mkdir(parents=True, exist_ok=True)
    margin = settings.climate_margin_deg
    for source_path in sorted(settings.source_climate_3h_11km_dir.glob("*.nc")):
        with xr.open_dataset(source_path) as climate:
            lat = climate["lat"].values
            lon = climate["lon"].values
            lat_idx = np.where((lat >= settings.lat_range[0] - margin) & (lat <= settings.lat_range[1] + margin))[0]
            lon_idx = np.where((lon >= settings.lon_range[0] - margin) & (lon <= settings.lon_range[1] + margin))[0]
            if lat_idx.size == 0 or lon_idx.size == 0:
                raise ValueError(f"Box does not overlap the climate grid of {source_path.name}")
            cropped = climate.isel(
                lat=slice(lat_idx.min(), lat_idx.max() + 1),
                lon=slice(lon_idx.min(), lon_idx.max() + 1),
            ).load()
        for variable in cropped.variables.values():
            variable.encoding.pop("chunksizes", None)
            variable.encoding.pop("original_shape", None)
        cropped.attrs["small_dataset_source"] = str(source_path)
        target_path = settings.target_climate_dir / source_path.name
        cropped.to_netcdf(target_path)
        log.info(f"Climate: {source_path.name} -> {dict(cropped.sizes)}")


def get_box_window(dataset: rasterio.DatasetReader, settings: SmallDatasetSettings) -> Window:
    """Return the pixel window of the box in a raster with a lat/lon (EPSG:4326) grid."""
    if dataset.crs is None or dataset.crs.to_epsg() != 4326:
        raise ValueError(f"Expected EPSG:4326, got {dataset.crs} in {dataset.name}")
    window = from_bounds(
        settings.lon_range[0], settings.lat_range[0], settings.lon_range[1], settings.lat_range[1],
        dataset.transform,
    )
    return window.round_offsets().round_lengths()


def write_cropped_raster(source_path: Path, target_path: Path, window: Window) -> None:
    """Write the given window of a GeoTIFF, all bands, with the same data type and nodata."""
    with rasterio.open(source_path) as source:
        values = source.read(window=window)
        profile = source.profile.copy()
        profile.update(
            height=values.shape[1],
            width=values.shape[2],
            transform=source.window_transform(window),
            compress="deflate",
        )
    with rasterio.open(target_path, "w", **profile) as target:
        target.write(values)


def write_cropped_windtopo_tifs(settings: SmallDatasetSettings) -> None:
    """Crop every WindTopo GeoTIFF with one shared window; raise if the files are not on one grid."""
    settings.target_tif_dir.mkdir(parents=True, exist_ok=True)
    source_paths = sorted(settings.source_wind_historical_tif_dir.glob("*.tif"))
    if not source_paths:
        raise FileNotFoundError(f"No .tif files in {settings.source_wind_historical_tif_dir}")
    with rasterio.open(source_paths[0]) as first:
        shared_transform = first.transform
        window = get_box_window(first, settings)
    for count, source_path in enumerate(source_paths, start=1):
        with rasterio.open(source_path) as source:
            if source.transform != shared_transform:
                raise ValueError(f"{source_path.name} is not on the grid of {source_paths[0].name}")
        write_cropped_raster(source_path, settings.target_tif_dir / source_path.name, window)
        if count % 200 == 0:
            log.info(f"WindTopo TIFs: {count}/{len(source_paths)}")
    log.info(f"WindTopo TIFs: {len(source_paths)} files, window {window.height} x {window.width} px")


def write_cropped_placement_masks(settings: SmallDatasetSettings) -> None:
    """Crop every placement mask GeoTIFF to the box (each mask uses its own grid)."""
    settings.target_masks_dir.mkdir(parents=True, exist_ok=True)
    source_paths = sorted(settings.source_placement_masks_dir.glob("*.tif"))
    if not source_paths:
        raise FileNotFoundError(f"No .tif files in {settings.source_placement_masks_dir}")
    for source_path in source_paths:
        with rasterio.open(source_path) as source:
            window = get_box_window(source, settings)
        write_cropped_raster(source_path, settings.target_masks_dir / source_path.name, window)
        log.info(f"Mask: {source_path.name}, window {window.height} x {window.width} px")


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config", type=Path, help="Small playlist TOML with a [small_dataset] section")
    settings = read_settings(parser.parse_args().config)
    log.info(f"Box: lat {settings.lat_range}, lon {settings.lon_range} -> {settings.target_dir}")
    write_cropped_climate_files(settings)
    write_cropped_placement_masks(settings)
    write_cropped_windtopo_tifs(settings)


if __name__ == "__main__":
    main()
