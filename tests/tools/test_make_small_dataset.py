from pathlib import Path

import numpy as np
import pytest
import rasterio
import xarray as xr
from rasterio.transform import from_origin

from tools.make_small_dataset import SmallDatasetSettings, write_cropped_climate_files, write_cropped_windtopo_tifs


def _settings(tmp_path: Path) -> SmallDatasetSettings:
    return SmallDatasetSettings(
        lat_range=(47.0, 47.2), lon_range=(8.0, 8.3), climate_margin_deg=0.1,
        source_climate_3h_11km_dir=tmp_path / "climate", source_wind_historical_tif_dir=tmp_path / "tifs",
        source_placement_masks_dir=tmp_path / "masks", target_dir=tmp_path / "small",
    )


def _write_tif(path: Path, west: float, north: float) -> None:
    # 10 x 10 pixels of 0.1 degree, value = row * 10 + column
    values = np.arange(100, dtype="float32").reshape(1, 10, 10)
    with rasterio.open(path, "w", driver="GTiff", height=10, width=10, count=1, dtype="float32",
                       crs="EPSG:4326", transform=from_origin(west, north, 0.1, 0.1)) as target:
        target.write(values)


class TestWriteCroppedClimateFiles:
    def test_box_plus_margin_is_kept_with_all_time_steps(self, tmp_path):
        # Arrange: grid every 0.1 degree; box lat 47.0-47.2 plus 0.1 margin = 46.9-47.3
        settings = _settings(tmp_path)
        settings.source_climate_3h_11km_dir.mkdir()
        lat = np.round(np.arange(46.0, 48.01, 0.1), 1)
        lon = np.round(np.arange(7.0, 9.01, 0.1), 1)
        climate = xr.Dataset({"wind100m": (["time", "lat", "lon"], np.ones((4, lat.size, lon.size), "float32"))},
                             coords={"time": np.arange(4), "lat": lat, "lon": lon})
        climate.to_netcdf(settings.source_climate_3h_11km_dir / "wind100m_test_rcp26.nc")

        # Act
        write_cropped_climate_files(settings)

        # Assert
        with xr.open_dataset(settings.target_climate_dir / "wind100m_test_rcp26.nc") as cropped:
            assert list(np.round(cropped.lat.values, 1)) == [46.9, 47.0, 47.1, 47.2, 47.3]
            assert list(np.round(cropped.lon.values, 1)) == [7.9, 8.0, 8.1, 8.2, 8.3, 8.4]
            assert cropped.sizes["time"] == 4


class TestWriteCroppedWindtopoTifs:
    def test_window_of_the_box_is_written(self, tmp_path):
        # Arrange: raster from lon 7.7 / lat 47.5 to the south-east; box = rows 3-4, columns 3-5
        settings = _settings(tmp_path)
        settings.source_wind_historical_tif_dir.mkdir()
        _write_tif(settings.source_wind_historical_tif_dir / "a.tif", west=7.7, north=47.5)

        # Act
        write_cropped_windtopo_tifs(settings)

        # Assert
        with rasterio.open(settings.target_tif_dir / "a.tif") as cropped:
            np.testing.assert_array_equal(cropped.read(1), [[33, 34, 35], [43, 44, 45]])

    def test_files_on_different_grids_raise(self, tmp_path):
        # Arrange
        settings = _settings(tmp_path)
        settings.source_wind_historical_tif_dir.mkdir()
        _write_tif(settings.source_wind_historical_tif_dir / "a.tif", west=7.7, north=47.5)
        _write_tif(settings.source_wind_historical_tif_dir / "b.tif", west=7.6, north=47.5)

        # Act & Assert
        with pytest.raises(ValueError):
            write_cropped_windtopo_tifs(settings)
