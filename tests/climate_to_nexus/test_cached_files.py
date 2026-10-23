import numpy as np
import pytest
import rasterio
import xarray as xr
from rasterio.transform import from_origin

from climate_to_nexus.cached_files import (
    check_cached_file,
    get_cache_attributes,
    read_cache_settings,
    write_tif_cache_settings,
)


def _write_nc(path, settings: dict[str, str] | None) -> None:
    dataset = xr.Dataset({"values": ("x", [1.0])})
    if settings is not None:
        dataset.attrs.update(get_cache_attributes(settings))
    dataset.to_netcdf(path)


def _write_tif(path) -> None:
    with rasterio.open(path, "w", driver="GTiff", height=1, width=1, count=1, dtype="float32",
                       crs="EPSG:4326", transform=from_origin(7.0, 47.0, 0.1, 0.1)) as target:
        target.write(np.ones((1, 1, 1), dtype="float32"))


class TestCheckCachedFile:
    def test_missing_file_is_computed(self, tmp_path):
        # Act & Assert
        assert check_cached_file(tmp_path / "missing.nc", {"turbine_type": "E-92/2350"}, False) is False

    def test_file_with_the_same_settings_is_reused(self, tmp_path):
        # Arrange
        _write_nc(tmp_path / "cached.nc", {"turbine_type": "E-92/2350"})

        # Act & Assert
        assert check_cached_file(tmp_path / "cached.nc", {"turbine_type": "E-92/2350"}, False) is True

    def test_recompute_setting_ignores_the_existing_file(self, tmp_path):
        # Arrange
        _write_nc(tmp_path / "cached.nc", {"turbine_type": "E-92/2350"})

        # Act & Assert
        assert check_cached_file(tmp_path / "cached.nc", {"turbine_type": "E-92/2350"}, True) is False

    def test_file_with_other_settings_raises(self, tmp_path):
        # Arrange
        _write_nc(tmp_path / "cached.nc", {"turbine_type": "V112/3300"})

        # Act & Assert
        with pytest.raises(ValueError):
            check_cached_file(tmp_path / "cached.nc", {"turbine_type": "E-92/2350"}, False)

    def test_file_without_record_is_reused(self, tmp_path):
        # Arrange: written before files recorded their settings
        _write_nc(tmp_path / "old.nc", None)

        # Act & Assert
        assert check_cached_file(tmp_path / "old.nc", {"turbine_type": "E-92/2350"}, False) is True


class TestTifCacheSettings:
    def test_settings_written_to_a_tif_are_read_back(self, tmp_path):
        # Arrange
        path = tmp_path / "mean.tif"
        _write_tif(path)

        # Act
        write_tif_cache_settings(path, {"rcps": "rcp26,rcp85"})

        # Assert
        assert read_cache_settings(path) == {"rcps": "rcp26,rcp85"}
