import dataclasses

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from climate_to_nexus import capacity_factors as capacity_factors_module
from climate_to_nexus.capacity_factors import get_nc_encoding, read_capacity_factors, write_capacity_factor_year
from climate_to_nexus.config import get_config
from climate_to_nexus.constants import (
    CAPACITY_FACTOR_VARIABLE,
    CAPACITY_FACTOR_YEAR_FILE_NAME,
    HUB_HEIGHT_M,
    WIND_SPEED_VARIABLE,
)
from tests.climate_to_nexus.test_config import PLAYLIST


class TestGetNcEncoding:
    def test_large_grid_uses_the_default_chunks(self):
        # Act
        encoding = get_nc_encoding({"time": 8760, "lat": 852, "lon": 1319})

        # Assert
        assert encoding["chunksizes"] == (2920, 128, 128)

    def test_chunks_are_clipped_to_a_small_grid(self):
        # Act
        encoding = get_nc_encoding({"time": 8760, "lat": 84, "lon": 72})

        # Assert
        assert encoding["chunksizes"] == (2920, 84, 72)


def _config_with_cf_dir(cf_dir):
    config = get_config(PLAYLIST)   # rcp26 climate years 2030, 2039, 2052
    return dataclasses.replace(config, paths=dataclasses.replace(config.paths, wind_capacity_factor_dir=cf_dir))


def _write_year(config, rcp: str, climate_year: int, turbine_type: str) -> None:
    time = pd.date_range(f"{climate_year}-01-01", periods=3, freq="h")
    values = (["time", "lat", "lon"], np.full((3, 1, 1), climate_year / 10000), {"turbine_type": turbine_type})
    capacity_factors = xr.Dataset({CAPACITY_FACTOR_VARIABLE: values},
                                  coords={"time": time, "lat": [47.0], "lon": [8.0]})
    config.capacity_factor_year_dir.mkdir(parents=True, exist_ok=True)
    capacity_factors.to_netcdf(config.capacity_factor_year_dir /
                               CAPACITY_FACTOR_YEAR_FILE_NAME.format(rcp=rcp, climate_year=climate_year))


class TestReadCapacityFactors:
    def test_years_are_concatenated_in_time_order(self, tmp_path):
        # Arrange
        config = _config_with_cf_dir(tmp_path)
        for climate_year in [2052, 2030, 2039]:
            _write_year(config, "rcp26", climate_year, "E-92/2350")

        # Act
        capacity_factors = read_capacity_factors(config, "rcp26")

        # Assert
        assert list(np.unique(capacity_factors.time.dt.year.values)) == [2030, 2039, 2052]
        assert capacity_factors.sizes["time"] == 9

    def test_missing_year_raises(self, tmp_path):
        # Arrange: 2052 is missing
        config = _config_with_cf_dir(tmp_path)
        for climate_year in [2030, 2039]:
            _write_year(config, "rcp26", climate_year, "E-92/2350")

        # Act & Assert
        with pytest.raises(FileNotFoundError):
            read_capacity_factors(config, "rcp26")

    def test_files_of_another_turbine_raise(self, tmp_path):
        # Arrange: the playlist uses the E-92/2350
        config = _config_with_cf_dir(tmp_path)
        for climate_year in [2030, 2039, 2052]:
            _write_year(config, "rcp26", climate_year, "V112/3300")

        # Act & Assert
        with pytest.raises(ValueError):
            read_capacity_factors(config, "rcp26")


def _write_wind_file(path, wind: np.ndarray, lon: list[float]) -> None:
    """Write a (time, 1, lon) wind speed file of 2 hours at lat 47.0."""
    time = pd.date_range("2030-01-01", periods=2, freq="h")
    xr.Dataset({WIND_SPEED_VARIABLE: (["time", "lat", "lon"], wind)},
               coords={"time": time, "lat": [47.0], "lon": lon}).to_netcdf(path)


# A linear curve: 0 at 0 m/s to 1 at 20 m/s
CURVE_SPEEDS = np.arange(0.0, 20.01, 0.01)
LINEAR_CURVE = pd.Series(CURVE_SPEEDS / 20.0, index=CURVE_SPEEDS)
CACHE_SETTINGS = {"turbine_type": "linear", "cf_cap": 0.3}


@pytest.fixture(scope="module")
def written(tmp_path_factory):
    """One file written with four pixels at 10 m/s: sea level, 1700 m, sea level with scale 0.8, and no data."""
    directory = tmp_path_factory.mktemp("capacity_factors")
    wind = np.full((2, 1, 4), 10.0)
    wind[:, :, 3] = np.nan
    _write_wind_file(directory / "wind.nc", wind, [8.0, 8.1, 8.2, 8.3])
    elevation_m = np.array([[-HUB_HEIGHT_M, 1700.0, -HUB_HEIGHT_M, 100.0]])   # altitude 0 m at the first and third pixel
    cf_cap_scale = np.array([[1.0, 1.0, 0.8, 1.0]])
    write_capacity_factor_year(directory / "wind.nc", directory / "cf.nc", LINEAR_CURVE, "linear", "linear",
                               elevation_m, cf_cap_scale, CACHE_SETTINGS)
    with xr.open_dataset(directory / "cf.nc") as ds:
        return ds[CAPACITY_FACTOR_VARIABLE].load(), dict(ds.attrs)


class TestWriteCapacityFactorYear:
    def test_sea_level_with_scale_one_gives_the_power_curve(self, written):
        # Assert: 10 m/s on the linear curve gives 0.5
        np.testing.assert_allclose(written[0].values[:, 0, 0], 0.5, atol=1e-6)

    def test_high_altitude_lowers_the_capacity_factor_and_it_stays_between_0_and_1(self, written):
        # Assert
        sea_level, high = written[0].values[0, 0, :2]
        assert 0.0 < high < sea_level <= 1.0

    def test_capacity_factor_is_multiplied_by_cf_cap_scale(self, written):
        # Assert: 0.5 * 0.8
        np.testing.assert_allclose(written[0].values[:, 0, 2], 0.4, atol=1e-6)

    def test_nan_pixel_stays_nan(self, written):
        # Assert
        assert np.isnan(written[0].values[:, 0, 3]).all()

    def test_settings_and_turbine_type_are_written_as_attributes(self, written):
        # Assert
        capacity_factors, attrs = written
        assert capacity_factors.attrs["turbine_type"] == "linear"
        assert attrs["cache_cf_cap"] == "0.3"
        assert attrs["cache_turbine_type"] == "linear"

    def test_bands_and_time_chunks_give_the_values_of_the_pixels(self, tmp_path, monkeypatch):
        # Arrange: 5 rows, 3 columns, 6 hours; row 2 has no data; 2 rows per band and 4 hours per time chunk
        monkeypatch.setattr(capacity_factors_module, "BAND_ROWS", 2)
        monkeypatch.setattr(capacity_factors_module, "TIME_CHUNK_HOURS", 4)
        rng = np.random.default_rng(1)
        wind = rng.uniform(1.0, 19.0, size=(6, 5, 3))
        wind[:, 2, :] = np.nan
        wind[:, 4, 1] = np.nan
        time = pd.date_range("2030-01-01", periods=6, freq="h")
        coords = {"time": time, "lat": np.arange(5) * 0.1 + 47.0, "lon": [8.0, 8.1, 8.2]}
        xr.Dataset({WIND_SPEED_VARIABLE: (["time", "lat", "lon"], wind)}, coords=coords).to_netcdf(tmp_path / "wind.nc")
        elevation_m = np.full((5, 3), -HUB_HEIGHT_M)   # altitude 0 m
        cf_cap_scale = np.full((5, 3), 0.5)

        # Act
        write_capacity_factor_year(tmp_path / "wind.nc", tmp_path / "cf.nc", LINEAR_CURVE, "linear", "linear",
                                   elevation_m, cf_cap_scale, CACHE_SETTINGS)

        # Assert: the linear curve gives speed / 20, times the scale 0.5
        with xr.open_dataset(tmp_path / "cf.nc") as ds:
            result = ds[CAPACITY_FACTOR_VARIABLE]
            assert result.dims == ("time", "lat", "lon")
            np.testing.assert_array_equal(result.time.values, time.values)
            np.testing.assert_allclose(result.values, wind / 20.0 * 0.5, atol=0.01 / 20.0 * 0.5)   # one table step

    def test_only_the_finished_file_is_left_behind(self, tmp_path):
        # Arrange
        _write_wind_file(tmp_path / "wind.nc", np.full((2, 1, 1), 10.0), [8.0])

        # Act
        write_capacity_factor_year(tmp_path / "wind.nc", tmp_path / "cf.nc", LINEAR_CURVE, "linear", "linear",
                                   np.array([[100.0]]), np.array([[1.0]]), CACHE_SETTINGS)

        # Assert
        assert sorted(path.name for path in tmp_path.iterdir()) == ["cf.nc", "wind.nc"]

    def test_pixel_with_wind_but_without_scale_raises(self, tmp_path):
        # Arrange
        _write_wind_file(tmp_path / "wind.nc", np.full((2, 1, 1), 10.0), [8.0])

        # Act & Assert
        with pytest.raises(ValueError):
            write_capacity_factor_year(tmp_path / "wind.nc", tmp_path / "cf.nc", LINEAR_CURVE, "linear", "linear",
                                       np.array([[100.0]]), np.array([[np.nan]]), CACHE_SETTINGS)
