import dataclasses

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from climate_to_nexus.capacity_factors import get_nc_encoding, read_capacity_factors, write_capacity_factor_year
from climate_to_nexus.config import get_config
from climate_to_nexus.constants import (
    CAPACITY_FACTOR_VARIABLE,
    CAPACITY_FACTOR_YEAR_FILE_NAME,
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


class TestWriteCapacityFactorYear:
    def test_power_curve_is_applied_per_pixel_and_nan_pixels_stay_nan(self, tmp_path):
        # Arrange: one pixel at 10 m/s, one without data; a linear curve 0 at 0 m/s to 1 at 20 m/s
        time = pd.date_range("2030-01-01", periods=2, freq="h")
        wind = np.array([[[10.0, np.nan]], [[10.0, np.nan]]])
        xr.Dataset({WIND_SPEED_VARIABLE: (["time", "lat", "lon"], wind)},
                   coords={"time": time, "lat": [47.0], "lon": [8.0, 8.1]}).to_netcdf(tmp_path / "wind.nc")
        speeds = np.arange(0.0, 20.01, 0.01)
        power_curve = pd.Series(speeds / 20.0, index=speeds)
        out_path = tmp_path / "cf.nc"

        # Act
        write_capacity_factor_year(tmp_path / "wind.nc", out_path, power_curve, "linear", "linear")

        # Assert: 10 m/s gives 0.5
        with xr.open_dataset(out_path) as ds:
            capacity_factors = ds[CAPACITY_FACTOR_VARIABLE]
            np.testing.assert_allclose(capacity_factors.values[:, 0, 0], [0.5, 0.5], atol=1e-6)
            assert np.isnan(capacity_factors.values[:, 0, 1]).all()
            assert capacity_factors.attrs["turbine_type"] == "linear"
