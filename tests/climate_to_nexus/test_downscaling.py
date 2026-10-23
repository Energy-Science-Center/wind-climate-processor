import numpy as np
import pandas as pd
import pytest
import xarray as xr

from climate_to_nexus.constants import CLIMATE_3H_FILE_NAME
from climate_to_nexus.downscaling import (
    _drop_feb29,
    apply_pooled_percentile_qdm,
    get_simulated_wind_data,
    interpolate_to_hourly,
)


def _hourly_series(year: int) -> xr.DataArray:
    time = pd.date_range(f"{year}-01-01", f"{year}-12-31T23:00", freq="h")
    return xr.DataArray(np.arange(len(time), dtype=float), coords={"time": time}, dims=["time"])


class TestDropFeb29:
    def test_leap_year_loses_the_24_hours_of_29_february(self):
        # Arrange
        hourly = _hourly_series(2016)

        # Act
        result = _drop_feb29(hourly)

        # Assert
        assert len(result) == 8760
        assert not ((result.time.dt.month == 2) & (result.time.dt.day == 29)).any()

    def test_non_leap_year_is_unchanged(self):
        # Arrange
        hourly = _hourly_series(2030)

        # Act
        result = _drop_feb29(hourly)

        # Assert
        assert len(result) == 8760


class TestInterpolateToHourly:
    @staticmethod
    def _three_hourly(values: np.ndarray, year: int) -> xr.DataArray:
        time = pd.date_range(f"{year}-01-01", periods=len(values), freq="3h")
        return xr.DataArray(values.reshape(-1, 1, 1), coords={"time": time, "lat": [47.0], "lon": [8.0]},
                            dims=["time", "lat", "lon"], name="wind100m")

    def test_linear_input_gives_the_same_line_at_every_hour(self):
        # Arrange: value = hour of the year, given every 3 hours (2,920 steps in 2030)
        three_hourly = self._three_hourly(np.arange(0, 8760, 3, dtype=float), 2030)

        # Act
        hourly = interpolate_to_hourly(three_hourly, 2030)

        # Assert: a cubic spline reproduces a line, also at the 2 extrapolated last hours
        assert hourly.shape == (8760, 1, 1)
        np.testing.assert_allclose(hourly.values[:, 0, 0], np.arange(8760, dtype=float), atol=1e-6)

    def test_overshoot_below_zero_is_clipped(self):
        # Arrange: a calm hour between two strong ones makes the cubic spline go below 0
        values = np.zeros(2920)
        values[100:103] = [10.0, 0.0, 10.0]
        three_hourly = self._three_hourly(values, 2030)

        # Act
        hourly = interpolate_to_hourly(three_hourly, 2030)

        # Assert
        assert hourly.values.min() == 0.0

    def test_given_three_hourly_values_are_kept(self):
        # Arrange
        values = 5 + 3 * np.sin(np.arange(2920) / 10)
        three_hourly = self._three_hourly(values, 2030)

        # Act
        hourly = interpolate_to_hourly(three_hourly, 2030)

        # Assert
        np.testing.assert_allclose(hourly.values[::3, 0, 0], values, atol=1e-9)


class TestApplyPooledPercentileQdm:
    # Model reference (simh) and target year (simp) for one coarse cell, as (time, cell) arrays
    SIMH = np.linspace(1.0, 20.0, 400).reshape(-1, 1)
    SIMP = np.linspace(2.0, 15.0, 300).reshape(-1, 1)

    def test_observations_equal_to_the_reference_leave_the_target_year_unchanged(self):
        # Arrange
        obs = self.SIMH.copy()

        # Act
        result = apply_pooled_percentile_qdm(obs, self.SIMH, self.SIMP, cell_of_pixel=np.array([0]))

        # Assert
        np.testing.assert_allclose(result, self.SIMP, rtol=1e-6)

    def test_observations_twice_the_reference_double_the_target_year(self):
        # Arrange
        obs = 2 * self.SIMH

        # Act
        result = apply_pooled_percentile_qdm(obs, self.SIMH, self.SIMP, cell_of_pixel=np.array([0]))

        # Assert
        np.testing.assert_allclose(result, 2 * self.SIMP, rtol=1e-6)

    def test_ratio_is_capped_at_the_max_scaling_factor(self):
        # Arrange
        obs = 50 * self.SIMH

        # Act
        result = apply_pooled_percentile_qdm(obs, self.SIMH, self.SIMP, cell_of_pixel=np.array([0]),
                                             max_scaling_factor=10.0)

        # Assert
        np.testing.assert_allclose(result, 10 * self.SIMP, rtol=1e-6)

    def test_pixels_of_one_cell_keep_their_own_level(self):
        # Arrange: two pixels in coarse cell 0, the second observed 3 times as windy
        obs = np.hstack([self.SIMH, 3 * self.SIMH])

        # Act
        result = apply_pooled_percentile_qdm(obs, self.SIMH, self.SIMP, cell_of_pixel=np.array([0, 0]))

        # Assert
        np.testing.assert_allclose(result[:, 0], self.SIMP[:, 0], rtol=1e-6)
        np.testing.assert_allclose(result[:, 1], 3 * self.SIMP[:, 0], rtol=1e-6)

    def test_output_has_the_time_axis_of_the_target_year(self):
        # Arrange
        obs = self.SIMH.copy()

        # Act
        result = apply_pooled_percentile_qdm(obs, self.SIMH, self.SIMP, cell_of_pixel=np.array([0]))

        # Assert
        assert result.shape == (300, 1)
        assert result.dtype == np.float32


class TestGetSimulatedWindData:
    @staticmethod
    def _write_climate_file(folder, rcp: str) -> None:
        time = pd.date_range("2030-01-01", "2030-12-31T21:00", freq="3h")
        climate = xr.Dataset({"wind100m": (["time", "lat", "lon"], np.ones((len(time), 1, 1)))},
                             coords={"time": time, "lat": [47.0], "lon": [8.0]})
        climate.to_netcdf(folder / CLIMATE_3H_FILE_NAME.format(rcp=rcp))

    def test_requested_years_are_returned(self, tmp_path):
        # Arrange
        self._write_climate_file(tmp_path, "rcp26")

        # Act
        wind = get_simulated_wind_data("rcp26", [2030], tmp_path)

        # Assert
        assert len(wind.time) == 2920

    def test_year_missing_in_the_file_raises(self, tmp_path):
        # Arrange: the file holds only 2030
        self._write_climate_file(tmp_path, "rcp26")

        # Act & Assert
        with pytest.raises(ValueError):
            get_simulated_wind_data("rcp26", [2030, 2031], tmp_path)
