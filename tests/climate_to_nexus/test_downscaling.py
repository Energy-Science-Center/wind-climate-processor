import numpy as np
import pandas as pd
import pytest
import xarray as xr

from climate_to_nexus.constants import WIND_SPEED_VARIABLE
from climate_to_nexus.downscaling import (
    drop_feb29,
    apply_pooled_percentile_qdm,
    get_model_at_pixels,
    get_pixel_cell_mapping,
    get_simulated_wind_data,
    get_valid_pixels,
    interpolate_to_hourly,
    write_downscaled_year,
)


def _hourly_series(year: int) -> xr.DataArray:
    time = pd.date_range(f"{year}-01-01", f"{year}-12-31T23:00", freq="h")
    return xr.DataArray(np.arange(len(time), dtype=float), coords={"time": time}, dims=["time"])


class TestDropFeb29:
    def test_leap_year_loses_the_24_hours_of_29_february(self):
        # Arrange
        hourly = _hourly_series(2016)

        # Act
        result = drop_feb29(hourly)

        # Assert
        assert len(result) == 8760
        assert not ((result.time.dt.month == 2) & (result.time.dt.day == 29)).any()

    def test_non_leap_year_is_unchanged(self):
        # Arrange
        hourly = _hourly_series(2030)

        # Act
        result = drop_feb29(hourly)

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
    def _write_climate_file(folder, rcp: str):
        time = pd.date_range("2030-01-01", "2030-12-31T21:00", freq="3h")
        climate = xr.Dataset({"wind100m": (["time", "lat", "lon"], np.ones((len(time), 1, 1)))},
                             coords={"time": time, "lat": [47.0], "lon": [8.0]})
        path = folder / f"wind100m_TEST-RCM_TEST-GCM_r1i1p1_{rcp}.nc"
        climate.to_netcdf(path)
        return path

    def test_requested_years_are_returned(self, tmp_path):
        # Arrange
        climate_file = self._write_climate_file(tmp_path, "rcp26")

        # Act
        wind = get_simulated_wind_data([2030], climate_file)

        # Assert
        assert len(wind.time) == 2920

    def test_year_missing_in_the_file_raises(self, tmp_path):
        # Arrange: the file holds only 2030
        climate_file = self._write_climate_file(tmp_path, "rcp26")

        # Act & Assert
        with pytest.raises(ValueError):
            get_simulated_wind_data([2030, 2031], climate_file)


class TestPixelCellMapping:
    @staticmethod
    def _observations() -> xr.DataArray:
        # 2 x 3 WindTopo pixels, 2 hours; the pixel at (lat 47.0, lon 8.2) never has data
        values = np.ones((2, 2, 3))
        values[:, 1, 2] = np.nan
        return xr.DataArray(values, coords={"time": pd.date_range("2016-01-01", periods=2, freq="h"),
                                            "lat": [46.9, 47.0], "lon": [8.0, 8.1, 8.2]},
                            dims=["time", "lat", "lon"])

    def test_valid_pixels_get_their_nearest_model_cell(self):
        # Arrange: model cells at lon 8.0 and 8.2 (one latitude)
        observations = self._observations()

        # Act
        mapping = get_pixel_cell_mapping(observations, np.array([47.0]), np.array([8.0, 8.2]))

        # Assert: 5 valid pixels; lon 8.0 -> cell 0, lon 8.2 -> cell 1
        assert mapping.n_valid == 5
        assert list(mapping.valid_pixel_indices) == [0, 1, 2, 3, 4]
        assert list(mapping.cell_idx[[0, 2, 3]]) == [0, 1, 0]

    def test_model_values_are_copied_to_the_pixels_of_their_cell(self):
        # Arrange
        observations = self._observations()
        mapping = get_pixel_cell_mapping(observations, np.array([47.0]), np.array([8.0, 8.2]))
        model = xr.DataArray(np.array([[[5.0, 9.0]], [[6.0, 10.0]]]),
                             coords={"time": pd.date_range("2030-01-01", periods=2, freq="h"),
                                     "lat": [47.0], "lon": [8.0, 8.2]}, dims=["time", "lat", "lon"])

        # Act
        at_pixels = get_model_at_pixels(model, mapping)

        # Assert: pixels at lon 8.0 take cell 0, the pixel at lon 8.2 (row 0) cell 1
        np.testing.assert_array_equal(at_pixels.values[:, 0], [5.0, 6.0])
        np.testing.assert_array_equal(at_pixels.values[:, 2], [9.0, 10.0])

    def test_valid_pixels_of_observations_are_stacked(self):
        # Arrange
        observations = self._observations()
        mapping = get_pixel_cell_mapping(observations, np.array([47.0]), np.array([8.0, 8.2]))

        # Act
        stacked = get_valid_pixels(observations, mapping)

        # Assert
        assert stacked.shape == (2, 5)

    def test_downscaled_year_is_written_on_the_full_grid_with_nan_outside_valid_pixels(self, tmp_path):
        # Arrange: 5 valid pixels, corrected wind 1..5 m/s in both hours
        observations = self._observations()
        mapping = get_pixel_cell_mapping(observations, np.array([47.0]), np.array([8.0, 8.2]))
        corrected = np.tile(np.arange(1.0, 6.0, dtype=np.float32), (2, 1))
        out_path = tmp_path / "downscaled.nc"

        # Act
        write_downscaled_year(corrected, observations.time, observations, mapping, str(out_path))

        # Assert
        with xr.open_dataset(out_path) as ds:
            written = ds[WIND_SPEED_VARIABLE].values
        assert written.shape == (2, 2, 3)
        np.testing.assert_array_equal(written[0].ravel(), [1.0, 2.0, 3.0, 4.0, 5.0, np.nan])
