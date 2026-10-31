import numpy as np
import pandas as pd
import pytest
import xarray as xr

from climate_to_nexus.power_curves import (check_turbine_capacity, compress_mean_capacity_factor, compute_wind_power,
                                           get_capacity_factor, get_cf_cap_scale, get_density_corrected_curve,
                                           get_mean_capacity_factor, read_power_curve)

# Synthetic normalised power curve on the 0.01 m/s grid: 0 at 3 m/s, linear to 1 at 13 m/s, 1 up to 25 m/s
WIND_SPEEDS = np.round(np.arange(3.0, 25.0 + 0.001, 0.01), 2)
POWER_CURVE = pd.Series(np.clip((WIND_SPEEDS - 3.0) / 10.0, 0.0, 1.0), index=WIND_SPEEDS)


def _capacity_factor(wind_speeds: list[float]) -> np.ndarray:
    wind = xr.DataArray(np.array(wind_speeds, dtype=float), dims=["time"])
    return compute_wind_power(wind, POWER_CURVE, "test_turbine", step=0.01).values


class TestComputeWindPower:
    @pytest.mark.parametrize(
        "wind_speed, expected",
        [
            (2.0, 0.0),    # below the first wind speed of the curve
            (3.0, 0.0),    # cut-in
            (20.0, 1.0),   # rated
            (25.0, 1.0),   # last point of the curve
            (30.0, 0.0),   # above the last point: cut-out
        ],
    )
    def test_capacity_factor_at_characteristic_wind_speeds(self, wind_speed, expected):
        # Act
        result = _capacity_factor([wind_speed])

        # Assert
        assert result[0] == pytest.approx(expected)

    def test_wind_speed_on_the_ramp_is_read_from_the_table(self):
        # Act
        result = _capacity_factor([8.0])

        # Assert: half way up the ramp, within one table step (0.001 CF)
        assert result[0] == pytest.approx(0.5, abs=0.0011)

    def test_missing_wind_speed_stays_missing(self):
        # Act
        result = _capacity_factor([np.nan])

        # Assert
        assert np.isnan(result[0])


class TestReadPowerCurve:
    def test_stored_curve_of_the_e92_rises_to_its_nominal_power(self):
        # Act
        curve = read_power_curve("E-92/2350")

        # Assert: Enercon E-92, 2.35 MW
        assert curve["power_w"].max() == 2_350_000
        assert curve["wind_speed_ms"].is_monotonic_increasing

    def test_unknown_turbine_type_raises(self):
        # Act & Assert
        with pytest.raises(ValueError):
            read_power_curve("any_unknown_turbine")


class TestCheckTurbineCapacity:
    def test_matching_capacity_passes(self):
        # Act & Assert: no exception
        check_turbine_capacity("E-92/2350", 2.35)

    def test_capacity_of_another_turbine_raises(self):
        # Act & Assert: 2.35 MW is the E-92, not the V112 (3.3 MW)
        with pytest.raises(ValueError):
            check_turbine_capacity("V112/3300", 2.35)


class TestDensityCorrection:
    def test_curve_at_sea_level_is_unchanged(self):
        # Act
        corrected = get_density_corrected_curve(POWER_CURVE, 0.0)

        # Assert
        np.testing.assert_allclose(corrected.to_numpy(), POWER_CURVE.to_numpy(), atol=1e-12)

    def test_curve_at_altitude_is_lower_and_within_0_and_1(self):
        # Act
        corrected = get_density_corrected_curve(POWER_CURVE, 1600.0)

        # Assert
        assert (corrected <= POWER_CURVE + 1e-12).all()
        assert corrected.max() <= 1.0 and corrected.min() >= 0.0
        assert corrected.sum() < POWER_CURVE.sum()

    def test_mean_capacity_factor_at_sea_level_equals_the_plain_mean(self):
        # Arrange
        speeds = np.array([[5.0, 9.0], [11.0, 4.0], [14.0, 8.0]])

        # Act
        mean_cf = get_mean_capacity_factor(speeds, np.array([0.0, 0.0]), POWER_CURVE, step=0.01)

        # Assert
        np.testing.assert_allclose(mean_cf, get_capacity_factor(speeds, POWER_CURVE, 0.01).mean(axis=0))

    def test_mean_capacity_factor_is_lower_at_altitude(self):
        # Arrange
        speeds = np.full((4, 2), 8.0)

        # Act
        mean_cf = get_mean_capacity_factor(speeds, np.array([0.0, 1700.0]), POWER_CURVE, step=0.01)

        # Assert
        assert 0.0 < mean_cf[1] < mean_cf[0] <= 1.0

    def test_pixel_without_altitude_gives_nan(self):
        # Act
        mean_cf = get_mean_capacity_factor(np.full((3, 2), 8.0), np.array([100.0, np.nan]), POWER_CURVE, step=0.01)

        # Assert
        assert np.isfinite(mean_cf[0]) and np.isnan(mean_cf[1])


class TestCfCapScale:
    THRESHOLD, CAP = 0.25, 0.30

    def test_mean_cf_up_to_the_threshold_is_unchanged(self):
        # Arrange
        mean_cf = np.array([0.0, 0.1, 0.25])

        # Act
        compressed = compress_mean_capacity_factor(mean_cf, self.THRESHOLD, self.CAP)

        # Assert
        np.testing.assert_array_equal(compressed, mean_cf)

    def test_high_mean_cf_stays_below_the_cap_and_keeps_its_order(self):
        # Act
        compressed = compress_mean_capacity_factor(np.array([0.26, 0.35, 0.6, 1.0]), self.THRESHOLD, self.CAP)

        # Assert
        assert (compressed < self.CAP).all() and (compressed > self.THRESHOLD).all()
        assert (np.diff(compressed) > 0).all()

    def test_scale_is_one_up_to_the_threshold_and_below_one_above(self):
        # Act
        scale = get_cf_cap_scale(np.array([0.0, 0.2, 0.25, 0.4]), self.THRESHOLD, self.CAP)

        # Assert
        np.testing.assert_array_equal(scale[:3], 1.0)
        assert 0.0 < scale[3] < 1.0

    def test_scale_times_mean_cf_is_the_compressed_value(self):
        # Arrange
        mean_cf = np.array([0.3, 0.5])

        # Act
        scale = get_cf_cap_scale(mean_cf, self.THRESHOLD, self.CAP)

        # Assert
        np.testing.assert_allclose(scale * mean_cf, compress_mean_capacity_factor(mean_cf, self.THRESHOLD, self.CAP))

    def test_nan_pixel_stays_nan(self):
        # Act
        scale = get_cf_cap_scale(np.array([np.nan, 0.4]), self.THRESHOLD, self.CAP)

        # Assert
        assert np.isnan(scale[0]) and np.isfinite(scale[1])
