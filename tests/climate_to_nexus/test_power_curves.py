import numpy as np
import pandas as pd
import pytest
import xarray as xr

from climate_to_nexus.power_curves import check_turbine_capacity, compute_wind_power, read_power_curve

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
