"""
Turbine power curves and the wind speed to capacity factor lookup.

Author: Yann Yasser Haddad (integrated by Jara Spaete)
"""

from pathlib import Path
import numpy as np
import pandas as pd
import windpowerlib
import windpowerlib.power_curves as pc
from windpowerlib.data import store_turbine_data_from_oedb
import xarray as xr

# Power curves (W) and nominal powers of the Swiss turbine types, copied from the OpenEnergy
# database turbine library through windpowerlib 0.2.2 on 2026-10-23. Stored here so that results do
# not change when the online library changes and runs need no internet access.
POWER_CURVE_DATA_DIR = Path(__file__).parent / "power_curve_data"
POWER_CURVES_FILE = POWER_CURVE_DATA_DIR / "power_curves.csv"
NOMINAL_POWER_FILE = POWER_CURVE_DATA_DIR / "nominal_power.csv"
WATTS_PER_MEGAWATT = 1e6


def read_power_curve(turbine_type: str) -> pd.DataFrame:
    """Return the stored power curve of one turbine type: columns wind_speed_ms and power_w."""
    curves = pd.read_csv(POWER_CURVES_FILE)
    curve = curves[curves["turbine_type"] == turbine_type]
    if curve.empty:
        raise ValueError(f"No power curve stored for turbine type '{turbine_type}'. "
                         f"Available: {sorted(curves['turbine_type'].unique())}")
    return curve[["wind_speed_ms", "power_w"]].reset_index(drop=True)


def read_nominal_power_mw(turbine_type: str) -> float:
    """Return the stored nominal power of one turbine type (MW)."""
    nominal = pd.read_csv(NOMINAL_POWER_FILE)
    row = nominal[nominal["turbine_type"] == turbine_type]
    if row.empty:
        raise ValueError(f"No nominal power stored for turbine type '{turbine_type}'")
    return float(row["nominal_power_w"].iloc[0]) / WATTS_PER_MEGAWATT


def check_turbine_capacity(turbine_type: str, turbine_capacity_mw: float) -> None:
    """Raise if turbine_capacity_mw differs from the nominal power of turbine_type."""
    nominal_mw = read_nominal_power_mw(turbine_type)
    if abs(nominal_mw - turbine_capacity_mw) > 1e-9:
        raise ValueError(f"turbine_capacity_mw = {turbine_capacity_mw} MW does not match the nominal power "
                         f"{nominal_mw} MW of turbine_type '{turbine_type}'")


def cubic_spline_interpol(power: pd.DataFrame) -> pd.DataFrame:
    """
    Perform cubic spline interpolation on a power curve to a resolution of 0.1 m/s.

    Parameters
    ----------
    power : pd.DataFrame
        DataFrame with wind speed as the index and power generation as the value.

    Returns
    -------
    pd.DataFrame
        Interpolated power curve with wind speed index at 0.1 m/s resolution.
    """
    # Define the interpolation range
    start, end = power.first_valid_index(), power.last_valid_index()
    new_index = np.arange(start, end + 0.01, 0.01)

    # Reindex and interpolate
    power = power.reindex(new_index, tolerance=1e-7, method="nearest")
    power = power.interpolate(method="spline", order=3, s=0)

    # Round the index for consistency
    power.index = np.round(power.index, decimals=2)
    return power


def get_turbine_data() -> pd.DataFrame:
    """Return windpowerlib's local turbine library with power curves; downloads it if it is missing.

    Used only by modules/test_files/export_power_curve.py; the pipeline reads read_power_curve().
    """
    windpowerlib_path = Path(windpowerlib.__file__).parent
    turbine_data_path = windpowerlib_path / "oedb"
    if turbine_data_path.exists():
        turbine_data = pd.read_csv(turbine_data_path / "turbine_data.csv")
        power_curve = pd.read_csv(turbine_data_path / "power_curves.csv")
        power_curve_values = power_curve.iloc[:, 1:].apply(
            lambda row: [float(x) for x in row if pd.notnull(x)]
            if any(pd.notnull(row))
            else None,
            axis=1,
        )
        # For each row, get a list of column names where the value is not None
        power_curve["power_curve_wind_speeds"] = power_curve.iloc[:, 1:].apply(
            lambda row: [
                float(col) for col in power_curve.columns[1:] if pd.notnull(row[col])
            ],
            axis=1,
        )
        power_curve["power_curve_values"] = power_curve_values
        turbine_data = pd.merge(
            turbine_data,
            power_curve[
                ["turbine_type", "power_curve_wind_speeds", "power_curve_values"]
            ],
            on="turbine_type",
            how="left",
        )
        power_coefficient_curve = pd.read_csv(
            turbine_data_path / "power_coefficient_curves.csv"
        )
        power_coefficient_curve_values = power_coefficient_curve.iloc[:, 1:].apply(
            lambda row: [float(x) for x in row if pd.notnull(x)]
            if any(pd.notnull(row))
            else None,
            axis=1,
        )
        # For each row, get a list of column names where the value is not None
        power_coefficient_curve["power_coefficient_curve_wind_speeds"] = (
            power_coefficient_curve.iloc[:, 1:].apply(
                lambda row: [
                    float(col)
                    for col in power_coefficient_curve.columns[1:]
                    if pd.notnull(row[col])
                ],
                axis=1,
            )
        )
        power_coefficient_curve["power_coefficient_curve_values"] = (
            power_coefficient_curve_values
        )
        turbine_data = pd.merge(
            turbine_data,
            power_coefficient_curve[
                [
                    "turbine_type",
                    "power_coefficient_curve_wind_speeds",
                    "power_coefficient_curve_values",
                ]
            ],
            on="turbine_type",
            how="left",
        )

    else:
        turbine_data = store_turbine_data_from_oedb()
    return turbine_data


def compute_smooth_power_curve(turbine_type: str) -> pd.DataFrame:
    """
    Compute a smoothed power curve for a given turbine type.
    This function reads the stored power curve of the turbine type (see read_power_curve),
    normalizes it, and applies smoothing using a turbulence intensity method. The smoothed power curve is then interpolated using cubic spline interpolation.

    Parameters
    ----------
    turbine_type : str
        The type of turbine for which the smoothed power curve is to be computed.

    Returns
    -------
    pd.DataFrame
        A DataFrame containing the smoothed power curve with wind speeds as the index
        and corresponding normalized power values.

    Raises
    ------
    ValueError
        If no power curve is stored for the turbine type.

    Notes
    -----
    - The turbulence intensity used for smoothing is based on Equation 3-13 in Knorr (2016).
    - The power curve values are normalized by dividing by the maximum value.

    References
    ----------
    Knorr, K. (2016). "Wind Turbine Power Curve Modeling and Analysis."
    """

    power_curve = read_power_curve(turbine_type)
    wind_speeds = power_curve["wind_speed_ms"].to_numpy()
    normalised_power = power_curve["power_w"].to_numpy() / power_curve["power_w"].max()
    power_curve_smoothed = pc.smooth_power_curve(
        pd.Series(wind_speeds),
        pd.Series(normalised_power),
        standard_deviation_method="turbulence_intensity",
        turbulence_intensity=0.1246,  # turbulence intensity taken from eq. 3-13 in Knorr (2016)
    )

    power_curve_smoothed = power_curve_smoothed.set_index("wind_speed")
    power_curve_smoothed = cubic_spline_interpol(power_curve_smoothed)
    power_curve_smoothed[power_curve_smoothed < 0] = 0

    return power_curve_smoothed.rename(
        columns={"value": turbine_type.replace("/", "_")}
    )


def compute_power_law_exponent(
    wind_speed_h1: xr.DataArray,
    wind_speed_h2: xr.DataArray,
    height_h1: float,
    height_h2: float,
) -> xr.DataArray:
    """
    Compute the power law exponent for wind speed at two different heights.

    Parameters
    ----------
    wind_speed_h1 : xr.DataArray
        Wind speed at height h1.
    wind_speed_h2 : xr.DataArray
        Wind speed at height h2.
    height_h1 : float
        Height h1 in meters.
    height_h2 : float
        Height h2 in meters.

    Returns
    -------
    xr.DataArray
        Power law exponent for the wind speed at the two heights.
    """
    return np.log(wind_speed_h2 / wind_speed_h1) / np.log(height_h2 / height_h1)


def extrapolate_wind_speed(
    wind_speed: xr.DataArray,
    original_height: float,
    target_height: float,
    exponent: xr.DataArray,
) -> xr.DataArray:
    """
    Extrapolate wind speed from one height to another using the power law.

    Parameters
    ----------
    wind_speed : xr.DataArray
        Wind speed at the original height.
    original_height : float
        Original height in meters.
    target_height : float
        Target height in meters.
    exponent : xr.DataArray
        Power law exponent.

    Returns
    -------
    xr.DataArray
        Extrapolated wind speed at the target height.
    """
    return wind_speed * (target_height / original_height) ** exponent


def get_capacity_factor(wind_speed: np.ndarray, power_curve: pd.Series, step: float) -> np.ndarray:
    """Return the capacity factor (0-1) of each wind speed (m/s) from a normalised power curve table.

    power_curve is indexed by wind speed in steps of `step` m/s; speeds outside the table give 0
    (below cut-in, above cut-out), NaN stays NaN.
    """
    power_table = power_curve.values
    min_ws = power_curve.index.min()
    max_ws = power_curve.index.max()
    nan_mask = ~np.isfinite(wind_speed)
    ws_safe = np.where(nan_mask, 0.0, wind_speed)
    idx = ((ws_safe - min_ws) / step).astype(int)
    idx = np.clip(idx, 0, len(power_table) - 1)
    power = power_table[idx]
    power[(ws_safe < min_ws) | (ws_safe > max_ws)] = 0.0
    power[nan_mask] = np.nan
    return power


def compute_wind_power(
    wind_speed: xr.DataArray,
    power_curve: pd.Series,
    turbine_type: str,
    step: float = 0.01,
    parallelized: bool = True,
) -> xr.DataArray:
    """
    Compute normalized power output using a precomputed power curve and wind speed data.
    Uses xarray.map_blocks for high-performance Dask execution.
    """
    def blockwise_lookup(ws_block: np.ndarray) -> np.ndarray:
        """Capacity factor of one block of wind speeds."""
        return get_capacity_factor(ws_block, power_curve, step)

    # Wrap the blockwise function to make it xarray-compatible
    def xr_blockwise_lookup(ws_block: xr.DataArray) -> xr.DataArray:
        """blockwise_lookup applied to one Dask block of a DataArray."""
        result = xr.apply_ufunc(
            blockwise_lookup,
            ws_block,
            dask="allowed" if parallelized else "forbidden",
            output_dtypes=[float],
        )
        return result

    # Apply to all chunks
    wind_power = xr.map_blocks(xr_blockwise_lookup, wind_speed)

    # Assign name and copy metadata
    wind_power.name = turbine_type

    return wind_power
