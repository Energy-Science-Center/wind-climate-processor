"""
Export the raw power curve for a given turbine type to CSV.

Uses get_turbine_data() from climate_to_nexus.power_curves (reads local windpowerlib
oedb cache, falls back to fetching from OpenEnergy DB).

Output: modules/test_files/power_curve_<turbine_type>.csv
  Columns: wind_speed [m/s], power_kW
"""

import sys
from pathlib import Path
import numpy as np
import pandas as pd

# Make wind_turbine_utils importable from repo root
sys.path.insert(0, str(Path(__file__).parent.parent.parent))
from climate_to_nexus.power_curves import get_turbine_data

# =============================================================================
TURBINE_TYPE = "E-92/2350"
OUTPUT_DIR   = Path(__file__).parent
# =============================================================================


def main():
    print(f"Loading turbine data …")
    df = get_turbine_data()

    row = df.loc[df["turbine_type"] == TURBINE_TYPE]
    if row.empty:
        raise ValueError(f"Turbine type '{TURBINE_TYPE}' not found. "
                         f"Available: {df['turbine_type'].tolist()}")

    row = row.iloc[0]
    wind_speeds = np.array(row["power_curve_wind_speeds"])
    power_values = np.array(row["power_curve_values"])      # values in kW

    df_curve = pd.DataFrame({
        "wind_speed": wind_speeds,
        "power_kW":   power_values,
    })

    safe_name = TURBINE_TYPE.replace("/", "_")
    out_path = OUTPUT_DIR / f"power_curve_{safe_name}.csv"
    df_curve.to_csv(out_path, index=False)

    print(f"Turbine:    {TURBINE_TYPE}")
    print(f"Cut-in:     {wind_speeds[power_values > 0].min():.1f} m/s")
    print(f"Rated:      {power_values.max():.0f} kW  at  "
          f"{wind_speeds[power_values == power_values.max()].min():.1f} m/s")
    print(f"Cut-out:    {wind_speeds.max():.1f} m/s")
    print(f"Saved →     {out_path}")


if __name__ == "__main__":
    main()
