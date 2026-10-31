"""
windtopo_density_check.py

Estimates the effect of air density on the mean CF of the phase 2 test box. The hourly WindTopo speed is scaled by
(rho / rho0)^(1/3) (IEC 61400-12 density normalisation), with rho the standard-atmosphere density at the pixel
elevation and rho0 = 1.225 kg/m3, and passed through the E-92/2350 power curve.

Usage (from the repository root):
    python -m experiments.windtopo_density_check
"""

from pathlib import Path

import numpy as np
import pandas as pd

from climate_to_nexus.power_curves import compute_smooth_power_curve
from experiments.windtopo_ridge_correction_test import make_cf_fn
from experiments.windtopo_ridge_hourly import LAT_RANGE, LON_RANGE, TURBINE, WT_NC, load_box, md_table

PX = Path("windtopo_correction/phase3/per_pixel_dem.csv")
OUT = Path("windtopo_correction/phase3/density_check.md")


def density_ratio(elev_m):
    """Standard-atmosphere air density at the given elevation (m) divided by the sea-level value."""
    return (1 - 2.25577e-5 * elev_m) ** 4.2559


def main():
    ws, lat, lon = load_box(WT_NC, LAT_RANGE, LON_RANGE)
    px = pd.read_csv(PX)
    assert np.allclose(px.lat, lat) and np.allclose(px.lon, lon)
    cf_mean = make_cf_fn(compute_smooth_power_curve(TURBINE))
    rr = density_ratio(px.elev_m.to_numpy())
    px["rho_ratio"] = rr
    px["cf_std"] = cf_mean(ws)
    px["cf_density"] = cf_mean(ws * (rr ** (1 / 3)).astype(np.float32))
    px["elev_band"] = pd.cut(px.elev_m, [0, 800, 1000, 1200, 1400, 1600, 3000],
                             labels=["< 800", "800-1000", "1000-1200", "1200-1400", "1400-1600", "> 1600"])
    t = px.groupby("elev_band", observed=True).agg(
        n=("cf_std", "size"), rho_over_rho0=("rho_ratio", "median"), cf_standard=("cf_std", "median"),
        cf_density_corrected=("cf_density", "median"), max_cf_standard=("cf_std", "max"),
        max_cf_density_corrected=("cf_density", "max")).reset_index()
    t["change in median CF (%)"] = (t.cf_density_corrected / t.cf_standard - 1) * 100
    t["elev_band"] = t.elev_band.astype(str)
    md = [
        "# Air density effect on the mean CF, test box",
        "",
        f"Area: phase 2 test box, {len(px)} pixels of about 265 m, hourly WindTopo 2016, {TURBINE}. Elevation from the Copernicus 30 m DEM "
        "(m, averaged to the pixel); density from the standard atmosphere, no temperature data. Speed scaled by (rho / rho0)^(1/3). "
        "Percentages refer to the median mean CF of the same band without correction. Medians per elevation band (m).",
        "",
        md_table(t),
        "",
        f"Pixels above mean CF 0.30: {int((px.cf_std > .30).sum())} without, {int((px.cf_density > .30).sum())} with the density correction. "
        f"Maximum mean CF: {px.cf_std.max():.3f} without, {px.cf_density.max():.3f} with.",
    ]
    OUT.write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
