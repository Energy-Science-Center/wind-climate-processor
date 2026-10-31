"""
windtopo_density_windpowerlib.py

Compares density corrections of the mean CF on the five region boxes: fixed exponent 1/3 on the ground elevation
(earlier test), fixed exponent 1/3 on the hub altitude, and the windpowerlib power curve density correction
(Svenningsen, speed-dependent exponent) on the hub altitude. Hub altitude = DEM elevation + hub height.

Usage (from the repository root):
    python -m experiments.windtopo_density_windpowerlib
"""

import logging
from pathlib import Path

import numpy as np
import pandas as pd
from windpowerlib.power_output import power_curve_density_correction

from climate_to_nexus.power_curves import compute_smooth_power_curve
from experiments.windtopo_density_check import density_ratio
from experiments.windtopo_density_regions import ATLAS_V, BANDS, BAND_LABELS, BOXES, DEM_DIR, on_windtopo_grid
from experiments.windtopo_ridge_correction_test import make_cf_fn
from experiments.windtopo_ridge_hourly import TURBINE, WT_NC, load_box, md_table

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
log = logging.getLogger(__name__)

OUT = Path("windtopo_correction/phase3/density_windpowerlib")
HUB_HEIGHT_M = 100.0
RHO0 = 1.225           # kg/m3, reference density of windpowerlib power curves
ALT_STEP_M = 25.0      # altitude class width for the density corrected curves


def site_curve(v_std, rho):
    """Wind speeds (m/s) of a power curve with standard speeds v_std shifted to the air density rho (kg/m3)."""
    return v_std * (RHO0 / rho) ** np.interp(v_std, [7.5, 12.5], [1 / 3, 2 / 3])


def cf_density_corrected(ws, alt_m, curve):
    """Mean CF per pixel of the (time, pixel) speeds with the windpowerlib density correction at altitude alt_m."""
    v_std, p_std = curve.index.to_numpy(), curve.iloc[:, 0].to_numpy()
    cls = np.round(alt_m / ALT_STEP_M).astype(int)
    out = np.empty(ws.shape[1])
    for c in np.unique(cls):
        m = cls == c
        rho = RHO0 * density_ratio(c * ALT_STEP_M)
        out[m] = np.interp(ws[:, m], site_curve(v_std, rho), p_std, left=0, right=0).mean(0)
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    curve = compute_smooth_power_curve(TURBINE)
    cf_mean = make_cf_fn(curve)

    # the own interpolation reproduces windpowerlib's function
    rng = np.random.default_rng(0)
    v = rng.uniform(0, 30, 2000)
    rho_test = RHO0 * density_ratio(1500 + HUB_HEIGHT_M)
    ref = power_curve_density_correction(v, curve.index.to_numpy(), curve.iloc[:, 0].to_numpy(), np.full(v.size, rho_test))
    mine = np.interp(v, site_curve(curve.index.to_numpy(), rho_test), curve.iloc[:, 0].to_numpy(), left=0, right=0)
    check = f"Maximum absolute difference to windpowerlib.power_curve_density_correction on 2000 speeds at 1600 m: {np.abs(ref - mine).max():.2e}"
    log.info(check)

    elev_grid, tr = on_windtopo_grid(sorted(DEM_DIR.glob("*.tif")))
    v_grid, _ = on_windtopo_grid([ATLAS_V])
    frames = []
    for name, (la, lo) in BOXES.items():
        log.info(f"Loading {name}")
        ws, lat, lon = load_box(WT_NC, la, lo)
        rows = np.floor((lat - tr.f) / tr.e).astype(int)
        cols = np.floor((lon - tr.c) / tr.a).astype(int)
        elev = elev_grid[rows, cols]
        ok = np.isfinite(elev)
        ws, elev = ws[:, ok], elev[ok]
        hub = elev + HUB_HEIGHT_M
        d = pd.DataFrame(dict(
            box=name, elev_m=elev, v_atlas=v_grid[rows, cols][ok], v_wt=ws.mean(0), cf_std=cf_mean(ws),
            cf_third_ground=cf_mean(ws * (density_ratio(elev) ** (1 / 3)).astype(np.float32)),
            cf_third_hub=cf_mean(ws * (density_ratio(hub) ** (1 / 3)).astype(np.float32)),
            cf_wpl_hub=cf_density_corrected(ws, hub, curve)))
        frames.append(d)
        del ws
    px = pd.concat(frames, ignore_index=True)
    px["band"] = pd.cut(px.elev_m, BANDS, labels=BAND_LABELS)
    px.to_csv(OUT / "per_pixel.csv", index=False)

    cols = ["cf_std", "cf_third_ground", "cf_third_hub", "cf_wpl_hub"]

    def table(by):
        g = px.groupby(by, sort=False, observed=True)
        t = g.agg(n=("cf_std", "size"), **{c: (c, "median") for c in cols}).reset_index()
        for c in cols[1:]:
            t[f"change {c} (%)"] = (t[c] / t.cf_std - 1) * 100
        t["windpowerlib vs 1/3 at hub (%)"] = (t.cf_wpl_hub / t.cf_third_hub - 1) * 100
        t[by] = t[by].astype(str)
        return t

    above = pd.DataFrame({b: {c: int((px[px.box == b][c] > .30).sum()) for c in cols} for b in BOXES}).T.reset_index(names="box")
    above["n"] = [int((px.box == b).sum()) for b in BOXES]
    pixel_diff = (px.cf_wpl_hub / px.cf_third_hub.where(px.cf_third_hub > 0.02) - 1) * 100

    md = [
        "# Density corrections compared: fixed exponent 1/3 and windpowerlib",
        "",
        f"Area: five boxes of about 25 km x 25 km ({len(px)} valid WindTopo pixels of about 265 m), WindTopo hourly 2016, {TURBINE}, smoothed curve. "
        f"Altitude: Copernicus 30 m DEM averaged to the pixel; hub altitude = elevation + {HUB_HEIGHT_M:.0f} m. Density: standard atmosphere, "
        f"reference {RHO0} kg/m3. Columns: cf_std = no correction; cf_third_ground = speed x (rho/rho0)^(1/3) at the ground elevation; "
        "cf_third_hub = the same at the hub altitude; cf_wpl_hub = windpowerlib density correction of the power curve at the hub altitude, "
        f"evaluated per altitude class of {ALT_STEP_M:.0f} m. CF (-) = mean CF of the pixel, medians per group; percentages refer to the median "
        "mean CF without correction, the last column to cf_third_hub.",
        "",
        check,
        "",
        "## Per box",
        "",
        md_table(table("box")),
        "",
        "## All boxes by elevation band (m)",
        "",
        md_table(table("band")),
        "",
        "## Pixels with mean CF above 0.30",
        "",
        md_table(above),
        "",
        f"Per pixel, windpowerlib vs 1/3 at hub (pixels with cf_third_hub above 0.02): median {pixel_diff.median():.2f} %, "
        f"5th to 95th percentile {pixel_diff.quantile(.05):.2f} to {pixel_diff.quantile(.95):.2f} %.",
    ]
    (OUT / "summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
