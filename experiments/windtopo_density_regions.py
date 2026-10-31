"""
windtopo_density_regions.py

Repeats the air density test on five boxes of about 25 km in different regions of Switzerland (hourly WindTopo 2016,
E-92/2350 curve, density correction D = speed times (rho / rho0)^(1/3) with the standard-atmosphere density at the
pixel elevation), and compares WindTopo with the Wind Atlas mean speed and mean CF by elevation band.

Usage (from the repository root):
    python -m experiments.windtopo_density_regions
"""

import logging
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import Resampling, reproject

from climate_to_nexus.power_curves import compute_smooth_power_curve
from experiments.windtopo_density_check import density_ratio
from experiments.windtopo_ridge_correction_test import make_cf_fn
from experiments.windtopo_ridge_hourly import TURBINE, WT_NC, WT_TIF, load_box, md_table

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
log = logging.getLogger(__name__)

DEM_DIR = Path("data/1_inputs/dem/copernicus_glo30")
ATLAS_V = Path("data/1_inputs/windatlas/v_mean_100m.tif")
ATLAS_CF = Path("data/2_intermediate_files/wind/wind-atlas/cf_mean/climate_cf_mean_wind_atlas_resampled.tif")
OUT = Path("windtopo_correction/phase3/density_regions")
BOXES = {  # name: (lat range, lon range), degrees
    "Jura (phase 2 box)": ((46.466, 46.723), (6.127, 6.469)),
    "Jura north (Chasseral area)": ((47.00, 47.25), (7.00, 7.40)),
    "Valais / Bernese Alps": ((46.10, 46.35), (7.70, 8.10)),
    "Gotthard / Urseren": ((46.50, 46.75), (8.45, 8.85)),
    "Graubunden": ((46.60, 46.85), (9.10, 9.50)),
}
BANDS = [0, 800, 1200, 1600, 2000, 4000]
BAND_LABELS = ["< 800", "800-1200", "1200-1600", "1600-2000", "> 2000"]


def on_windtopo_grid(files):
    """Raster files averaged onto the WindTopo grid; later files fill the NaN of earlier ones."""
    with rasterio.open(WT_TIF) as s:
        tr, crs, shape = s.transform, s.crs, s.shape
    grid = np.full(shape, np.nan)
    for f in files:
        tmp = np.full(shape, np.nan)
        with rasterio.open(f) as a:
            reproject(rasterio.band(a, 1), tmp, src_transform=a.transform, src_crs=a.crs, src_nodata=a.nodata,
                      dst_transform=tr, dst_crs=crs, dst_nodata=np.nan, resampling=Resampling.average)
        grid = np.where(np.isnan(grid), tmp, grid)
    return grid, tr


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cf_mean = make_cf_fn(compute_smooth_power_curve(TURBINE))
    elev_grid, tr = on_windtopo_grid(sorted(DEM_DIR.glob("*.tif")))
    v_grid, _ = on_windtopo_grid([ATLAS_V])
    cf_grid, _ = on_windtopo_grid([ATLAS_CF])

    frames = []
    for name, (la, lo) in BOXES.items():
        log.info(f"Loading {name}")
        ws, lat, lon = load_box(WT_NC, la, lo)
        rows = np.floor((lat - tr.f) / tr.e).astype(int)
        cols = np.floor((lon - tr.c) / tr.a).astype(int)
        elev = elev_grid[rows, cols]
        rr = density_ratio(elev)
        d = pd.DataFrame(dict(box=name, lat=lat, lon=lon, elev_m=elev, rho_ratio=rr, cf_std=cf_mean(ws),
                              cf_density=cf_mean(ws * (rr ** (1 / 3)).astype(np.float32)), v_wt=ws.mean(0),
                              v_atlas=v_grid[rows, cols], cf_atlas=cf_grid[rows, cols]))
        frames.append(d)
        del ws
    px = pd.concat(frames, ignore_index=True)
    px = px[np.isfinite(px.elev_m)]
    px["band"] = pd.cut(px.elev_m, BANDS, labels=BAND_LABELS)
    px.to_csv(OUT / "per_pixel.csv", index=False)

    per_box = px.groupby("box", sort=False).agg(
        n=("cf_std", "size"), elev_min=("elev_m", "min"), elev_median=("elev_m", "median"), elev_max=("elev_m", "max"),
        rho_over_rho0=("rho_ratio", "median"), cf_std=("cf_std", "median"), cf_density=("cf_density", "median"),
        max_cf_std=("cf_std", "max"), max_cf_density=("cf_density", "max")).reset_index()
    per_box["change in median CF (%)"] = (per_box.cf_density / per_box.cf_std - 1) * 100
    per_box["pixels > 0.30 without / with D"] = [
        f"{int((px[px.box == b].cf_std > .30).sum())} / {int((px[px.box == b].cf_density > .30).sum())}" for b in per_box.box]

    def band_table(d):
        g = d.groupby("band", observed=True)
        t = g.agg(n=("cf_std", "size"), rho_over_rho0=("rho_ratio", "median"), cf_std=("cf_std", "median"),
                  cf_density=("cf_density", "median"), v_wt=("v_wt", "median"), v_atlas=("v_atlas", "median"),
                  cf_atlas=("cf_atlas", "median")).reset_index()
        t["change in median CF (%)"] = (t.cf_density / t.cf_std - 1) * 100
        t["speed WindTopo / atlas"] = t.v_wt / t.v_atlas
        t["CF WindTopo / atlas, standard"] = t.cf_std / t.cf_atlas
        t["CF WindTopo / atlas, with D"] = t.cf_density / t.cf_atlas
        t["band"] = t.band.astype(str)
        return t

    pooled = band_table(px)
    per_box_band = []
    for b in BOXES:
        t = band_table(px[px.box == b])
        t = t[t.n >= 30][["band", "n", "speed WindTopo / atlas", "CF WindTopo / atlas, standard", "CF WindTopo / atlas, with D"]]
        t.insert(0, "box", b)
        per_box_band.append(t)
    per_box_band = pd.concat(per_box_band)

    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5))
    axs[0].scatter(px.elev_m, (px.cf_density / px.cf_std.where(px.cf_std > 0.02) - 1) * 100, s=1, c="#52514e", alpha=.4)
    axs[0].set_xlabel("Pixel elevation (m)"); axs[0].set_ylabel("Change of mean CF by density correction (%)")
    axs[0].set_title("Pixels with mean CF above 0.02 in the five boxes", fontsize=9)
    for b in BOXES:
        t = per_box_band[per_box_band.box == b]
        axs[1].plot(range(len(t)), t["speed WindTopo / atlas"], "o-", label=b)
        axs[1].set_xticks(range(len(BAND_LABELS)))
    axs[1].set_xticklabels(BAND_LABELS, fontsize=8)
    axs[1].set_xlabel("Elevation band (m); boxes with at least 30 pixels per band, band index along the x axis")
    axs[1].set_ylabel("Median WindTopo / Wind Atlas mean speed (-)")
    axs[1].axhline(1, c="k", lw=.5); axs[1].legend(fontsize=7)
    fig.savefig(OUT / "fig_density_regions.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    md = [
        "# Air density test on five regions",
        "",
        f"Area: five boxes of about 25 km x 25 km ({len(px)} valid WindTopo pixels of about 265 m in total). WindTopo hourly 2016, {TURBINE}. "
        "D = hourly speed times (rho / rho0)^(1/3), rho from the standard atmosphere at the pixel elevation (Copernicus 30 m DEM), rho0 = 1.225 kg/m3. "
        "CF (-) = mean CF of the pixel; speeds in m/s; medians per box or band. Percentages refer to the median mean CF without D in the same group. "
        "Wind Atlas speed is the mean speed at 100 m (m/s); Wind Atlas CF is the mean CF (-) of an unstated turbine type. "
        "Both are averaged onto the WindTopo grid.",
        "",
        "## Per box",
        "",
        md_table(per_box),
        "",
        "## All boxes by elevation band (m)",
        "",
        md_table(pooled),
        "",
        "## Speed and CF ratio to the Wind Atlas per box and band (bands with at least 30 pixels)",
        "",
        md_table(per_box_band),
    ]
    (OUT / "summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
