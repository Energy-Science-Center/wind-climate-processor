"""
windtopo_ridge_speed_check.py

Compares the WindTopo mean speed with the Wind Atlas mean speed at 100 m (v_mean_100m.tif), for all of Switzerland
and on the phase 2 test box by terrain class from the DEM. Reads only mean maps and the phase 3 per-pixel table.

Usage (from the repository root):
    python -m experiments.windtopo_ridge_speed_check
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import Resampling, reproject

from experiments.windtopo_ridge_hourly import WT_TIF, md_table

ATLAS_V = Path("data/1_inputs/windatlas/v_mean_100m.tif")
PX_DEM = Path("windtopo_correction/phase3/per_pixel_dem.csv")
OUT = Path("windtopo_correction/phase3")


def main():
    with rasterio.open(WT_TIF) as src:
        wt = src.read(1).astype(float)
        tr, crs, shape = src.transform, src.crs, src.shape
    atlas = np.full(shape, np.nan)
    with rasterio.open(ATLAS_V) as a:
        reproject(rasterio.band(a, 1), atlas, src_transform=a.transform, src_crs=a.crs, src_nodata=np.nan,
                  dst_transform=tr, dst_crs=crs, dst_nodata=np.nan, resampling=Resampling.average)
    ok = np.isfinite(wt) & np.isfinite(atlas)
    w, a = wt[ok], atlas[ok]

    bins = np.arange(0, 9.5, 1.0)
    cat = pd.cut(a, bins)
    ch = pd.DataFrame({"atlas": a, "wt": w, "bin": cat}).groupby("bin", observed=True).agg(
        n=("wt", "size"), atlas_median=("atlas", "median"), windtopo_median=("wt", "median"),
        windtopo_p90=("wt", lambda s: s.quantile(.9)), windtopo_max=("wt", "max")).reset_index()
    ch["windtopo / atlas (medians)"] = ch.windtopo_median / ch.atlas_median
    ch["bin"] = ch.bin.astype(str)

    px = pd.read_csv(PX_DEM)
    rows = np.floor((px.lat - tr.f) / tr.e).astype(int)
    cols = np.floor((px.lon - tr.c) / tr.a).astype(int)
    px["v_atlas"] = atlas[rows, cols]
    px["v_wt"] = px.mean_speed_ms
    px["terrain"] = pd.cut(px.tpi3, [-1e9, -20, 20, 50, 1e9], labels=["valley / basin (TPI3 < -20 m)", "flat / mid-slope (-20 to 20 m)",
                                                                       "upper slope (20 to 50 m)", "ridge / crest (TPI3 > 50 m)"])
    px["elev_band"] = pd.cut(px.elev_m, [0, 1100, 1300, 1500, 3000], labels=["< 1100 m", "1100-1300 m", "1300-1500 m", "> 1500 m"])

    def agg(g):
        return pd.Series({"n": len(g), "WindTopo (m/s)": g.v_wt.median(), "Wind Atlas (m/s)": g.v_atlas.median(),
                          "ratio of medians": g.v_wt.median() / g.v_atlas.median()})

    by_terrain = px.groupby("terrain", observed=True).apply(agg, include_groups=False).reset_index()
    by_terrain["terrain"] = by_terrain.terrain.astype(str)
    by_t_e = px.groupby(["elev_band", "terrain"], observed=True).apply(agg, include_groups=False).reset_index()
    by_t_e = by_t_e[by_t_e.n >= 20]
    by_t_e["elev_band"] = by_t_e.elev_band.astype(str); by_t_e["terrain"] = by_t_e.terrain.astype(str)
    px["group_name"] = px.group.map({0: "core", 1: "ring 1", 2: "ring 2", 3: "ring 3"}).fillna("beyond 10 km")
    by_group = px.groupby("group_name").apply(agg, include_groups=False).reset_index()

    fig, axs = plt.subplots(1, 2, figsize=(12, 5))
    axs[0].hexbin(a, w, gridsize=80, bins="log", cmap="Greys", mincnt=1)
    axs[0].plot([0, 9], [0, 9], "k--", lw=.7)
    axs[0].set_xlabel("Wind Atlas mean speed at 100 m (m/s), averaged onto the WindTopo grid")
    axs[0].set_ylabel("WindTopo mean speed at 100 m (m/s)")
    axs[0].set_title(f"Switzerland, {int(ok.sum())} pixels of about 265 m", fontsize=9)
    sc = axs[1].scatter(px.v_atlas, px.v_wt, s=3, c=px.tpi3, cmap="coolwarm", vmin=-100, vmax=100)
    axs[1].plot([0, 9], [0, 9], "k--", lw=.7)
    axs[1].set_xlabel("Wind Atlas mean speed (m/s)"); axs[1].set_ylabel("WindTopo mean speed (m/s)")
    axs[1].set_title("Test box, colour = TPI over 3 km (m)", fontsize=9)
    fig.colorbar(sc, ax=axs[1], label="TPI 3 km (m)")
    fig.savefig(OUT / "fig5_speed_vs_atlas.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    md = [
        "# WindTopo against the Wind Atlas mean speed at 100 m",
        "",
        "Wind Atlas: `v_mean_100m.tif` (mean speed at 100 m in m/s, 100 m grid, EPSG:2056), averaged onto the WindTopo grid. "
        "WindTopo: mean of the hourly 100 m speed 2016 (m/s). Medians per bin.",
        "",
        f"## Switzerland ({int(ok.sum())} pixels of about 265 m), by Wind Atlas mean speed",
        "",
        md_table(ch),
        "",
        "## Test box by terrain class from the DEM (TPI over 3 km, independent of the wind)",
        "",
        md_table(by_terrain),
        "",
        "## Test box by elevation band and terrain class (classes with at least 20 pixels)",
        "",
        md_table(by_t_e),
        "",
        "## Test box by phase 2 group (defined from WindTopo speed)",
        "",
        md_table(by_group),
    ]
    (OUT / "speed_check.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
