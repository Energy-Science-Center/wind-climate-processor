"""
windtopo_ridge_map.py

Draws the phase 2 test box on a DEM hillshade with the TPI ridge class, the phase 2 groups, the WindTopo mean speed
and the Wind Atlas mean speed, so that the ridge definitions can be checked by eye.

Usage (from the repository root):
    python -m experiments.windtopo_ridge_map
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from matplotlib.colors import LightSource
from rasterio.windows import from_bounds

from experiments.windtopo_ridge_hourly import LAT_RANGE, LON_RANGE

DEM = Path("data/1_inputs/dem/copernicus_glo30/Copernicus_DSM_COG_10_N46_00_E006_00_DEM.tif")
PX = Path("windtopo_correction/phase3/per_pixel_dem.csv")
OUT = Path("windtopo_correction/phase3/fig6_ridge_map.png")


def main():
    px = pd.read_csv(PX)
    with rasterio.open(DEM) as d:
        w = from_bounds(LON_RANGE[0], LAT_RANGE[0], LON_RANGE[1], LAT_RANGE[1], d.transform)
        z = d.read(1, window=w).astype(float)
        wt = d.window_transform(w)
    ext = (wt.c, wt.c + wt.a * z.shape[1], wt.f + wt.e * z.shape[0], wt.f)
    aspect = 1 / np.cos(np.radians(46.6))
    hs = LightSource(azdeg=315, altdeg=40).hillshade(z, vert_exag=2, dx=21, dy=31)

    from experiments.windtopo_ridge_speed_check import ATLAS_V  # noqa: F401  (path of the atlas file)
    fig, axs = plt.subplots(2, 2, figsize=(13, 12))
    for ax in axs.ravel():
        ax.imshow(hs, extent=ext, cmap="gray", aspect=aspect)
        ax.set_xlabel("Longitude (degE)"); ax.set_ylabel("Latitude (degN)")

    ax = axs[0, 0]
    r = px[px.tpi3 > 50]
    ax.scatter(r.lon, r.lat, s=3, c="#c0392b", alpha=.6)
    ax.set_title(f"Hillshade; red = TPI over 3 km above 50 m ({len(r)} of {len(px)} pixels)", fontsize=9)

    ax = axs[0, 1]
    for g, c, n in ((3, "#52514e", "ring 3"), (2, "#2e86c1", "ring 2"), (1, "#e67e22", "ring 1"), (0, "#c0392b", "core")):
        m = px[px.group == g]
        ax.scatter(m.lon, m.lat, s=3, c=c, alpha=.7, label=f"{n}: {len(m)}")
    ax.legend(markerscale=4, fontsize=8)
    ax.set_title("Hillshade; phase 2 groups (defined from WindTopo mean speed)", fontsize=9)

    for ax, col, t in ((axs[1, 0], "mean_speed_ms", "WindTopo mean speed at 100 m (m/s)"),
                       (axs[1, 1], "v_atlas", "Wind Atlas mean speed at 100 m (m/s)")):
        if col == "v_atlas":
            import rasterio.warp as rw
            from rasterio.warp import Resampling, reproject
            with rasterio.open("data/1_inputs/windatlas/v_mean_100m.tif") as a, rasterio.open(
                    "data/1_inputs/climate_wind/historical_1h_265m/WindTopo_windspeed_100m_res5x_mean.tif") as s:
                grid = np.full(s.shape, np.nan)
                reproject(rasterio.band(a, 1), grid, src_transform=a.transform, src_crs=a.crs, src_nodata=np.nan,
                          dst_transform=s.transform, dst_crs=s.crs, dst_nodata=np.nan, resampling=Resampling.average)
                tr = s.transform
            rows = np.floor((px.lat - tr.f) / tr.e).astype(int)
            cols = np.floor((px.lon - tr.c) / tr.a).astype(int)
            vals = grid[rows, cols]
        else:
            vals = px[col].to_numpy()
        sc = ax.scatter(px.lon, px.lat, s=3, c=vals, cmap="viridis", vmin=2, vmax=9, alpha=.85)
        fig.colorbar(sc, ax=ax, shrink=.7, label="Mean speed (m/s)")
        ax.set_title(t, fontsize=9)
    fig.suptitle("Test box, 3901 valid WindTopo pixels of about 265 m; Copernicus 30 m DEM hillshade", fontsize=10)
    fig.savefig(OUT, dpi=130, bbox_inches="tight"); plt.close(fig)


if __name__ == "__main__":
    main()
