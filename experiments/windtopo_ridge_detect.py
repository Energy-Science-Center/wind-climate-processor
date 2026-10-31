"""
windtopo_ridge_detect.py

Detects crest lines on the Copernicus 30 m DEM of the phase 2 test box (multi-scale Hessian ridge detector with
non-maximum suppression across the crest), assigns each WindTopo pixel its distance to the nearest crest, and draws
three maps: elevation with the crests, Wind Atlas mean speed and WindTopo mean speed, each with crests and elevation
contours.

Usage (from the repository root):
    python -m experiments.windtopo_ridge_detect
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from matplotlib.colors import LightSource
from rasterio.warp import Resampling, reproject
from rasterio.windows import from_bounds
from scipy import ndimage
from scipy.spatial import cKDTree

from experiments.windtopo_ridge_hourly import LAT_RANGE, LON_RANGE

DEM = Path("data/1_inputs/dem/copernicus_glo30/Copernicus_DSM_COG_10_N46_00_E006_00_DEM.tif")
ATLAS_V = Path("data/1_inputs/windatlas/v_mean_100m.tif")
WT_TIF = Path("data/1_inputs/climate_wind/historical_1h_265m/WindTopo_windspeed_100m_res5x_mean.tif")
PX = Path("windtopo_correction/phase3/per_pixel_dem.csv")
OUT = Path("windtopo_correction/phase3/ridge")
SCALES_M = (100, 200, 400)     # Gaussian scales of the detector (m)
MIN_STRENGTH_M = 5.0           # scale-normalised across-crest curvature, in m of elevation
MIN_RELIEF_M = 20.0            # minimum height of a crest above the mean elevation within 1 km, in m
MIN_AREA_CELLS = 400          # shortest accepted crest segment, in 30 m cells (about 1.5 to 2 km)
KM_LAT, KM_LON = 111.2, 111.2 * np.cos(np.radians(46.6))


def detect_crests(z, dx, dy):
    """Boolean crest mask of a DEM (m) with cell sizes dx, dy (m)."""
    crest = np.zeros(z.shape, bool)
    rr, cc = np.indices(z.shape)
    for s in SCALES_M:
        sig = (s / dy, s / dx)
        zs = ndimage.gaussian_filter(z, sig)
        hxx = ndimage.gaussian_filter(z, sig, order=(0, 2)) / dx ** 2
        hyy = ndimage.gaussian_filter(z, sig, order=(2, 0)) / dy ** 2
        hxy = ndimage.gaussian_filter(z, sig, order=(1, 1)) / (dx * dy)
        lam_min = 0.5 * (hxx + hyy) - np.sqrt((0.5 * (hxx - hyy)) ** 2 + hxy ** 2)
        phi = 0.5 * np.arctan2(2 * hxy, hxx - hyy) + np.pi / 2   # direction of the most negative curvature
        step = s / 2
        a = ndimage.map_coordinates(zs, [rr + np.sin(phi) * step / dy, cc + np.cos(phi) * step / dx], order=1, mode="nearest")
        b = ndimage.map_coordinates(zs, [rr - np.sin(phi) * step / dy, cc - np.cos(phi) * step / dx], order=1, mode="nearest")
        crest |= (zs >= a) & (zs >= b) & (-lam_min * s ** 2 >= MIN_STRENGTH_M)
    r = int(round(1000 / dy))
    yy, xx = np.mgrid[-r:r + 1, -int(round(1000 / dx)):int(round(1000 / dx)) + 1]
    kern = ((yy * dy) ** 2 + (xx * dx) ** 2 <= 1000 ** 2).astype(float)
    crest &= (z - ndimage.convolve(z, kern / kern.sum(), mode="nearest")) >= MIN_RELIEF_M
    crest = ndimage.binary_closing(crest, np.ones((3, 3)))
    lab, n = ndimage.label(crest, structure=np.ones((3, 3)))
    size = ndimage.sum(crest, lab, range(1, n + 1))
    crest = np.isin(lab, 1 + np.where(size >= MIN_AREA_CELLS)[0])
    edt = ndimage.distance_transform_edt(crest)
    return crest & (edt >= ndimage.maximum_filter(edt, 3))   # medial line of the thick mask


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    px = pd.read_csv(PX)
    pad_lat, pad_lon = 0.01, 0.015
    with rasterio.open(DEM) as d:
        win = from_bounds(LON_RANGE[0] - pad_lon, LAT_RANGE[0] - pad_lat, LON_RANGE[1] + pad_lon, LAT_RANGE[1] + pad_lat, d.transform)
        z = d.read(1, window=win).astype(float)
        wt = d.window_transform(win)
    dx, dy = wt.a * KM_LON * 1000, -wt.e * KM_LAT * 1000
    crest = detect_crests(z, dx, dy)
    ext = (wt.c, wt.c + wt.a * z.shape[1], wt.f + wt.e * z.shape[0], wt.f)
    rows, cols = np.where(crest)
    c_lon, c_lat = wt * (cols + 0.5, rows + 0.5)

    # distance of each WindTopo pixel to the nearest crest cell (m)
    tree = cKDTree(np.c_[c_lon * KM_LON * 1000, c_lat * KM_LAT * 1000])
    px["dist_to_crest_m"] = tree.query(np.c_[px.lon * KM_LON * 1000, px.lat * KM_LAT * 1000])[0]
    px["on_crest"] = px.dist_to_crest_m <= 150

    # Wind Atlas speed on the pixels
    with rasterio.open(ATLAS_V) as a, rasterio.open(WT_TIF) as s:
        grid = np.full(s.shape, np.nan)
        reproject(rasterio.band(a, 1), grid, src_transform=a.transform, src_crs=a.crs, src_nodata=np.nan,
                  dst_transform=s.transform, dst_crs=s.crs, dst_nodata=np.nan, resampling=Resampling.average)
        tr = s.transform
    px["v_atlas"] = grid[np.floor((px.lat - tr.f) / tr.e).astype(int), np.floor((px.lon - tr.c) / tr.a).astype(int)]

    px.to_csv(OUT / "per_pixel_crest.csv", index=False)

    aspect = 1 / np.cos(np.radians(46.6))
    hs = LightSource(azdeg=315, altdeg=40).hillshade(z, vert_exag=2, dx=dx, dy=dy)
    zs = ndimage.gaussian_filter(z, 3)
    levels = np.arange(np.floor(zs.min() / 100) * 100, zs.max() + 100, 100)
    xlim, ylim = LON_RANGE, LAT_RANGE
    cx, cy = np.linspace(ext[0], ext[1], z.shape[1]), np.linspace(ext[3], ext[2], z.shape[0])

    def base(ax, title):
        ax.imshow(hs, extent=ext, cmap="gray", aspect=aspect)
        ax.contour(cx, cy, zs, levels=levels, colors="k", linewidths=.35, alpha=.5)
        ax.scatter(c_lon, c_lat, s=4, c="#e60000", marker="s", linewidths=0)
        ax.set_xlim(xlim); ax.set_ylim(ylim)
        ax.set_xlabel("Longitude (degE)"); ax.set_ylabel("Latitude (degN)"); ax.set_title(title, fontsize=9)

    fig, ax = plt.subplots(figsize=(8, 7.5))
    im = ax.imshow(np.where(np.isfinite(z), z, np.nan), extent=ext, cmap="terrain", aspect=aspect, vmin=400, vmax=1700)
    ax.imshow(hs, extent=ext, cmap="gray", aspect=aspect, alpha=.35)
    ax.contour(cx, cy, zs, levels=levels, colors="k", linewidths=.35, alpha=.5)
    ax.scatter(c_lon, c_lat, s=4, c="#e60000", marker="s", linewidths=0, label="detected crest")
    ax.set_xlim(xlim); ax.set_ylim(ylim); ax.legend(loc="upper left", markerscale=6)
    ax.set_xlabel("Longitude (degE)"); ax.set_ylabel("Latitude (degN)")
    ax.set_title("Elevation (m, Copernicus 30 m DEM), contours every 100 m, detected crest lines in red", fontsize=9)
    fig.colorbar(im, ax=ax, shrink=.7, label="Elevation (m)")
    fig.savefig(OUT / "map1_elevation_crest.png", dpi=140, bbox_inches="tight"); plt.close(fig)

    for col, name, fn in (("v_atlas", "Wind Atlas mean speed at 100 m (m/s, 100 m grid averaged to the 265 m pixels)", "map2_windatlas_speed.png"),
                          ("mean_speed_ms", "WindTopo mean speed at 100 m (m/s, 2016, 265 m pixels)", "map3_windtopo_speed.png")):
        fig, ax = plt.subplots(figsize=(8, 7.5))
        base(ax, name + "; red = detected crest, grey lines = elevation every 100 m")
        sc = ax.scatter(px.lon, px.lat, s=5, c=px[col], cmap="viridis", vmin=2, vmax=9, alpha=.8, marker="s", linewidths=0)
        ax.scatter(c_lon, c_lat, s=4, c="#e60000", marker="s", linewidths=0)
        fig.colorbar(sc, ax=ax, shrink=.7, label="Mean speed (m/s)")
        fig.savefig(OUT / fn, dpi=140, bbox_inches="tight"); plt.close(fig)

    print(f"crest cells: {int(crest.sum())} of {crest.size}; pixels within 150 m of a crest: {int(px.on_crest.sum())} of {len(px)}")


if __name__ == "__main__":
    main()
