"""
windtopo_ridge_dem_check.py

Tests on the phase 2 test box whether the WindTopo mean CF excess over the Wind Atlas follows terrain exposure.
Exposure = pixel elevation minus the mean elevation within a radius (TPI), from the Copernicus 30 m DEM
averaged onto the WindTopo grid.

Usage (from the repository root):
    python -m experiments.windtopo_ridge_dem_check
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import Affine
from rasterio.warp import Resampling, reproject
from scipy import ndimage, stats

from experiments.windtopo_ridge_correction_test import CAP_CF, THR_CF, compress
from experiments.windtopo_ridge_hourly import LAT_RANGE, LON_RANGE, WT_TIF, md_table

DEM = Path("data/1_inputs/dem/copernicus_glo30/Copernicus_DSM_COG_10_N46_00_E006_00_DEM.tif")
PHASE2 = Path("windtopo_correction/phase2/per_pixel.csv")
OUT = Path("windtopo_correction/phase3")
RADII_KM = (1, 3, 10)
PIXEL_KM = 0.264


def tpi(elev, radius_km):
    """Elevation minus the mean elevation inside a circle of the given radius (m), ignoring NaN."""
    r = int(round(radius_km / PIXEL_KM))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    kern = (xx ** 2 + yy ** 2 <= r ** 2).astype(float)
    ok = np.isfinite(elev).astype(float)
    num = ndimage.convolve(np.where(np.isfinite(elev), elev, 0), kern, mode="constant")
    den = ndimage.convolve(ok, kern, mode="constant")
    return elev - num / np.maximum(den, 1)


def main():
    px = pd.read_csv(PHASE2)
    px["cf_s1"] = compress(px.mean_cf, THR_CF, CAP_CF)

    with rasterio.open(WT_TIF) as wt:
        tr = wt.transform
    # window of the WindTopo grid around the box, with a margin for the filters
    c0 = int(np.floor((LON_RANGE[0] - 0.14 - tr.c) / tr.a)); c1 = int(np.ceil((LON_RANGE[1] + 0.14 - tr.c) / tr.a))
    r0 = int(np.floor((LAT_RANGE[1] + 0.10 - tr.f) / tr.e)); r1 = int(np.ceil((LAT_RANGE[0] - 0.10 - tr.f) / tr.e))
    shape = (r1 - r0, c1 - c0)
    wtr = tr * Affine.translation(c0, r0)
    elev = np.full(shape, np.nan)
    with rasterio.open(DEM) as d:
        reproject(rasterio.band(d, 1), elev, src_transform=d.transform, src_crs=d.crs, dst_transform=wtr,
                  dst_crs="EPSG:4326", dst_nodata=np.nan, resampling=Resampling.average)
    for R in RADII_KM:
        t = tpi(elev, R)
        rows = np.floor((px.lat - wtr.f) / wtr.e).astype(int)
        cols = np.floor((px.lon - wtr.c) / wtr.a).astype(int)
        px[f"tpi{R}"] = t[rows, cols]
    px["elev_m"] = elev[rows, cols]
    px["ratio"] = px.mean_cf / px.atlas_mean_cf

    # elevation-matched reference: ring 3 pixels within +-50 m
    ref = px[px.group == 3]
    ref_cf = np.array([ref.mean_cf[(ref.elev_m - e).abs() <= 50].median() for e in px.elev_m])
    ref_at = np.array([ref.atlas_mean_cf[(ref.elev_m - e).abs() <= 50].median() for e in px.elev_m])
    px["cf_vs_ref"] = px.mean_cf / ref_cf
    px["atlas_vs_ref"] = px.atlas_mean_cf / ref_at
    px.to_csv(OUT / "per_pixel_dem.csv", index=False)

    rho = {f"tpi{R}": stats.spearmanr(px[f"tpi{R}"], px.ratio, nan_policy="omit").statistic for R in RADII_KM}
    rho_cf = {f"tpi{R}": stats.spearmanr(px[f"tpi{R}"], px.mean_cf, nan_policy="omit").statistic for R in RADII_KM}
    rho_at = {f"tpi{R}": stats.spearmanr(px[f"tpi{R}"], px.atlas_mean_cf, nan_policy="omit").statistic for R in RADII_KM}

    edges = [-1e9, -100, -50, -20, 0, 20, 50, 100, 1e9]
    labels = ["< -100", "-100 to -50", "-50 to -20", "-20 to 0", "0 to 20", "20 to 50", "50 to 100", "> 100"]
    px["tpi3_bin"] = pd.cut(px.tpi3, edges, labels=labels)
    by = px.groupby("tpi3_bin", observed=True).agg(
        n=("mean_cf", "size"), elevation_m=("elev_m", "median"), windtopo=("mean_cf", "median"),
        atlas=("atlas_mean_cf", "median"), pixels_above_0_30=("mean_cf", lambda s: int((s > .30).sum()))).reset_index()
    by["windtopo / atlas"] = by.windtopo / by.atlas
    by["tpi3_bin"] = by.tpi3_bin.astype(str)

    gtab = px.groupby("group").agg(n=("mean_cf", "size"), elevation_m=("elev_m", "median"), tpi3_m=("tpi3", "median"),
                                   windtopo_vs_ring3_same_elev=("cf_vs_ref", "median"),
                                   atlas_vs_ring3_same_elev=("atlas_vs_ref", "median")).reset_index()
    gtab["group"] = gtab.group.map(dict(enumerate(["core", "ring 1", "ring 2", "ring 3"])))

    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5))
    axs[0].scatter(px.tpi3, px.mean_cf, s=2, c="#c0392b", label="WindTopo")
    axs[0].scatter(px.tpi3, px.atlas_mean_cf, s=2, c="#2e86c1", label="Wind Atlas")
    axs[0].set_xlabel("TPI, elevation minus mean within 3 km (m)"); axs[0].set_ylabel("Mean CF (-)")
    axs[0].legend(markerscale=4, fontsize=8)
    axs[1].scatter(px.tpi3, px.ratio.clip(upper=6), s=2, c="#52514e")
    axs[1].set_xlabel("TPI, elevation minus mean within 3 km (m)"); axs[1].set_ylabel("WindTopo / Wind Atlas mean CF (-), clipped at 6")
    fig.suptitle(f"Test box, {len(px)} pixels of about 265 m; Copernicus 30 m DEM averaged onto the WindTopo grid", fontsize=9)
    fig.savefig(OUT / "fig4_tpi.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    md = [
        "# DEM check of the WindTopo excess on the test box",
        "",
        "Area: phase 2 test box, 3901 pixels of about 265 m. DEM: Copernicus GLO-30 (30 m), averaged onto the WindTopo grid. "
        "TPI = pixel elevation minus the mean elevation inside a circle (m); mean CF (-) as in phase 2; medians per bin.",
        "",
        "Spearman rank correlation over the box pixels:",
        "",
        md_table(pd.DataFrame([{"radius": f"{R} km", "TPI vs WindTopo mean CF": rho_cf[f'tpi{R}'],
                                "TPI vs Wind Atlas mean CF": rho_at[f'tpi{R}'], "TPI vs WindTopo / Wind Atlas": rho[f'tpi{R}']}
                               for R in RADII_KM])),
        "",
        "## By TPI (3 km radius)",
        "",
        md_table(by),
        "",
        "## Groups relative to ring 3 pixels within 50 m elevation",
        "",
        md_table(gtab),
    ]
    (OUT / "dem_check.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
