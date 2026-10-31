"""
windtopo_ridge_analysis.py

Phase 1 of WIND_CORRECTION_PLAN.md: locates the pixels with the highest WindTopo mean speed and
compares them with the Swiss Wind Atlas mean CF. Reads only the two mean TIFs.

Usage (from the repository root):
    python -m experiments.windtopo_ridge_analysis
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import Resampling, reproject
from scipy import ndimage, stats

from climate_to_nexus.power_curves import compute_smooth_power_curve

TURBINE = "E-92/2350"
WT_TIF = Path("data/1_inputs/climate_wind/historical_1h_265m/WindTopo_windspeed_100m_res5x_mean.tif")
ATLAS_TIF = Path("data/2_intermediate_files/wind/wind-atlas/cf_mean/climate_cf_mean_wind_atlas_resampled.tif")
OUT = Path("windtopo_correction/phase1")
TOP_SHARES = (0.001, 0.005, 0.01)
TOP_COLORS = ("magenta", "tab:red", "tab:orange")


def mean_cf_proxy(speed, curve):
    """Capacity factor of the power curve at the given speeds (ranking proxy for the mean CF)."""
    return np.interp(speed, curve.index.to_numpy(), curve.iloc[:, 0].to_numpy())


def md_table(df):
    """Markdown table of a DataFrame with floats rounded to four digits."""
    head = "| " + " | ".join(df.columns) + " |"
    sep = "|" + "---|" * len(df.columns)
    body = ["| " + " | ".join(f"{c:.4f}" if isinstance(c, float) else str(c) for c in row) + " |"
            for row in df.itertuples(index=False)]
    return "\n".join([head, sep, *body])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    curve = compute_smooth_power_curve(TURBINE)

    with rasterio.open(WT_TIF) as src:
        ws = src.read(1).astype(float)
        tr, crs, shape = src.transform, src.crs, src.shape
    valid = np.isfinite(ws)
    cf = np.where(valid, mean_cf_proxy(np.where(valid, ws, 0), curve), np.nan)

    # Wind Atlas mean CF averaged onto the WindTopo grid
    atlas = np.full(shape, np.nan)
    with rasterio.open(ATLAS_TIF) as a:
        reproject(rasterio.band(a, 1), atlas, src_transform=a.transform, src_crs=a.crs, src_nodata=np.nan,
                  dst_transform=tr, dst_crs=crs, dst_nodata=np.nan, resampling=Resampling.average)

    rows, cols = np.indices(shape)
    lon, lat = tr * (cols + 0.5, rows + 0.5)
    n_valid = int(valid.sum())
    v = ws[valid]

    # Top shares
    recs, masks = [], {}
    for s in TOP_SHARES:
        thr = np.nanquantile(v, 1 - s)
        m = valid & (ws >= thr)
        masks[s] = m
        recs.append(dict(top_share_of_valid_pixels=f"{s*100:g} %", threshold_mean_speed_ms=thr,
                         n_pixels=int(m.sum()), max_mean_speed_ms=np.nanmax(ws[m]),
                         lat_min=lat[m].min(), lat_max=lat[m].max(), lon_min=lon[m].min(), lon_max=lon[m].max(),
                         proxy_cf_at_threshold=float(mean_cf_proxy(thr, curve))))
    summ = pd.DataFrame(recs)
    summ.to_csv(OUT / "summary.csv", index=False)
    m1 = masks[0.01]
    pd.DataFrame(dict(lat=lat[m1], lon=lon[m1], mean_speed_ms=ws[m1], proxy_cf=cf[m1], atlas_mean_cf=atlas[m1])
                 ).sort_values("mean_speed_ms", ascending=False).to_csv(OUT / "top1pct_pixels.csv", index=False)

    # Clusters of the top 0.5 %
    lab, n = ndimage.label(masks[0.005], structure=np.ones((3, 3)))
    half_lat, half_lon = 0.5 * abs(tr.e), 0.5 * tr.a
    cl = []
    for i in range(1, n + 1):
        m = lab == i
        cl.append(dict(id=i, n_pixels=int(m.sum()), cluster_mean_speed_ms=ws[m].mean(), max_mean_speed_ms=ws[m].max(),
                       lat_min=lat[m].min() - half_lat, lat_max=lat[m].max() + half_lat,
                       lon_min=lon[m].min() - half_lon, lon_max=lon[m].max() + half_lon,
                       lat_c=lat[m].mean(), lon_c=lon[m].mean()))
    cl = pd.DataFrame(cl).sort_values("max_mean_speed_ms", ascending=False)
    cl.to_csv(OUT / "clusters_top0p5pct.csv", index=False)
    best = cl.iloc[0]
    km_ns = (best.lat_max - best.lat_min) * 111.2
    km_ew = (best.lon_max - best.lon_min) * 111.2 * np.cos(np.radians(best.lat_c))

    # Atlas comparison on the common valid pixels
    both = valid & np.isfinite(atlas)
    x, y = cf[both], atlas[both]
    diff = cf - atlas
    mt = masks[0.005] & both
    rho = stats.spearmanr(x, y).statistic
    r = np.corrcoef(x, y)[0, 1]

    ext = (tr.c, tr.c + tr.a * shape[1], tr.f + tr.e * shape[0], tr.f)
    xlim = (lon[valid].min() - .05, lon[valid].max() + .05)
    ylim = (lat[valid].min() - .05, lat[valid].max() + .05)
    aspect = 1 / np.cos(np.radians(46.8))

    # Figure 1: map of mean speed with the top pixels
    fig, ax = plt.subplots(figsize=(11, 6.5))
    im = ax.imshow(ws, extent=ext, cmap="viridis", vmin=0, aspect=aspect)
    for s, c, th in zip(TOP_SHARES[::-1], TOP_COLORS[::-1], summ.threshold_mean_speed_ms[::-1]):
        mm = masks[s]
        ax.scatter(lon[mm], lat[mm], s=4, c=c, label=f"top {s*100:g} % ({int(mm.sum())} pixels, >= {th:.2f} m/s)")
    ax.add_patch(plt.Rectangle((best.lon_min, best.lat_min), best.lon_max - best.lon_min, best.lat_max - best.lat_min,
                               fill=False, ec="white", lw=1.5))
    ax.set_xlim(xlim); ax.set_ylim(ylim)
    ax.set_xlabel("Longitude (degE)"); ax.set_ylabel("Latitude (degN)")
    ax.set_title(f"WindTopo annual mean speed at 100 m (m/s), Switzerland, {n_valid} pixels of about 265 m; "
                 "white box = strongest top-0.5 % cluster", fontsize=9)
    fig.colorbar(im, ax=ax, label="Mean speed (m/s)", shrink=0.7)
    ax.legend(loc="lower right", fontsize=8)
    fig.savefig(OUT / "fig1_map_top_pixels.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    # Figure 2: histogram with zoom on the upper tail
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    axs[0].hist(v, bins=100, color="tab:blue")
    axs[0].set_xlabel("Mean speed (m/s)"); axs[0].set_ylabel(f"Number of pixels (of {n_valid})")
    axs[0].set_title("All valid pixels", fontsize=9)
    lo = np.nanquantile(v, 0.95)
    axs[1].hist(v[v >= lo], bins=60, color="tab:blue")
    for s, th, c in zip(TOP_SHARES, summ.threshold_mean_speed_ms, TOP_COLORS):
        axs[1].axvline(th, c=c, label=f"top {s*100:g} %: {th:.2f} m/s")
    axs[1].set_yscale("log"); axs[1].set_xlabel("Mean speed (m/s)"); axs[1].set_ylabel("Number of pixels (log)")
    axs[1].set_title(f"Upper tail, pixels >= 95th percentile ({lo:.2f} m/s)", fontsize=9)
    axs[1].legend(fontsize=8)
    fig.savefig(OUT / "fig2_hist_tail.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    # Figure 3: comparison with the Wind Atlas
    fig, axs = plt.subplots(1, 2, figsize=(13, 5.5), gridspec_kw=dict(width_ratios=[1, 1.3]))
    axs[0].hexbin(y, x, gridsize=70, bins="log", cmap="Greys", mincnt=1)
    axs[0].scatter(atlas[mt], cf[mt], s=5, c="tab:red", label="top 0.5 % WindTopo pixels")
    lim = max(x.max(), y.max()) * 1.03
    axs[0].plot([0, lim], [0, lim], "k--", lw=0.8, label="1:1")
    axs[0].set_xlabel("Wind Atlas mean CF (-), averaged onto the WindTopo grid")
    axs[0].set_ylabel(f"WindTopo proxy CF (-), {TURBINE} curve at mean speed")
    axs[0].set_title(f"{int(both.sum())} common pixels; Spearman rho = {rho:.2f}", fontsize=9)
    axs[0].legend(fontsize=8)
    d = np.where(both, diff, np.nan)
    vm = np.nanpercentile(np.abs(d), 99)
    im = axs[1].imshow(d, extent=ext, cmap="RdBu_r", vmin=-vm, vmax=vm, aspect=aspect)
    axs[1].set_xlim(xlim); axs[1].set_ylim(ylim)
    axs[1].set_title("WindTopo proxy CF minus Wind Atlas mean CF (-)", fontsize=9)
    axs[1].set_xlabel("Longitude (degE)"); axs[1].set_ylabel("Latitude (degN)")
    fig.colorbar(im, ax=axs[1], shrink=0.7, label="Difference in CF (-)")
    fig.savefig(OUT / "fig3_atlas_comparison.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    md = [
        "# Phase 1: WindTopo ridge analysis",
        "",
        f"Area: Switzerland, {n_valid} valid WindTopo pixels (about 265 m, EPSG:4326, {shape[0]} x {shape[1]} grid). "
        "Mean speed = annual mean of the hourly wind_speed_100m 2016 (m/s). "
        f"Proxy CF = {TURBINE} smoothed power curve evaluated at the mean speed (-); it ranks pixels, the true mean CF follows in phase 2.",
        "",
        "## Top pixels by mean speed (percentages refer to the number of valid pixels)",
        "",
        md_table(summ),
        "",
        f"Full list of the top 1 % pixels: `top1pct_pixels.csv`. Median mean speed of all valid pixels: {np.median(v):.2f} m/s; "
        f"maximum: {v.max():.2f} m/s; maximum proxy CF: {np.nanmax(cf):.3f}.",
        "",
        "## Clusters of the top 0.5 % (8-connected), ranked by the maximum mean speed in the cluster",
        "",
        md_table(cl.head(8)),
        "",
        f"Strongest cluster: {int(best.n_pixels)} pixels, cluster mean {best.cluster_mean_speed_ms:.2f} m/s, "
        f"maximum {best.max_mean_speed_ms:.2f} m/s. Bounding box: lat {best.lat_min:.4f} to {best.lat_max:.4f} degN, "
        f"lon {best.lon_min:.4f} to {best.lon_max:.4f} degE (about {km_ns:.1f} km N-S x {km_ew:.1f} km E-W).",
        "",
        "## Comparison with the Swiss Wind Atlas",
        "",
        f"The Wind Atlas mean CF (-) from `{ATLAS_TIF.name}` (grid about 91 m E-W x 134 m N-S) is averaged onto the WindTopo grid "
        "(rasterio `Resampling.average`). The turbine type behind the Wind Atlas CF is not stated in the file. "
        "WindTopo is shown as proxy CF (-), so both axes are dimensionless.",
        "",
        f"- Common pixels: {int(both.sum())} of {n_valid} valid WindTopo pixels.",
        f"- Spearman rank correlation: {rho:.2f}; Pearson: {r:.2f}.",
        f"- Mean difference, WindTopo proxy CF minus Wind Atlas mean CF, all common pixels: {np.nanmean(diff[both]):+.3f} (-).",
        f"- Top 0.5 % WindTopo pixels (common pixels): proxy CF {np.nanmean(cf[mt]):.3f}, Wind Atlas mean CF "
        f"{np.nanmean(atlas[mt]):.3f}, difference {np.nanmean(diff[mt]):+.3f} (-).",
        f"- Maximum over common pixels: proxy CF {x.max():.3f}, Wind Atlas mean CF {y.max():.3f}. "
        f"Pixels above 0.30: proxy {int((x > 0.30).sum())}, Wind Atlas {int((y > 0.30).sum())}.",
        "",
        "Figures: `fig1_map_top_pixels.png`, `fig2_hist_tail.png`, `fig3_atlas_comparison.png`.",
    ]
    (OUT / "summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
