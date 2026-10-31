"""
windtopo_ridge_hourly.py

Phase 2 of WIND_CORRECTION_PLAN.md: hourly statistics of the WindTopo pixels in a test box around the strongest
ridge clusters, grouped by distance to the core (top 0.5 % pixels by mean speed).

Usage (from the repository root):
    python -m experiments.windtopo_ridge_hourly
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
import xarray as xr
from rasterio.warp import Resampling, reproject
from scipy.spatial import cKDTree

from climate_to_nexus.power_curves import compute_smooth_power_curve
from climate_to_nexus.downscaling import drop_feb29
from experiments.compare_downscaling_region import _make_cf

TURBINE = "E-92/2350"
WT_NC = Path("data/1_inputs/climate_wind/historical_1h_265m/WindTopo_windspeed_100m_res5x.nc")
WT_TIF = WT_NC.with_name("WindTopo_windspeed_100m_res5x_mean.tif")
ATLAS_TIF = Path("data/2_intermediate_files/wind/wind-atlas/cf_mean/climate_cf_mean_wind_atlas_resampled.tif")
PHASE1 = Path("windtopo_correction/phase1")
OUT = Path("windtopo_correction/phase2")

# Clusters 60, 63 and 59 of phase 1 (lat 46.5564 to 46.6326 degN, lon 6.2578 to 6.3378 degE) plus 10 km on each side
KM_PER_DEG = 111.2
LAT_RANGE = (46.5564 - 10 / KM_PER_DEG, 46.6326 + 10 / KM_PER_DEG)
LON_RANGE = (6.2578 - 10 / (KM_PER_DEG * np.cos(np.radians(46.6))), 6.3378 + 10 / (KM_PER_DEG * np.cos(np.radians(46.6))))
GROUPS = ["core", "ring 1 (<= 1 km)", "ring 2 (1-3 km)", "ring 3 (3-10 km)"]
WT_VARIABLE = "historical_wind_speed"
RATED_CF = 0.99
HOURS = 8760
COLORS = dict(zip(GROUPS, ("#c0392b", "#e67e22", "#2e86c1", "#52514e")))


def md_table(df):
    """Markdown table of a DataFrame with floats rounded to three digits."""
    head = "| " + " | ".join(df.columns) + " |"
    sep = "|" + "---|" * len(df.columns)
    body = ["| " + " | ".join(f"{c:.3f}" if isinstance(c, float) else str(c) for c in row) + " |"
            for row in df.itertuples(index=False)]
    return "\n".join([head, sep, *body])


def load_box(nc_path, lat_range, lon_range):
    """WindTopo hourly speeds (m/s) of the valid pixels in the box as (time, n_px) with their lat and lon."""
    with xr.open_dataset(nc_path) as ds:
        i_lat = np.where((ds.lat.values >= lat_range[0]) & (ds.lat.values <= lat_range[1]))[0]
        i_lon = np.where((ds.lon.values >= lon_range[0]) & (ds.lon.values <= lon_range[1]))[0]
        da = ds[WT_VARIABLE].isel(lat=slice(i_lat.min(), i_lat.max() + 1),
                                  lon=slice(i_lon.min(), i_lon.max() + 1)).astype(np.float32).load()
    da = drop_feb29(da)
    rows, cols = np.where(da.notnull().any(dim="time").values)
    return da.values[:, rows, cols], da.lat.values[rows], da.lon.values[cols]


def atlas_at(lat, lon):
    """Wind Atlas mean CF (-) averaged onto the WindTopo grid and sampled at the given pixel centres."""
    with rasterio.open(WT_TIF) as src:
        tr, crs, shape = src.transform, src.crs, src.shape
    grid = np.full(shape, np.nan)
    with rasterio.open(ATLAS_TIF) as a:
        reproject(rasterio.band(a, 1), grid, src_transform=a.transform, src_crs=a.crs, src_nodata=np.nan,
                  dst_transform=tr, dst_crs=crs, dst_nodata=np.nan, resampling=Resampling.average)
    cols = np.floor((lon - tr.c) / tr.a).astype(int)
    rows = np.floor((lat - tr.f) / tr.e).astype(int)
    return grid[rows, cols]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    curve = compute_smooth_power_curve(TURBINE)
    cf_fn = _make_cf(curve.iloc[:, 0])

    ws, lat, lon = load_box(WT_NC, LAT_RANGE, LON_RANGE)
    n_t, n_px = ws.shape
    assert n_t == HOURS, n_t
    cf = cf_fn(ws)

    p1 = pd.read_csv(PHASE1 / "summary.csv")
    thr = float(p1.loc[p1.top_share_of_valid_pixels == "0.5 %", "threshold_mean_speed_ms"].iloc[0])

    mean_ws = ws.mean(0)
    core = mean_ws >= thr
    x = lon * KM_PER_DEG * np.cos(np.radians(46.6))
    y = lat * KM_PER_DEG
    xy = np.c_[x, y]
    dist = cKDTree(xy[core]).query(xy)[0]
    grp = np.where(core, 0, np.where(dist <= 1, 1, np.where(dist <= 3, 2, np.where(dist <= 10, 3, -1))))
    atlas = atlas_at(lat, lon)

    px = pd.DataFrame(dict(lat=lat, lon=lon, dist_to_core_km=dist, group=grp, mean_speed_ms=mean_ws,
                           max_speed_ms=ws.max(0), hours_above_25ms=(ws > 25).sum(0),
                           share_hours_at_rated=(cf >= RATED_CF).mean(0), mean_cf=cf.mean(0),
                           full_load_hours=cf.sum(0), p50_ms=np.percentile(ws, 50, axis=0),
                           p90_ms=np.percentile(ws, 90, axis=0), p99_ms=np.percentile(ws, 99, axis=0),
                           atlas_mean_cf=atlas))
    px.to_csv(OUT / "per_pixel.csv", index=False)

    # Group table
    rows = []
    for g, name in enumerate(GROUPS):
        d = px[px.group == g]
        rows.append({"group": name, "n_pixels": len(d),
                     "mean_speed_ms (median)": d.mean_speed_ms.median(), "mean_speed_ms (max)": d.mean_speed_ms.max(),
                     "max_hourly_speed_ms (max)": d.max_speed_ms.max(),
                     "hours_above_25ms (median)": d.hours_above_25ms.median(),
                     "hours_above_25ms (max)": d.hours_above_25ms.max(),
                     "share_hours_at_rated (median)": d.share_hours_at_rated.median(),
                     "mean_cf (median)": d.mean_cf.median(), "mean_cf (max)": d.mean_cf.max(),
                     "full_load_hours (median)": d.full_load_hours.median(),
                     "full_load_hours (max)": d.full_load_hours.max(),
                     "atlas_mean_cf (median)": d.atlas_mean_cf.median()})
    gt = pd.DataFrame(rows)
    gt.to_csv(OUT / "group_table.csv", index=False)

    # Distribution shape: group median of each pixel statistic relative to ring 3
    ref = px[px.group == 3]
    shape_rows = []
    for g, name in enumerate(GROUPS[:3]):
        d = px[px.group == g]
        shape_rows.append({"group": name,
                           "p50 ratio": d.p50_ms.median() / ref.p50_ms.median(),
                           "p90 ratio": d.p90_ms.median() / ref.p90_ms.median(),
                           "p99 ratio": d.p99_ms.median() / ref.p99_ms.median(),
                           "max ratio": d.max_speed_ms.median() / ref.max_speed_ms.median(),
                           "mean CF ratio": d.mean_cf.median() / ref.mean_cf.median(),
                           "atlas CF ratio": d.atlas_mean_cf.median() / ref.atlas_mean_cf.median()})
    st = pd.DataFrame(shape_rows)
    st.to_csv(OUT / "distribution_shape_vs_ring3.csv", index=False)

    # Profile of mean CF against distance, 0.5 km bins
    bins = np.arange(0, 10.01, 0.5)
    inb = np.digitize(dist, bins) - 1
    prof = []
    for b in range(len(bins) - 1):
        d = px[(inb == b) & (px.group >= 0)]
        if len(d):
            prof.append(dict(dist_mid_km=0.5 * (bins[b] + bins[b + 1]), n=len(d), cf_median=d.mean_cf.median(),
                             cf_p10=d.mean_cf.quantile(.1), cf_p90=d.mean_cf.quantile(.9), cf_max=d.mean_cf.max(),
                             atlas_median=d.atlas_mean_cf.median(), speed_median=d.mean_speed_ms.median()))
    prof = pd.DataFrame(prof)
    prof.to_csv(OUT / "profile_vs_distance.csv", index=False)

    # Figure 1: map of the groups
    fig, ax = plt.subplots(figsize=(8, 7))
    inbox = px.group < 0
    ax.scatter(lon[inbox], lat[inbox], s=3, c="#d0d0d0", label="beyond 10 km")
    for g, name in enumerate(GROUPS[::-1]):
        gi = 3 - g
        m = grp == gi
        ax.scatter(lon[m], lat[m], s=3, c=COLORS[GROUPS[gi]], label=f"{GROUPS[gi]}: {int(m.sum())} pixels")
    ax.set_aspect(1 / np.cos(np.radians(46.6)))
    ax.set_xlabel("Longitude (degE)"); ax.set_ylabel("Latitude (degN)")
    ax.set_title(f"Test box, {n_px} valid WindTopo pixels of about 265 m; core = mean speed >= {thr:.2f} m/s "
                 "(top 0.5 % of Switzerland)", fontsize=9)
    ax.legend(markerscale=4, fontsize=8)
    fig.savefig(OUT / "fig1_groups_map.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    # Figure 2: duration curves of the hourly group median speed, and of the single fastest pixel
    fig, ax = plt.subplots(figsize=(9, 5))
    h = np.arange(1, HOURS + 1)
    for g, name in enumerate(GROUPS):
        s = np.sort(np.median(ws[:, grp == g], axis=1))[::-1]
        ax.plot(h, s, c=COLORS[name], label=f"{name} (median over {int((grp == g).sum())} pixels per hour)")
    top = np.argmax(mean_ws)
    ax.plot(h, np.sort(ws[:, top])[::-1], c="k", ls="--", lw=0.8,
            label=f"fastest pixel (mean {mean_ws[top]:.2f} m/s)")
    ax.set_xlabel("Hours of 2016, sorted by speed (h)"); ax.set_ylabel("Speed at 100 m (m/s)")
    ax.set_title("Duration curves of the hourly median speed per group", fontsize=9)
    ax.legend(fontsize=8)
    fig.savefig(OUT / "fig2_duration_curves.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    # Figure 3: distribution shape relative to ring 3
    fig, ax = plt.subplots(figsize=(8, 4.5))
    cols = ["p50 ratio", "p90 ratio", "p99 ratio", "max ratio", "mean CF ratio", "atlas CF ratio"]
    w = 0.25
    for i, name in enumerate(GROUPS[:3]):
        ax.bar(np.arange(len(cols)) + (i - 1) * w, st.loc[i, cols].values.astype(float), w, color=COLORS[name], label=name)
    ax.axhline(1, c="k", lw=0.8)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(["p50 speed", "p90 speed", "p99 speed", "max speed",
                                                          "mean CF", "Wind Atlas\nmean CF"], fontsize=8)
    ax.set_ylabel("Group median / ring 3 median (-)")
    ax.set_title("Group median of each pixel statistic relative to ring 3 (reference terrain)", fontsize=9)
    ax.legend(fontsize=8)
    fig.savefig(OUT / "fig3_shape_ratios.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    # Figure 4: mean CF profile with distance
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.scatter(dist[grp >= 0], cf.mean(0)[grp >= 0], s=2, c="#b0b0b0", label="pixels")
    ax.fill_between(prof.dist_mid_km, prof.cf_p10, prof.cf_p90, color="#2e86c1", alpha=.25, label="p10-p90 per 0.5 km bin")
    ax.plot(prof.dist_mid_km, prof.cf_median, c="#2e86c1", label="median per bin")
    ax.plot(prof.dist_mid_km, prof.cf_max, c="#c0392b", label="maximum per bin")
    ax.plot(prof.dist_mid_km, prof.atlas_median, c="k", ls="--", label="Wind Atlas, median per bin")
    ax.axhline(0.30, c="k", lw=0.6, ls=":")
    ax.set_xlabel("Distance to nearest core pixel (km)"); ax.set_ylabel(f"Mean CF (-), {TURBINE}, 2016")
    ax.set_title("Mean CF with distance from the core", fontsize=9)
    ax.legend(fontsize=8)
    fig.savefig(OUT / "fig4_cf_profile.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    pcf = px.mean_cf
    md = [
        "# Phase 2: hourly statistics around the strongest ridge clusters",
        "",
        f"Area: test box lat {LAT_RANGE[0]:.3f} to {LAT_RANGE[1]:.3f} degN, lon {LON_RANGE[0]:.3f} to {LON_RANGE[1]:.3f} degE "
        f"(about 28 km N-S x 24 km E-W) in the western Jura; {n_px} valid WindTopo pixels of about 265 m. "
        "The box covers clusters 60, 63 and 59 of phase 1 with a margin of 10 km. "
        f"Data: hourly 100 m wind speed 2016 (m/s, variable historical_wind_speed), {HOURS} hours (Feb 29 dropped). Mean CF = annual mean of the hourly CF of one pixel "
        f"({TURBINE}, smoothed curve); full-load hours = sum of the hourly CF over {HOURS} h. "
        f"Hours at rated = hours with CF >= {RATED_CF}.",
        "",
        f"Groups by distance to the nearest core pixel. Core = {int(core.sum())} pixels in the box with mean speed >= {thr:.2f} m/s "
        "(top 0.5 % of the 71843 valid pixels of Switzerland). Group statistics are medians (and maxima) over the pixels of the group.",
        "",
        "## Group table",
        "",
        md_table(gt.iloc[:, :7]),
        "",
        md_table(gt.iloc[:, [0, 7, 8, 9, 10, 11, 12]]),
        "",
        "## Distribution shape relative to ring 3",
        "",
        "Group median of the pixel statistic divided by the ring 3 median (-). No elevation file is available, so ring 3 is not matched in elevation; "
        "the Wind Atlas mean CF ratio is the independent comparison.",
        "",
        md_table(st),
        "",
        "## Profile of mean CF with distance (0.5 km bins, all pixels within 10 km)",
        "",
        md_table(prof),
        "",
        f"Pixels above mean CF 0.30 in the box: {int((pcf > 0.30).sum())} (core {int((pcf[grp == 0] > 0.30).sum())}, "
        f"ring 1 {int((pcf[grp == 1] > 0.30).sum())}, ring 2 {int((pcf[grp == 2] > 0.30).sum())}, ring 3 {int((pcf[grp == 3] > 0.30).sum())}); "
        f"above 0.25: {int((pcf > 0.25).sum())}.",
        "",
        "Figures: `fig1_groups_map.png`, `fig2_duration_curves.png`, `fig3_shape_ratios.png`, `fig4_cf_profile.png`. "
        "Per-pixel table: `per_pixel.csv`.",
    ]
    (OUT / "summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
