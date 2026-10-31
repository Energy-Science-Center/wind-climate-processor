"""
windtopo_ridge_correction_test.py

Phase 3 of WIND_CORRECTION_PLAN.md: tests three candidate corrections of the WindTopo hourly speeds on the phase 2
test box, on the WindTopo level and after Stage 1 (pooled percentile QDM) for the rcp26 target years.

Candidates (compression: identity up to thr, then thr + (cap - thr) * (1 - exp(-(x - thr) / (cap - thr)))):
  S1  per-pixel scale of the hourly series so that the mean CF equals compress(mean CF), thr 0.25 and cap 0.30 (-)
  S2  per-hour compression of the speed, thr and cap in m/s
  S3  per-pixel scale of the hourly series so that the mean speed equals compress(mean speed), thr and cap in m/s
The m/s thresholds of S2 (median hour) and S3 (mean speed) are the values of the pixels with mean CF 0.25 and 0.30,
from a linear fit over the box pixels with mean CF between 0.20 and 0.35.

Usage (from the repository root):
    python -m experiments.windtopo_ridge_correction_test
"""

import logging
import tomllib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from scipy import stats
from scipy.spatial import cKDTree

from climate_to_nexus.downscaling import apply_pooled_percentile_qdm, build_pooled_simh
from climate_to_nexus.power_curves import compute_smooth_power_curve
from experiments.compare_downscaling_region import _climate_file, _hourly_year, _make_cf, _to_cells
from experiments.windtopo_ridge_hourly import GROUPS, LAT_RANGE, LON_RANGE, TURBINE, WT_NC, load_box, md_table

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
log = logging.getLogger(__name__)

CONFIG_PATH = Path("modules_playlist/run_pipeline.toml")
PHASE2 = Path("windtopo_correction/phase2")
OUT = Path("windtopo_correction/phase3")
THR_CF, CAP_CF = 0.25, 0.30
RCP = "rcp26"
CANDIDATES = ["S1", "S2", "S3"]
COLORS = dict(zip(GROUPS, ("#c0392b", "#e67e22", "#2e86c1", "#52514e")))
FLAT = 1e-6  # mean CF change below this counts as unchanged


def compress(x, thr, cap):
    """Asymptotic compression: identity up to thr, saturating at cap."""
    x = np.asarray(x, dtype=float)
    return np.where(x <= thr, x, thr + (cap - thr) * (1 - np.exp(-(np.maximum(x, thr) - thr) / (cap - thr))))


def make_cf_fn(curve):
    """Mean CF per pixel of a (time, pixel) speed array, by linear interpolation in the power curve."""
    v, c = curve.index.to_numpy(), curve.iloc[:, 0].to_numpy()
    return lambda ws: np.interp(ws, v, c).mean(0)


def solve_scale(ws, target_cf, cf_mean_fn, k_lo=0.2):
    """Per-pixel scale k <= 1 with mean CF(k * ws) = target_cf, by bisection."""
    lo, hi = np.full(ws.shape[1], k_lo), np.ones(ws.shape[1])
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        below = cf_mean_fn(ws * mid) < target_cf
        lo, hi = np.where(below, mid, lo), np.where(below, hi, mid)
    return 0.5 * (lo + hi)


def fit_thresholds(x_cf, y, lo=0.20, hi=0.35):
    """y at mean CF 0.25 and 0.30 from a linear fit over the pixels with mean CF in [lo, hi]."""
    m = (x_cf >= lo) & (x_cf <= hi)
    a, b = np.polyfit(x_cf[m], y[m], 1)
    r2 = np.corrcoef(x_cf[m], y[m])[0, 1] ** 2
    return a * THR_CF + b, a * CAP_CF + b, r2, int(m.sum())


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with open(CONFIG_PATH, "rb") as f:
        config = tomllib.load(f)
    proc, paths, year_map = config["processing"], config["paths"], config["year_map"]
    curve = compute_smooth_power_curve(TURBINE)
    cf_mean = make_cf_fn(curve)

    ws, lat, lon = load_box(WT_NC, LAT_RANGE, LON_RANGE)
    px = pd.read_csv(PHASE2 / "per_pixel.csv")
    assert np.allclose(px.lat, lat) and np.allclose(px.lon, lon), "pixel order differs from phase 2"
    grp = px.group.to_numpy()
    n_px = ws.shape[1]

    ref_cf = _make_cf(curve.iloc[:, 0])(ws[:, :200]).mean(0)
    assert np.abs(ref_cf - cf_mean(ws[:, :200])).max() < 1e-3, "interpolated CF differs from the pipeline CF"

    cf0 = cf_mean(ws)
    p50 = np.median(ws, axis=0)
    mean0 = ws.mean(0)
    v_thr2, v_cap2, r2_p50, n_fit = fit_thresholds(cf0, p50)
    v_thr3, v_cap3, r2_mean, _ = fit_thresholds(cf0, mean0)
    log.info(f"S2 thresholds {v_thr2:.2f}/{v_cap2:.2f} m/s (R2 {r2_p50:.2f}); S3 {v_thr3:.2f}/{v_cap3:.2f} m/s (R2 {r2_mean:.2f})")

    # Corrected hourly series
    target = compress(cf0, THR_CF, CAP_CF)
    k1 = np.ones(n_px)
    sel = cf0 > THR_CF
    k1[sel] = solve_scale(ws[:, sel], target[sel], cf_mean)
    k3 = np.where(mean0 > 0, compress(mean0, v_thr3, v_cap3) / np.where(mean0 > 0, mean0, 1), 1.0)
    fields = {"S1": ws * k1, "S2": compress(ws, v_thr2, v_cap2).astype(np.float32), "S3": ws * k3}
    fields = {k: v.astype(np.float32) for k, v in fields.items()}
    pd.DataFrame(dict(lat=lat, lon=lon, group=grp, mean_cf=cf0, scale_S1=k1, scale_S3=k3)).to_csv(
        OUT / "per_pixel_scales.csv", index=False)

    cf = {"original": cf0, **{c: cf_mean(fields[c]) for c in CANDIDATES}}
    flh = {c: v * 8760 for c, v in cf.items()}

    # Table A: WindTopo level
    rows = []
    for c in CANDIDATES:
        rho = stats.spearmanr(cf0, cf[c]).statistic
        for g, name in enumerate(GROUPS):
            m = grp == g
            low = m & (cf0 <= THR_CF)
            rows.append({"candidate": c, "group": name, "n_pixels": int(m.sum()),
                         "max mean CF before": cf0[m].max(), "max mean CF after": cf[c][m].max(),
                         "pixels above 0.30 after": int((cf[c][m] > CAP_CF + 1e-6).sum()),
                         "mean CF change (group mean)": (cf[c][m] - cf0[m]).mean(),
                         "max |change| where before <= 0.25": np.abs(cf[c][low] - cf0[low]).max() if low.any() else np.nan,
                         "full-load hours median before (h)": np.median(flh["original"][m]),
                         "full-load hours median after (h)": np.median(flh[c][m]),
                         "share of pixels changed": float((np.abs(cf[c][m] - cf0[m]) > FLAT).mean()),
                         "rank corr (box)": rho})
    ta = pd.DataFrame(rows)
    ta.to_csv(OUT / "table_windtopo_level.csv", index=False)

    # Stage 1 on the box
    simh_years = proc["reference_years"]
    climate_dir, model = paths["climate_3h_11km_dir"], proc["climate_model"]
    clim_file = _climate_file(climate_dir, model, RCP)
    with xr.open_dataset(clim_file) as ds:
        sim_lat, sim_lon = ds.lat.values, ds.lon.values
        wind_3h = ds["wind100m"].load()
    la, lo = np.meshgrid(sim_lat, sim_lon, indexing="ij")
    _, nn = cKDTree(np.column_stack([la.ravel(), lo.ravel()])).query(np.column_stack([lat, lon]))
    used, cell_of_px = np.unique(nn, return_inverse=True)
    simh_da, pooled_years = build_pooled_simh(simh_years, clim_file)
    simh = _to_cells(simh_da, used)
    del simh_da
    n_pct = proc.get("n_percentiles", 99)

    s1_cf = {k: {} for k in ["original", *CANDIDATES]}
    s1_ws_max = {k: {} for k in ["original", *CANDIDATES]}
    for ny, src in year_map[RCP].items():
        log.info(f"Stage 1 {RCP} Nexus {ny} (model {src})")
        simp = _to_cells(_hourly_year(wind_3h, src), used)
        for k, obs in {"original": ws, **fields}.items():
            out = apply_pooled_percentile_qdm(obs, simh, simp, cell_of_px, n_pct)
            s1_cf[k][ny] = cf_mean(out)
            s1_ws_max[k][ny] = out.max(0)
            del out
    years = list(year_map[RCP])

    rows = []
    for c in ["original", *CANDIDATES]:
        arr = np.stack([s1_cf[c][y] for y in years])          # (year, pixel)
        for g, name in enumerate(GROUPS):
            m = grp == g
            d = arr[:, m] - np.stack([s1_cf["original"][y] for y in years])[:, m]
            rows.append({"candidate": c, "group": name,
                         "max mean CF over years": arr[:, m].max(),
                         **{f"max mean CF {y}": arr[i, m].max() for i, y in enumerate(years)},
                         "median mean CF (3 years)": np.median(arr[:, m]),
                         "change vs original (group mean)": d.mean(),
                         "pixel-years above 0.30": int((arr[:, m] > CAP_CF + 1e-6).sum())})
    tb = pd.DataFrame(rows)
    tb.to_csv(OUT / "table_after_stage1.csv", index=False)

    # Figures
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.5), sharex=True, sharey=True)
    for ax, c in zip(axs, CANDIDATES):
        for g, name in enumerate(GROUPS):
            m = grp == g
            ax.scatter(cf0[m], cf[c][m], s=3, c=COLORS[name], label=name)
        ax.plot([0, .5], [0, .5], "k--", lw=.6)
        ax.axhline(CAP_CF, c="k", lw=.5, ls=":"); ax.axvline(THR_CF, c="k", lw=.5, ls=":")
        ax.set_title(c, fontsize=10); ax.set_xlabel("Mean CF before (-)")
    axs[0].set_ylabel("Mean CF after (-)"); axs[0].legend(markerscale=4, fontsize=7)
    fig.suptitle(f"Mean CF per pixel before and after correction, {TURBINE}, {n_px} pixels of the test box, 2016", fontsize=9)
    fig.savefig(OUT / "fig1_mean_cf_before_after.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
    h = np.arange(1, 8761)
    for ax, g in zip(axs, (0, 1)):
        m = grp == g
        ax.plot(h, np.sort(np.median(ws[:, m], axis=1))[::-1], c="k", label="original")
        for c, col in zip(CANDIDATES, ("#2e86c1", "#e67e22", "#27ae60")):
            ax.plot(h, np.sort(np.median(fields[c][:, m], axis=1))[::-1], c=col, label=c)
        ax.set_title(f"{GROUPS[g]}: hourly median over {int(m.sum())} pixels", fontsize=9)
        ax.set_xlabel("Hours of 2016, sorted by speed (h)")
        ax.set_xlim(0, 3000)
    axs[0].set_ylabel("Speed at 100 m (m/s)"); axs[0].legend(fontsize=8)
    fig.savefig(OUT / "fig2_duration_curves.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    fig, axs = plt.subplots(1, 3, figsize=(14, 4.5), sharex=True, sharey=True)
    base = np.mean([s1_cf["original"][y] for y in years], axis=0)
    for ax, c in zip(axs, CANDIDATES):
        after = np.mean([s1_cf[c][y] for y in years], axis=0)
        for g, name in enumerate(GROUPS):
            m = grp == g
            ax.scatter(base[m], after[m], s=3, c=COLORS[name], label=name)
        ax.plot([0, .5], [0, .5], "k--", lw=.6); ax.axhline(CAP_CF, c="k", lw=.5, ls=":")
        ax.set_title(c, fontsize=10); ax.set_xlabel("Downscaled mean CF, uncorrected WindTopo (-)")
    axs[0].set_ylabel("Downscaled mean CF, corrected WindTopo (-)"); axs[0].legend(markerscale=4, fontsize=7)
    fig.suptitle(f"After Stage 1, {RCP}, mean of Nexus years {', '.join(years)}, test box", fontsize=9)
    fig.savefig(OUT / "fig3_after_stage1.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    md = [
        "# Phase 3: candidate corrections on the test box",
        "",
        f"Area: phase 2 test box (lat {LAT_RANGE[0]:.3f} to {LAT_RANGE[1]:.3f} degN, lon {LON_RANGE[0]:.3f} to {LON_RANGE[1]:.3f} degE, "
        f"{n_px} pixels of about 265 m); groups as in phase 2. Mean CF = annual mean of the hourly CF of one pixel ({TURBINE}), "
        "WindTopo 2016, 8760 h. Compression: identity up to the threshold, then thr + (cap - thr) * (1 - exp(-(x - thr) / (cap - thr))).",
        "",
        "## Candidates",
        "",
        f"- S1: per-pixel scale of the hourly series so that the mean CF equals compress(mean CF), thr {THR_CF}, cap {CAP_CF} (-). Scales {int(sel.sum())} pixels with mean CF above {THR_CF}; scale range {k1[sel].min():.3f} to {k1[sel].max():.3f}.",
        f"- S2: per-hour compression of the speed with thr {v_thr2:.2f} m/s and cap {v_cap2:.2f} m/s. These are the median-hour speeds (p50 of the 2016 series) of pixels with mean CF {THR_CF} and {CAP_CF}, from a linear fit over the {n_fit} box pixels with mean CF in [0.20, 0.35] (R2 {r2_p50:.2f}).",
        f"- S3: per-pixel scale so that the mean speed equals compress(mean speed) with thr {v_thr3:.2f} m/s and cap {v_cap3:.2f} m/s, from the same fit against the mean speed (R2 {r2_mean:.2f}).",
        "",
        "## Table A: WindTopo level (2016, no downscaling)",
        "",
        md_table(ta.drop(columns=["rank corr (box)"])),
        "",
        "Rank correlation of mean CF before and after (Spearman, all box pixels): "
        + ", ".join(f"{c} {ta.loc[ta.candidate == c, 'rank corr (box)'].iloc[0]:.4f}" for c in CANDIDATES) + ".",
        "",
        f"## Table B: after Stage 1 ({RCP}, pooled percentile QDM, reference years {pooled_years[0]}-{pooled_years[-1]}, Nexus years {', '.join(years)})",
        "",
        "Downscaled mean CF per pixel and target year (-), statistics over the pixels of the group.",
        "",
        md_table(tb),
        "",
        "Figures: `fig1_mean_cf_before_after.png`, `fig2_duration_curves.png`, `fig3_after_stage1.png`. Per-pixel scales: `per_pixel_scales.csv`.",
    ]
    (OUT / "summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
