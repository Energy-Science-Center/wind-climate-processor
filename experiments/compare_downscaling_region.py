"""
compare_downscaling_region.py

Compares Stage 1 downscaling variants on a test region, fully in memory.
Only small summary files are written, no 265 m NetCDFs.

Variants (all multiplicative QDM, all keep the WindTopo level):
  old_cmethods_2016  current setup: cmethods QDM (value bins), simh = model year 2016
  pct_2016           percentile QDM (1–99 %, constant tails), simh = model year 2016     → effect of 4.4
  pct_pooled         percentile QDM, simh = model years simh_years of the same RCP       → effect of 4.1 + 4.4
Benchmarks:
  windtopo_2016      the observed reference itself
  raw_11km           climate model without downscaling (nearest 11 km cell per pixel);
                     its rcp85/rcp26 difference includes the difference between the two runs' climates
  raw_anomaly        raw model CF of the target year relative to its own run's simh_years mean;
                     the rcp85/rcp26 difference that a separate pooled reference per RCP aims at

All numbers are for the pixels inside [test_region] and are identical to what a full
run would give for these pixels (every method works per pixel or per coarse cell).

Configured via modules_playlist/run_pipeline.toml ([processing], [paths], [year_map], [test_region]).

Usage (from the repository root):
    python -m experiments.compare_downscaling_region
"""

import logging
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from scipy.spatial import cKDTree

import tomllib

from climate_to_nexus.downscaling import (
    drop_feb29,
    apply_pooled_percentile_qdm,
    build_pooled_simh,
    interpolate_to_hourly,
)
from climate_to_nexus.constants import WIND_SPEED_VARIABLE
from climate_to_nexus.power_curves import compute_smooth_power_curve, compute_wind_power
from experiments.downscaling_methods import apply_delta_quantile_mapping

logging.basicConfig(level=logging.INFO, format="%(asctime)s — %(levelname)s — %(message)s")
log = logging.getLogger(__name__)

CONFIG_PATH = Path(__file__).parent.parent / "modules_playlist" / "run_pipeline.toml"
CLIMATE_FILE_PATTERN = "wind100m_*{climate_model}_*_{rcp}.nc"

VARIANTS = ["old_cmethods_2016", "pct_2016", "pct_pooled"]
OLD_PIPELINE_N_QUANTILES = 100  # n_quantiles of the cmethods QDM in the old pipeline setup
LABELS = {
    "windtopo_2016":     "WindTopo 2016 (obs)",
    "raw_11km":          "Raw model 11 km",
    "raw_anomaly":       "Raw model, vs own 2016–2035 mean",
    "old_cmethods_2016": "Old: cmethods QDM, ref 2016",
    "pct_2016":          "Percentile QDM, ref 2016",
    "pct_pooled":        "Percentile QDM, ref pooled",
}
# Reference palette (dataviz skill), fixed order; obs in neutral ink
COLORS = {
    "windtopo_2016":     "#52514e",
    "raw_11km":          "#eda100",
    "raw_anomaly":       "#e87ba4",
    "old_cmethods_2016": "#eb6834",
    "pct_2016":          "#1baf7a",
    "pct_pooled":        "#2a78d6",
}


# =============================================================================
# Loading
# =============================================================================

def _climate_file(climate_dir, climate_model, rcp):
    """Return the 3-hourly file of one climate model and RCP; raise unless exactly one file matches."""
    matches = sorted(Path(climate_dir).glob(CLIMATE_FILE_PATTERN.format(climate_model=climate_model, rcp=rcp)))
    if len(matches) != 1:
        raise FileNotFoundError(f"Expected one {climate_model} {rcp} file in {climate_dir}, found {len(matches)}")
    return matches[0]


def _load_obs_region(obs_nc_path, lat_range, lon_range):
    """Load WindTopo inside the bbox → (obs_px (time, n_px), lat_px, lon_px, time)."""
    with xr.open_dataset(obs_nc_path) as ds:
        lat, lon = ds.lat.values, ds.lon.values
        i_lat = np.where((lat >= lat_range[0]) & (lat <= lat_range[1]))[0]
        i_lon = np.where((lon >= lon_range[0]) & (lon <= lon_range[1]))[0]
        da = ds[WIND_SPEED_VARIABLE].isel(
            lat=slice(i_lat.min(), i_lat.max() + 1),
            lon=slice(i_lon.min(), i_lon.max() + 1),
        ).astype(np.float32).load()
    da = drop_feb29(da)
    valid = da.notnull().any(dim="time").values
    rows, cols = np.where(valid)
    obs_px = da.values[:, rows, cols]
    return obs_px, da.lat.values[rows], da.lon.values[cols], da.time.values


def _hourly_year(wind_3h, year):
    """One model year → hourly (time, lat, lon) without Feb 29."""
    return drop_feb29(interpolate_to_hourly(wind_3h.sel(time=wind_3h.time.dt.year == year).load(), year))


def _to_cells(da_hourly, used_cells):
    return da_hourly.values.reshape(len(da_hourly.time), -1)[:, used_cells]


# =============================================================================
# Metrics
# =============================================================================

def _make_cf(power_curve):
    var_name = power_curve.name

    def cf(ws):
        da = xr.DataArray(ws, dims=["time", "pixel"]).chunk({"time": 2920})
        return compute_wind_power(da, power_curve, var_name, step=0.01).values.astype(np.float32)
    return cf


def _metrics(ws, cf_fn, ref_mean_ws, ref_mean_cf, simp_px_region_mean=None):
    """Summary of one (time, pixel) wind field + the series needed for plots."""
    cf = cf_fn(ws)
    region_cf = np.nanmean(cf, axis=1)          # hourly, equal weight per pixel
    region_ws = np.nanmean(ws, axis=1)
    mean_ws = float(np.nanmean(ws))
    mean_cf = float(np.nanmean(cf))
    row = {
        "mean_wind_ms": round(mean_ws, 3),
        "mean_cf": round(mean_cf, 4),
        "full_load_hours": round(mean_cf * 8760),
        "wind_vs_windtopo_pct": round((mean_ws / ref_mean_ws - 1) * 100, 1),
        "cf_vs_windtopo_pct": round((mean_cf / ref_mean_cf - 1) * 100, 1),
        "p10_region_hourly_cf": round(float(np.percentile(region_cf, 10)), 4),
        "p90_region_hourly_cf": round(float(np.percentile(region_cf, 90)), 4),
    }
    if simp_px_region_mean is not None:
        row["corr_hourly_with_model"] = round(float(np.corrcoef(region_ws, simp_px_region_mean)[0, 1]), 3)
    series = {"region_cf": region_cf, "region_ws": region_ws, "pixel_mean_cf": np.nanmean(cf, axis=0)}
    return row, series


# =============================================================================
# Figures
# =============================================================================

def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e4e3dd", linewidth=0.8)
    ax.set_axisbelow(True)


def _fig_reference_years(yearly, simh_years, year_map, out):
    """Bars of model CF per year; shows how (un)typical the single year 2016 is."""
    rcps = list(yearly)
    fig, axes = plt.subplots(len(rcps), 1, figsize=(11, 3.2 * len(rcps)), sharex=True, sharey=True)
    axes = np.atleast_1d(axes)
    for ax, rcp in zip(axes, rcps):
        s = yearly[rcp]
        pool = s[(s.index >= simh_years[0]) & (s.index <= simh_years[1])]
        ax.axvspan(simh_years[0] - 0.5, simh_years[1] + 0.5, color="#f1f0ec", zorder=0)
        ax.bar(s.index, s.values, width=0.8, color="#c3c2b7", zorder=2)
        ax.bar([2016], [s.loc[2016]], width=0.8, color=COLORS["old_cmethods_2016"], zorder=3)
        targets = [y for y in year_map.get(rcp, {}).values() if y in s.index]
        ax.bar(targets, s.loc[targets].values, width=0.8, color="#52514e", zorder=3)
        ax.axhline(pool.mean(), color=COLORS["pct_pooled"], linewidth=2, zorder=4,
                   label=f"mean {simh_years[0]}–{simh_years[1]} = {pool.mean():.3f}")
        ax.legend(fontsize=8, frameon=False, loc="upper right")
        ax.text(2016, s.loc[2016], f"{s.loc[2016]:.3f}\n", ha="center", va="bottom", fontsize=8)
        ax.set_title(f"{rcp}: raw model CF per year (test region)", loc="left", fontsize=10)
        ax.set_ylabel("Mean CF (−)")
        ax.set_ylim(s.min() * 0.9, s.max() * 1.08)
        _style(ax)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in
               [COLORS["old_cmethods_2016"], "#52514e", "#c3c2b7", "#f1f0ec"]]
    fig.legend(handles, ["2016 = current reference year", "target years (year_map)",
                         "other years", "pooled reference window"],
               fontsize=8, ncol=4, loc="lower left", frameon=False)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(out, dpi=150)
    plt.close(fig)


def _fig_mean_cf(summary, obs_cf, out):
    rcps = summary["rcp"].unique()
    fig, axes = plt.subplots(1, len(rcps), figsize=(6 * len(rcps), 4), sharey=True)
    axes = np.atleast_1d(axes)
    methods = ["raw_11km"] + VARIANTS
    width = 0.8 / len(methods)
    for ax, rcp in zip(axes, rcps):
        sub = summary[summary.rcp == rcp]
        years = list(sub.nexus_year.unique())
        x = np.arange(len(years))
        for k, m in enumerate(methods):
            vals = [sub[(sub.nexus_year == y) & (sub.method == m)].mean_cf.iloc[0] for y in years]
            ax.bar(x + (k - (len(methods) - 1) / 2) * width, vals, width * 0.92,
                   color=COLORS[m], label=LABELS[m])
        ax.axhline(obs_cf, color=COLORS["windtopo_2016"], linewidth=2, linestyle="--", label=LABELS["windtopo_2016"])
        src = [sub[sub.nexus_year == y].source_year.iloc[0] for y in years]
        ax.set_xticks(x, [f"{y}\n(model {s})" for y, s in zip(years, src)])
        ax.set_title(rcp, loc="left", fontsize=10)
        _style(ax)
    axes[0].set_ylabel("Mean CF over test region (−)")
    axes[-1].legend(fontsize=8, frameon=False, loc="lower right")
    fig.suptitle("Mean capacity factor per variant (raw 11 km is not downscaled: different level)", fontsize=10, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def _fig_rcp_gap(gap, out):
    methods = ["raw_11km", "raw_anomaly"] + VARIANTS
    years = list(gap.nexus_year.unique())
    x = np.arange(len(years))
    width = 0.8 / len(methods)
    fig, ax = plt.subplots(figsize=(10, 5))
    for k, m in enumerate(methods):
        vals = [gap[(gap.nexus_year == y) & (gap.method == m)].cf_rcp85_vs_rcp26_pct.iloc[0] for y in years]
        bars = ax.bar(x + (k - (len(methods) - 1) / 2) * width, vals, width * 0.92, color=COLORS[m], label=LABELS[m])
        ax.bar_label(bars, fmt="%+.1f", fontsize=7, padding=2)
    ax.axhline(0, color="#0b0b0b", linewidth=0.8)
    ax.set_xticks(x, [str(y) for y in years])
    ax.set_ylabel("CF rcp85 vs rcp26 (%)")
    ax.set_title("CF rcp85 vs rcp26. Pink = model years relative to their own run's reference climate,\n"
                 "the target of a separate reference per RCP. Yellow also contains the difference between the runs' climates.",
                 loc="left", fontsize=9)
    ax.legend(fontsize=8, frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.1))
    _style(ax)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def _panel_grid(cases):
    rcps = sorted({c[0] for c in cases})
    years = sorted({c[1] for c in cases})
    fig, axes = plt.subplots(len(rcps), len(years), figsize=(4.2 * len(years), 3.2 * len(rcps)),
                             sharex=True, sharey=True, squeeze=False)
    return fig, axes, rcps, years


def _fig_monthly(series, obs_series, time_index, out):
    fig, axes, rcps, years = _panel_grid(series.keys())
    months = pd.DatetimeIndex(time_index).month
    obs_m = pd.Series(obs_series["region_cf"]).groupby(months).mean()
    for i, rcp in enumerate(rcps):
        for j, y in enumerate(years):
            ax = axes[i, j]
            ax.plot(obs_m.index, obs_m.values, color=COLORS["windtopo_2016"], linewidth=2, linestyle="--",
                    label=LABELS["windtopo_2016"])
            for m in VARIANTS:
                s = series[(rcp, y)][m]
                mm = pd.Series(s["region_cf"]).groupby(months).mean()
                ax.plot(mm.index, mm.values, color=COLORS[m], linewidth=2, label=LABELS[m])
            ax.set_title(f"{rcp}, Nexus {y}", loc="left", fontsize=9)
            ax.set_xticks(range(1, 13), list("JFMAMJJASOND"))
            _style(ax)
    for ax in axes[:, 0]:
        ax.set_ylabel("Monthly mean CF (−)")
    axes[0, -1].legend(fontsize=7, frameon=False)
    fig.suptitle("Seasonal profile of the region-mean CF (WindTopo 2016 has its own weather sequence)",
                 fontsize=10, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def _fig_duration(series, obs_series, out):
    fig, axes, rcps, years = _panel_grid(series.keys())
    hours = np.arange(1, len(obs_series["region_cf"]) + 1)
    for i, rcp in enumerate(rcps):
        for j, y in enumerate(years):
            ax = axes[i, j]
            ax.plot(hours, np.sort(obs_series["region_cf"])[::-1], color=COLORS["windtopo_2016"],
                    linewidth=2, linestyle="--", label=LABELS["windtopo_2016"])
            for m in VARIANTS:
                ax.plot(hours, np.sort(series[(rcp, y)][m]["region_cf"])[::-1], color=COLORS[m],
                        linewidth=2, label=LABELS[m])
            ax.set_title(f"{rcp}, Nexus {y}", loc="left", fontsize=9)
            _style(ax)
    for ax in axes[-1, :]:
        ax.set_xlabel("Hours of the year, sorted")
    for ax in axes[:, 0]:
        ax.set_ylabel("Region-mean CF (−)")
    axes[0, -1].legend(fontsize=7, frameon=False)
    fig.suptitle("Duration curves of the region-mean hourly CF", fontsize=10, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def _fig_pixel_scatter(series, obs_series, rcp, year, out):
    """Per-pixel mean CF against WindTopo: the spatial pattern must survive downscaling."""
    obs = obs_series["pixel_mean_cf"]
    fig, axes = plt.subplots(1, len(VARIANTS), figsize=(4.2 * len(VARIANTS), 4), sharex=True, sharey=True)
    lim = [0, float(np.nanmax(obs)) * 1.15]
    for ax, m in zip(axes, VARIANTS):
        v = series[(rcp, year)][m]["pixel_mean_cf"]
        ax.scatter(obs, v, s=2, color=COLORS[m], alpha=0.4, linewidths=0)
        ax.plot(lim, lim, color="#0b0b0b", linewidth=0.8)
        ratio = np.nanmean(v) / np.nanmean(obs)
        ax.set_title(f"{LABELS[m]}\nregion mean ×{ratio:.3f} vs WindTopo", loc="left", fontsize=9)
        ax.set_xlabel("WindTopo 2016 pixel mean CF (−)")
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        _style(ax)
    axes[0].set_ylabel(f"Downscaled pixel mean CF (−), {rcp} Nexus {year}")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def _fig_week(series, rcp, year, time_index, out):
    """One winter week of region-mean wind: downscaled variants follow the model sequence."""
    t = pd.DatetimeIndex(time_index)
    sel = slice(24 * 14, 24 * 21)  # 15–21 January
    fig, ax = plt.subplots(figsize=(10, 3.6))
    s = series[(rcp, year)]
    ax.plot(t[sel], s["raw_11km"]["region_ws"][sel], color=COLORS["raw_11km"], linewidth=2, label=LABELS["raw_11km"])
    for m in VARIANTS:
        ax.plot(t[sel], s[m]["region_ws"][sel], color=COLORS[m], linewidth=2, label=LABELS[m])
    ax.set_ylabel("Region-mean wind 100 m (m/s)")
    ax.set_title(f"{rcp}, Nexus {year}: example week. Same timing, different level",
                 loc="left", fontsize=10)
    ax.legend(fontsize=8, frameon=False, ncol=2)
    _style(ax)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


# =============================================================================
# README
# =============================================================================

def _write_readme(out_dir, cfg_region, n_px, n_cells, simh_years, pooled_years, summary, gap, ref_table):
    def md(df):
        cols = list(df.columns)
        lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
        lines += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
        return "\n".join(lines)

    gap_wide = gap.pivot(index="nexus_year", columns="method", values="cf_rcp85_vs_rcp26_pct")
    gap_wide = gap_wide[["raw_11km", "raw_anomaly"] + VARIANTS].rename(columns=LABELS).reset_index()
    lvl = summary[summary.method.isin(VARIANTS)].pivot_table(
        index=["rcp", "nexus_year", "source_year"], columns="method", values="cf_vs_windtopo_pct").reset_index()
    lvl = lvl[["rcp", "nexus_year", "source_year"] + VARIANTS].rename(columns=LABELS)

    text = f"""# Downscaling test region: results

Generated by `experiments/compare_downscaling_region.py`. Test region lat {cfg_region['lat']}, lon {cfg_region['lon']}:
{n_px} valid WindTopo pixels in {n_cells} coarse 11 km cells. Turbine: see `summary.csv`.
Background and reasoning: `docs/downscaling_qdm_discussion.md`.

## What is compared

| Name | Meaning |
|---|---|
| {LABELS['windtopo_2016']} | Observed reference (one real year). Level target of all variants. |
| {LABELS['raw_11km']} | Climate model without downscaling (nearest 11 km cell). Different level than WindTopo. |
| {LABELS['raw_anomaly']} | Raw model CF of the target year divided by its own run's mean over the reference window. |
| {LABELS['old_cmethods_2016']} | Current pipeline: cmethods QDM (value bins), reference = model year 2016 of the same RCP. |
| {LABELS['pct_2016']} | New percentile QDM (1–99 %, constant tails), still reference 2016. Shows the effect of the percentile change alone. |
| {LABELS['pct_pooled']} | New percentile QDM, reference = model years {pooled_years[0]}–{pooled_years[-1]} of the same RCP ({len(pooled_years)} years; configured {simh_years}). |

## 1. How strongly does the reference year matter? (`fig1_reference_years.png`, `reference_years.csv`)

The QDM delta is `target year / reference`. A reference year that is calmer than the model climate
inflates every target year, and vice versa. This table shows the raw model CF of the single year 2016
against the pooled reference:

{md(ref_table)}

## 2. RCP difference (`fig3_rcp_gap.png`, `rcp_gap.csv`)

CF rcp85 relative to rcp26 in %. Two raw benchmarks:

- *{LABELS['raw_11km']}*: the full difference between the two model runs. It also contains the
  difference between the runs' own reference climates, which is internal variability of the two runs
  (the forcing barely differs before 2035), see section 1.
- *{LABELS['raw_anomaly']}*: how windy each target year is relative to its own run. A separate
  reference per RCP removes the difference between the runs' climates by design, so the pooled
  variant should be close to this column. The single-year variants are shifted by the 2016 noise.

{md(gap_wide)}

## 3. Level relative to WindTopo (`fig2_mean_cf.png`, `summary.csv`)

Mean CF relative to WindTopo 2016 in %. This is the net effect of the delta for each target year;
it should reflect how windy the target year is in the model, not the reference year noise.

{md(lvl)}

## 4. Profiles and spatial pattern

- `fig4_monthly_cf.png`: monthly mean CF of the region. The variants share the model's weather sequence,
  WindTopo has the real 2016 sequence, so month-to-month shapes differ by nature.
- `fig5_duration_curves.png`: sorted hourly region-mean CF. Shows whether the distribution of hours
  (calm hours, full-load hours) changes between variants.
- `fig6_pixel_scatter_*.png`: per-pixel mean CF against WindTopo. Points on a line through the origin
  mean the spatial pattern of WindTopo is kept and only scaled.
- `fig7_example_week_*.png`: one January week. All variants follow the timing of the model; they
  differ only in level.
- `summary.csv` column `corr_hourly_with_model`: correlation of the region-mean hourly wind with the
  raw model. Values close to 1 confirm the target year's sequence is kept.

## Files

| File | Content |
|---|---|
| `summary.csv` | One row per variant × RCP × year: mean wind, mean CF, full-load hours, change vs WindTopo, P10/P90 of hourly region CF, correlation with the model |
| `rcp_gap.csv` | CF rcp26, CF rcp85 and the difference in % per variant and Nexus year |
| `reference_years.csv` | Raw model CF per year and RCP in the test region (basis of figure 1) |
| `pixel_mean_cf.nc` | Per-pixel mean CF for every variant × RCP × year, with lat/lon, for maps in QGIS |
| `fig*.png` | Figures described above |
"""
    Path(out_dir, "README.md").write_text(text, encoding="utf-8")


# =============================================================================
# Main
# =============================================================================

def main(config_path=CONFIG_PATH):
    with open(config_path, "rb") as f:
        config = tomllib.load(f)
    proc, paths = config["processing"], config["paths"]
    region = config["test_region"]
    year_map = config["year_map"]
    scenarios = proc["rcps"]
    simh_years = proc["reference_years"]
    ref_year = simh_years[0]  # the single-year variants use the first reference year
    n_quantiles = OLD_PIPELINE_N_QUANTILES
    n_percentiles = proc.get("n_percentiles", 99)
    turbine_type = proc.get("turbine_type", "E-92/2350")
    climate_dir = paths["climate_3h_11km_dir"]
    climate_model = proc["climate_model"]
    out_dir = region["out_dir"]
    os.makedirs(out_dir, exist_ok=True)

    # --- observations in the region ---
    obs_nc = os.path.join(paths["wind_historical_nc_dir"], "WindTopo_windspeed_100m_res5x.nc")
    log.info(f"Loading WindTopo for lat {region['lat']}, lon {region['lon']} …")
    obs_px, lat_px, lon_px, obs_time = _load_obs_region(obs_nc, region["lat"], region["lon"])
    n_px = obs_px.shape[1]

    # --- pixel → coarse cell mapping (same nearest-neighbour rule as Stage 1) ---
    with xr.open_dataset(_climate_file(climate_dir, climate_model, scenarios[0])) as ds:
        sim_lat, sim_lon = ds.lat.values, ds.lon.values
    la, lo = np.meshgrid(sim_lat, sim_lon, indexing="ij")
    _, nn_idx = cKDTree(np.column_stack([la.ravel(), lo.ravel()])).query(np.column_stack([lat_px, lon_px]))
    used_cells, cell_of_pixel = np.unique(nn_idx, return_inverse=True)
    px_per_cell = np.bincount(cell_of_pixel)
    log.info(f"{n_px} valid pixels in {len(used_cells)} coarse cells")

    # --- power curve and WindTopo reference ---
    pc = compute_smooth_power_curve(turbine_type)
    cf_fn = _make_cf(pc[turbine_type.replace("/", "_")])
    obs_ws_mean = float(np.nanmean(obs_px))
    obs_cf_mean = float(np.nanmean(cf_fn(obs_px)))
    obs_row, obs_series = _metrics(obs_px, cf_fn, obs_ws_mean, obs_cf_mean)

    rows = [{"method": "windtopo_2016", "rcp": "-", "nexus_year": "-", "source_year": 2016, **obs_row}]
    series, yearly, ref_rows, pooled_years, clim = {}, {}, [], [], {}

    for rcp in scenarios:
        log.info(f"=== {rcp} ===")
        with xr.open_dataset(_climate_file(climate_dir, climate_model, rcp)) as ds:
            wind_3h = ds["wind100m"].load()

        # Raw model CF per year (3-hourly is enough for annual means). Computed per cell and
        # weighted by pixel count, which equals the mean over the region's pixels.
        cell_3h = wind_3h.values.reshape(len(wind_3h.time), -1)[:, used_cells]
        years_all = wind_3h.time.dt.year.values
        yearly[rcp] = pd.Series({
            int(y): float(np.average(np.nanmean(cf_fn(cell_3h[years_all == y]), axis=0), weights=px_per_cell))
            for y in np.unique(years_all)
        })

        simh_single_da = _hourly_year(wind_3h, ref_year)
        simh_single = _to_cells(simh_single_da, used_cells)
        simh_pooled_da, pooled_years = build_pooled_simh(simh_years, _climate_file(climate_dir, climate_model, rcp))
        simh_pooled = _to_cells(simh_pooled_da, used_cells)
        del simh_pooled_da

        pool = yearly[rcp][(yearly[rcp].index >= simh_years[0]) & (yearly[rcp].index <= simh_years[1])]
        clim[rcp] = pool.mean()
        ref_rows.append({
            "rcp": rcp,
            "raw_cf_2016": round(yearly[rcp].loc[ref_year], 4),
            f"raw_cf_pooled_{simh_years[0]}_{simh_years[1]}": round(pool.mean(), 4),
            "2016_vs_pooled_pct": round((yearly[rcp].loc[ref_year] / pool.mean() - 1) * 100, 1),
            "year_to_year_std_pct": round(pool.std() / pool.mean() * 100, 1),
        })

        obs_da = xr.DataArray(obs_px, dims=["time", "pixel"], coords={"time": obs_time}, name="wind100m")
        simh_single_px = xr.DataArray(simh_single[:, cell_of_pixel], dims=["time", "pixel"],
                                      coords={"time": simh_single_da.time.values}, name="wind100m")

        for nexus_year, src_year in year_map[rcp].items():
            log.info(f"  {rcp} Nexus {nexus_year} (model {src_year})")
            simp_hourly = _hourly_year(wind_3h, src_year)
            simp_cells = _to_cells(simp_hourly, used_cells)
            simp_px = simp_cells[:, cell_of_pixel]
            simp_region = simp_px.mean(axis=1)
            key = (rcp, int(nexus_year))
            series[key] = {}
            meta = {"rcp": rcp, "nexus_year": int(nexus_year), "source_year": src_year}

            fields = {"raw_11km": simp_px}
            old = apply_delta_quantile_mapping(
                obs=obs_da, simh=simh_single_px,
                simp=xr.DataArray(simp_px, dims=["time", "pixel"], coords={"time": simp_hourly.time.values}, name="wind100m"),
                variable_name="wind100m", n_quantiles=n_quantiles,
            )
            fields["old_cmethods_2016"] = old.transpose("time", "pixel").values.astype(np.float32)
            fields["pct_2016"] = apply_pooled_percentile_qdm(obs_px, simh_single, simp_cells, cell_of_pixel, n_percentiles)
            fields["pct_pooled"] = apply_pooled_percentile_qdm(obs_px, simh_pooled, simp_cells, cell_of_pixel, n_percentiles)

            for m, ws in fields.items():
                row, s = _metrics(ws, cf_fn, obs_ws_mean, obs_cf_mean, simp_region)
                rows.append({"method": m, **meta, **row})
                series[key][m] = s
            del fields, old

    summary = pd.DataFrame(rows)
    summary.insert(4, "turbine", turbine_type)
    summary.to_csv(os.path.join(out_dir, "summary.csv"), index=False)

    # RCP gap per method and Nexus year
    s = summary[summary.method != "windtopo_2016"]
    gap = s.pivot_table(index=["nexus_year", "method"], columns="rcp", values="mean_cf").reset_index()
    anomaly = pd.DataFrame([
        {"nexus_year": int(ny), "method": "raw_anomaly", **{
            r: round(yearly[r].loc[year_map[r][ny]] / clim[r], 4) for r in ("rcp26", "rcp85")}}
        for ny in year_map["rcp26"] if all(r in yearly for r in ("rcp26", "rcp85"))
    ])
    gap = pd.concat([gap, anomaly], ignore_index=True)
    gap["cf_rcp85_vs_rcp26_pct"] = ((gap["rcp85"] / gap["rcp26"] - 1) * 100).round(1)
    gap = gap.rename(columns={"rcp26": "cf_rcp26", "rcp85": "cf_rcp85"})
    gap.to_csv(os.path.join(out_dir, "rcp_gap.csv"), index=False)

    ref_table = pd.DataFrame(ref_rows)
    pd.DataFrame(yearly).rename_axis("year").to_csv(os.path.join(out_dir, "reference_years.csv"))

    # Per-pixel mean CF for maps
    ds_px = xr.Dataset(coords={"lat": ("pixel", lat_px), "lon": ("pixel", lon_px)})
    ds_px["windtopo_2016"] = ("pixel", obs_series["pixel_mean_cf"])
    for (rcp, y), d in series.items():
        for m, v in d.items():
            ds_px[f"{m}_{rcp}_{y}"] = ("pixel", v["pixel_mean_cf"])
    ds_px.to_netcdf(os.path.join(out_dir, "pixel_mean_cf.nc"))

    # Figures
    time_index = pd.date_range("2021-01-01", periods=len(obs_series["region_cf"]), freq="h")  # 365-day axis
    _fig_reference_years(yearly, simh_years, year_map, os.path.join(out_dir, "fig1_reference_years.png"))
    _fig_mean_cf(s, obs_cf_mean, os.path.join(out_dir, "fig2_mean_cf.png"))
    _fig_rcp_gap(gap, os.path.join(out_dir, "fig3_rcp_gap.png"))
    _fig_monthly(series, obs_series, time_index, os.path.join(out_dir, "fig4_monthly_cf.png"))
    _fig_duration(series, obs_series, os.path.join(out_dir, "fig5_duration_curves.png"))
    first_year = min(y for _, y in series)
    for rcp in scenarios:
        _fig_pixel_scatter(series, obs_series, rcp, first_year,
                           os.path.join(out_dir, f"fig6_pixel_scatter_{rcp}_{first_year}.png"))
        _fig_week(series, rcp, first_year, time_index,
                  os.path.join(out_dir, f"fig7_example_week_{rcp}_{first_year}.png"))

    _write_readme(out_dir, region, n_px, len(used_cells), simh_years, pooled_years, s, gap, ref_table)
    log.info(f"Done. Results in {out_dir} (start with README.md)")


if __name__ == "__main__":
    main()
