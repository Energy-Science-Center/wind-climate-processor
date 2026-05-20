"""
Compare old (QDM) vs new (delta-only) downscaled wind speed datasets.
Author: Jara Spaete
Created: 2026-04-15

Problem being checked:
  In the old QDM dataset, RCP 8.5 was artificially inflated relative to RCP 2.6
  because 2016 (the calibration year) happened to be anomalously weak for RCP 8.5,
  causing QDM to over-correct all future values upward.  The new delta-only approach
  should remove this artefact.

Data
----
Old (QDM)  rcp26 : downscaled_data/quantile-delta-mapping/wind_speed_100m_downscaled_rcp26.nc  → 2030, 2039, 2050
Old (QDM)  rcp85 : downscaled_data/quantile-delta-mapping/wind_speed_100m_downscaled_rcp85.nc  → 2030, 2042, 2048
New (delta)rcp26 : downscaled_data/wind_speed_100m_downscaled_rcp26_{year}.nc                  → 2030, 2039, 2050
New (delta)rcp85 : downscaled_data/wind_speed_100m_downscaled_rcp85.nc                         → (2048 so far)

Missing files/years are skipped gracefully with a warning.

All downscaled files are on the ~250 m (852 × 1319) grid.
Spatial sampling: turbine locations from the combined placement GeoJSON
(nearest-neighbour KDTree), consistent with all other test scripts.

Year mapping (from run_pipeline.toml):
  rcp26: nominal 2030 → actual 2030 | 2040 → 2039 | 2050 → 2050
  rcp85: nominal 2030 → actual 2030 | 2040 → 2042 | 2050 → 2048

Plots
-----
Plot 1 — Annual mean wind speed, old vs new (grouped bar chart, 2 panels)
Plot 2 — 2016 calibration sanity check (2 sub-plots):
           2a: raw 3h/11km RCP + historic 2016
           2b: downscaled 2030 old vs new (earliest available)
Plot 3 — Empirical CDF per nominal year, old vs new × rcp26 vs rcp85

Outputs saved to modules/test_files/.
"""

import os
import warnings
import numpy as np
import pandas as pd
import geopandas as gpd
import xarray as xr
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from pathlib import Path
from scipy.spatial import KDTree

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

# =============================================================================
# Run flags
# =============================================================================

RUN_PLOT1    = False   # Annual mean bar chart (old vs new)
RUN_PLOT2    = False   # 2016 calibration check (raw + downscaled 2030)
RUN_PLOT3    = False   # CDF comparison per nominal year
RUN_PLOT4    = True    # 11 km 3h raw vs delta-mapping, per RCP and year
FORCE_RELOAD = False   # True → ignore cache and re-read all NC files

# =============================================================================
# Paths
# =============================================================================

GEOJSON = (
    "data/3_final_files/wind/turbine_placement/geojson/combined"
    "/turbine_placement_CH3Div_pa_current_adjusted__Wind_Szenario3.geojson"
)
DOWNSCALED_OLD = {
    "rcp26": "data/1_inputs/climate_wind/downscaled_data/quantile-delta-mapping"
             "/wind_speed_100m_downscaled_rcp26.nc",
    "rcp85": "data/1_inputs/climate_wind/downscaled_data/quantile-delta-mapping"
             "/wind_speed_100m_downscaled_rcp85.nc",
}
DOWNSCALED_NEW_DIR = "data/1_inputs/climate_wind/downscaled_data"
# New files may be split per year (wind_speed_100m_downscaled_{rcp}_{year}.nc)
# or combined (wind_speed_100m_downscaled_{rcp}.nc) — resolve_new_path() handles both.
RAW_NC_DIR     = "data/1_inputs/climate_wind/wind_speed_3h_11km"
RAW_NC_PATTERN = "wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_{rcp}.nc"
HISTORICAL_MEAN_TIF = (
    "data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution"
    "/WindTopo_windspeed_100m_res5x_mean.tif"
)
DS_VAR          = "wind100m"
DS_FILL         = -9999.0

CONFIG_PATH = "modules_playlist/run_pipeline.toml"
OUT_DIR     = Path(__file__).parent
CACHE_PATH  = Path(__file__).parent / "compare_downscaled_cache.npz"

# Diagnostic mean files written by wind_bias_correction.py (one per rcp × actual year)
DIAG_DIR = Path("data/1_inputs/climate_wind/downscaled_data")

# =============================================================================
# Year mapping  (nominal → actual source year per RCP)
# =============================================================================

YEAR_MAP = {
    "rcp26": {2030: 2030, 2040: 2039, 2050: 2050},
    "rcp85": {2030: 2030, 2040: 2042, 2050: 2048},
}
NOMINAL_YEARS = [2030, 2040, 2050]

# =============================================================================
# Config / dask
# =============================================================================

def load_performance_cfg(config_path: str) -> tuple:
    with open(config_path, "rb") as f:
        cfg = tomllib.load(f)
    perf = cfg.get("performance", {})
    return perf.get("available_ram_gb", 0), perf.get("dask_threads", 0)

# =============================================================================
# KDTree helpers
# =============================================================================

def build_kdtree(da: xr.DataArray):
    lats = da["lat"].values
    lons = da["lon"].values
    lon_grid, lat_grid = np.meshgrid(lons, lats)
    flat_lats = lat_grid.ravel()
    flat_lons = lon_grid.ravel()
    tree = KDTree(np.column_stack([flat_lats, flat_lons]))
    return tree, len(lons)


def unique_cells_for_gdf(gdf: gpd.GeoDataFrame, kdtree: KDTree):
    pts = np.column_stack([gdf.geometry.y.values, gdf.geometry.x.values])
    _, idx = kdtree.query(pts)
    return np.unique(idx, return_inverse=True)   # unique_cells, inverse


def resolve_new_path(rcp: str, actual_year: int) -> str | None:
    """
    Locate the new downscaled NC file for a given rcp + actual year.

    Priority:
      1. Year-specific file: wind_speed_100m_downscaled_{rcp}_{actual_year}.nc
      2. Combined file:      wind_speed_100m_downscaled_{rcp}.nc
    Returns None if neither exists.
    """
    base = Path(DOWNSCALED_NEW_DIR)
    year_path = base / f"wind_speed_100m_downscaled_{rcp}_{actual_year}.nc"
    if year_path.exists():
        return str(year_path)
    combined = base / f"wind_speed_100m_downscaled_{rcp}.nc"
    if combined.exists():
        return str(combined)
    return None

# =============================================================================
# Data extraction
# =============================================================================

# Module-level caches — persist across calls within a single run
_da_cache: dict = {}   # path → xr.DataArray  (open file handle, lazy)
_np_cache: dict = {}   # path → np.ndarray    (full array loaded into RAM)


def load_downscaled_year(path: str, actual_year: int,
                          u_rows: np.ndarray, u_cols: np.ndarray,
                          available_ram_gb: float) -> np.ndarray | None:
    """
    Load one year from a downscaled NC file at the unique turbine cells.

    Level-1 cache: the DataArray (file handle) is kept open per path.
    Level-1 cache: when the full file fits in RAM, the numpy array is loaded
    once and reused for all subsequent year requests from the same file.

    Returns a 1-D array of valid wind speed values, or None if the file or
    year is missing.
    """
    if not os.path.exists(path):
        warnings.warn(f"  SKIP — file not found: {path}")
        return None

    # Open file once per path
    if path not in _da_cache:
        ds = xr.open_dataset(path, chunks={"time": -1, "lat": -1, "lon": -1})
        _da_cache[path] = ds[DS_VAR]
    da = _da_cache[path]

    # Year presence check
    years_in_file = da.time.dt.year.values
    if actual_year not in years_in_file:
        warnings.warn(f"  SKIP — year {actual_year} not in {Path(path).name}")
        return None

    full_gb = da.time.size * len(da["lat"]) * len(da["lon"]) * 4 / 1e9

    if available_ram_gb > 0 and full_gb <= available_ram_gb:
        # Load full array once; reuse numpy cache for subsequent years
        if path not in _np_cache:
            print(f"    Loading full array ({full_gb:.1f} GB) into RAM …",
                  end=" ", flush=True)
            arr = da.values.astype(float)
            arr[arr == DS_FILL] = np.nan
            _np_cache[path] = arr
            print("done  (cached for this run)")
        full_np    = _np_cache[path]
        t_mask     = years_in_file == actual_year
        profiles   = full_np[t_mask][:, u_rows, u_cols]
    else:
        da_year = da.sel(time=da.time.dt.year == actual_year)
        row_idx = xr.DataArray(u_rows, dims="cell")
        col_idx = xr.DataArray(u_cols, dims="cell")
        n_el    = da_year.time.size * len(u_rows)
        print(f"    Extracting {len(u_rows)} cells ({n_el*4/1e9:.3f} GB) via dask …",
              end=" ", flush=True)
        profiles = da_year.isel(lat=row_idx, lon=col_idx).compute().values.astype(float)
        profiles[profiles == DS_FILL] = np.nan
        print("done")

    vals = profiles.ravel()
    return vals[~np.isnan(vals)]


def load_raw_year(rcp: str, year: int, gdf: gpd.GeoDataFrame,
                  available_ram_gb: float) -> np.ndarray:
    """Load wind speeds for a given year from the 3-hourly 11 km raw RCP NC at turbine cells."""
    path = os.path.join(RAW_NC_DIR, RAW_NC_PATTERN.format(rcp=rcp))
    ds   = xr.open_dataset(path, chunks={"time": -1, "lat": -1, "lon": -1})
    da   = ds[list(ds.data_vars)[0]]

    tree, n_lons = build_kdtree(da)
    u_cells, _   = unique_cells_for_gdf(gdf, tree)
    u_rows = u_cells // n_lons
    u_cols = u_cells % n_lons

    da_year = da.sel(time=da.time.dt.year == year)
    gb      = da_year.time.size * len(da["lat"]) * len(da["lon"]) * 4 / 1e9

    if available_ram_gb > 0 and gb <= available_ram_gb:
        year_np = da_year.values
    else:
        year_np = da_year.compute().values

    # Strip leap day so all years are comparable at 3h × 365 d = 2920 steps
    t = pd.DatetimeIndex(da_year.time.values)
    year_np = year_np[~((t.month == 2) & (t.day == 29))]

    profiles = year_np[:, u_rows, u_cols].ravel().astype(float)
    return profiles[~np.isnan(profiles)]


def load_raw_2016(rcp: str, gdf: gpd.GeoDataFrame,
                  available_ram_gb: float) -> np.ndarray:
    return load_raw_year(rcp, 2016, gdf, available_ram_gb)


def sample_tif_at_turbines(tif_path: str, gdf: gpd.GeoDataFrame) -> np.ndarray:
    """
    Sample a GeoTIFF at each turbine location and return a 1-D array of values.

    Handles CRS mismatch: turbine coordinates are reprojected to the TIF's
    native CRS before sampling, so no CRS assumption is hardcoded.
    """
    import rasterio

    with rasterio.open(tif_path) as src:
        tif_crs = src.crs

        # Reproject turbines to TIF CRS if needed
        if gdf.crs.to_epsg() != tif_crs.to_epsg():
            gdf_proj = gdf.to_crs(tif_crs)
        else:
            gdf_proj = gdf

        coords = [(geom.x, geom.y) for geom in gdf_proj.geometry]
        values = np.array([v[0] for v in src.sample(coords)], dtype=float)

        nodata = src.nodata
        if nodata is not None:
            values[values == nodata] = np.nan

    return values[~np.isnan(values)]

# =============================================================================
# Persistent cache  (Level 2 — across runs)
# =============================================================================

def update_cache(path: Path, new_means: dict, new_cdfs: dict,
                 historic_ws: float | None, raw_means: dict) -> None:
    """
    Merge new data into the existing npz cache (or create it if absent).
    Existing keys are preserved; only new/updated keys are written.
    """
    # Load existing arrays so we don't lose previously cached data
    arrays: dict = {}
    if path.exists():
        data = np.load(path, allow_pickle=False)
        arrays = {k: data[k] for k in data.files}

    if historic_ws is not None:
        arrays["historic_ws"] = np.array(historic_ws)
    for k, v in raw_means.items():
        arrays[f"raw__{k}"] = np.array(v)

    for (version, rcp, nominal_year), val in new_means.items():
        key = f"means__{version}__{rcp}__{nominal_year}"
        arrays[key] = np.array(val if val is not None else np.nan)

    for (version, rcp, nominal_year), val in new_cdfs.items():
        if val is not None and len(val) > 0:
            key = f"cdfs__{version}__{rcp}__{nominal_year}"
            arrays[key] = val

    np.savez_compressed(path, **arrays)
    n_means = sum(1 for k in arrays if k.startswith("means__"))
    n_cdfs  = sum(1 for k in arrays if k.startswith("cdfs__"))
    print(f"  Cache updated: {path.name}  ({n_means} means, {n_cdfs} CDFs stored)")


def load_cache(path: Path) -> dict | None:
    """
    Load cache from npz.  Returns None if file does not exist.

    Keys present in the npz are populated; keys absent are simply not in the
    returned dicts (not pre-filled with None).  This lets the caller
    distinguish 'was attempted and skipped' (key present, value NaN/None)
    from 'was never attempted' (key absent).
    """
    if not path.exists():
        return None

    print(f"  Cache hit — loading from {path.name}")
    data = np.load(path, allow_pickle=False)

    historic_ws = float(data["historic_ws"]) if "historic_ws" in data.files else None
    raw_means: dict = {}
    means: dict     = {}
    cdfs: dict      = {}

    for key in data.files:
        if key.startswith("raw__"):
            raw_means[key[5:]] = float(data[key])
        elif key.startswith("means__"):
            _, version, rcp, year = key.split("__")
            val = float(data[key])
            means[(version, rcp, int(year))] = None if np.isnan(val) else val
        elif key.startswith("cdfs__"):
            _, version, rcp, year = key.split("__")
            cdfs[(version, rcp, int(year))] = data[key]

    return {"means": means, "cdfs": cdfs,
            "historic_ws": historic_ws, "raw_means": raw_means}

# =============================================================================
# Plotting helpers
# =============================================================================

COLORS = {"rcp26": "#4575b4", "rcp85": "#d73027"}
LABELS = {"rcp26": "RCP 2.6", "rcp85": "RCP 8.5"}
def ecdf(data: np.ndarray):
    s = np.sort(data)
    p = np.arange(1, len(s) + 1) / len(s)
    return s, p

# =============================================================================
# Plot 1 — Annual mean wind speed, old vs new
# =============================================================================

def plot1_annual_means(means: dict, out_path: Path, historic_ws: float) -> None:
    """
    Grouped bar chart: nominal years on x-axis, rcp26/85 side by side.
    Left panel = old QDM, right panel = new delta-only.

    means: {(version, rcp, nominal_year): float or None}
    """
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    versions  = [("old", "Old (QDM)"), ("new", "New (delta-only)")]
    x         = np.arange(len(NOMINAL_YEARS))
    width     = 0.35

    for ax, (version, title) in zip(axes, versions):
        for i, rcp in enumerate(["rcp26", "rcp85"]):
            vals    = [means.get((version, rcp, ny)) for ny in NOMINAL_YEARS]
            heights = [v if v is not None else 0  for v in vals]
            alphas  = [1.0 if v is not None else 0.0 for v in vals]
            offset  = width * (i - 0.5)
            bars    = ax.bar(x + offset, heights, width * 0.9,
                             color=COLORS[rcp], label=LABELS[rcp])
            # Grey out / hatch missing bars
            for bar, v in zip(bars, vals):
                if v is None:
                    bar.set_facecolor("lightgrey")
                    bar.set_hatch("//")
                    bar.set_edgecolor("grey")
                    bar.set_height(0.1)   # tiny stub so it's visible

        ax.axhline(historic_ws, color="k", linewidth=1.2, linestyle="--",
                   label=f"Historic 2016 ({historic_ws:.2f} m/s)")
        ax.set_title(title, fontsize=11)
        ax.set_xticks(x)
        ax.set_xticklabels([str(y) for y in NOMINAL_YEARS])
        ax.set_xlabel("Nominal year", fontsize=10)
        ax.grid(axis="y", linewidth=0.4, alpha=0.5)

    axes[0].set_ylabel("Spatially averaged wind speed  [m/s]", fontsize=10)
    axes[0].legend(fontsize=9)

    # Subtitle: actual source years used
    subtitle_lines = [
        f"rcp26 actual years: " + ", ".join(f"{n}→{a}" for n, a in YEAR_MAP["rcp26"].items()),
        f"rcp85 actual years: " + ", ".join(f"{n}→{a}" for n, a in YEAR_MAP["rcp85"].items()),
    ]
    fig.text(0.5, -0.02, "\n".join(subtitle_lines),
             ha="center", fontsize=8, color="0.4")

    fig.suptitle("Annual mean wind speed — Old QDM vs New delta-only\n"
                 "at turbine locations (nearest-neighbour)", fontsize=12)
    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Plot 1 saved → {out_path}")

# =============================================================================
# Plot 2 — 2016 calibration check
# =============================================================================

def plot2_calibration(raw_means: dict, ds_means_2030: dict, out_path: Path,
                       historic_ws: float) -> None:
    """
    Two-panel figure:
      Left  (2a): Raw 3h/11km + historic 2016 mean wind speed — bar chart
      Right (2b): Downscaled 2030 (earliest available) mean wind speed — bar chart

    raw_means    : {"historic": float, "rcp26": float, "rcp85": float}
    ds_means_2030: {(version, rcp): float or None}  — nominal year 2030
    """
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    # --- 2a: raw 2016 ---
    labels_2a = ["Historic\n(250m, 1h)", "RCP 2.6\n(11km, 3h)", "RCP 8.5\n(11km, 3h)"]
    keys_2a   = ["historic", "rcp26", "rcp85"]
    colors_2a = ["#2c7bb6", COLORS["rcp26"], COLORS["rcp85"]]
    vals_2a   = [raw_means.get(k) for k in keys_2a]

    x1 = np.arange(len(labels_2a))
    for xi, (label, val, col) in enumerate(zip(labels_2a, vals_2a, colors_2a)):
        if val is not None:
            ax1.bar(xi, val, color=col, width=0.6)
            ax1.text(xi, val + 0.02, f"{val:.3f}", ha="center", va="bottom", fontsize=9)

    ax1.axhline(historic_ws, color="k", linewidth=1.2, linestyle="--",
                label=f"Historic ref ({historic_ws:.2f} m/s)")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(labels_2a, fontsize=9)
    ax1.set_title("2a — Raw 2016 wind speed\n(before downscaling / QDM)", fontsize=10)
    ax1.set_ylabel("Mean wind speed  [m/s]", fontsize=10)
    ax1.legend(fontsize=9)
    ax1.grid(axis="y", linewidth=0.4, alpha=0.5)

    # --- 2b: downscaled 2030 ---
    combos_2b  = [("old", "rcp26"), ("old", "rcp85"),
                  ("new", "rcp26"), ("new", "rcp85")]
    labels_2b  = ["Old\nRCP 2.6", "Old\nRCP 8.5", "New\nRCP 2.6", "New\nRCP 8.5"]
    colors_2b  = [COLORS["rcp26"], COLORS["rcp85"],
                  COLORS["rcp26"], COLORS["rcp85"]]
    hatches_2b = ["", "", "//", "//"]

    x2 = np.arange(len(combos_2b))
    for xi, (combo, label, col, hatch) in enumerate(
            zip(combos_2b, labels_2b, colors_2b, hatches_2b)):
        val = ds_means_2030.get(combo)
        if val is not None:
            bar = ax2.bar(xi, val, color=col, width=0.6, hatch=hatch, edgecolor="k")
            ax2.text(xi, val + 0.02, f"{val:.3f}", ha="center", va="bottom", fontsize=9)
        else:
            ax2.bar(xi, 0.1, color="lightgrey", width=0.6, hatch="//", edgecolor="grey")
            ax2.text(xi, 0.15, "N/A", ha="center", va="bottom", fontsize=8, color="grey")

    ax2.axhline(historic_ws, color="k", linewidth=1.2, linestyle="--",
                label=f"Historic ref ({historic_ws:.2f} m/s)")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(labels_2b, fontsize=9)
    ax2.set_title("2b — Downscaled 2030 wind speed\n"
                  "(Old QDM vs New delta-only, actual year 2030)", fontsize=10)
    ax2.set_ylabel("Mean wind speed  [m/s]", fontsize=10)
    ax2.legend(fontsize=9)
    ax2.grid(axis="y", linewidth=0.4, alpha=0.5)

    fig.suptitle("Plot 2 — Calibration year sanity check\n"
                 "New delta-only should match historic (~4.55 m/s) in 2030", fontsize=12)
    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Plot 2 saved → {out_path}")

# =============================================================================
# Plot 3 — CDF comparison per nominal year
# =============================================================================

def plot3_cdfs(cdfs: dict, out_path: Path) -> None:
    """
    One subplot per nominal year.  Each subplot has up to 4 lines:
      rcp26 old, rcp26 new, rcp85 old, rcp85 new.
    Missing data → line skipped.

    cdfs: {(version, rcp, nominal_year): np.ndarray of values or None}
    """
    fig, axes = plt.subplots(1, len(NOMINAL_YEARS), figsize=(15, 5), sharey=True)

    styles = {
        ("old", "rcp26"): dict(color=COLORS["rcp26"], linestyle="-",  linewidth=1.8),
        ("old", "rcp85"): dict(color=COLORS["rcp85"], linestyle="-",  linewidth=1.8),
        ("new", "rcp26"): dict(color=COLORS["rcp26"], linestyle="--", linewidth=1.8),
        ("new", "rcp85"): dict(color=COLORS["rcp85"], linestyle="--", linewidth=1.8),
    }
    line_labels = {
        ("old", "rcp26"): "RCP 2.6  old (QDM)",
        ("old", "rcp85"): "RCP 8.5  old (QDM)",
        ("new", "rcp26"): "RCP 2.6  new (delta)",
        ("new", "rcp85"): "RCP 8.5  new (delta)",
    }

    for ax, nominal_year in zip(axes, NOMINAL_YEARS):
        for (version, rcp), style in styles.items():
            vals = cdfs.get((version, rcp, nominal_year))
            if vals is None or len(vals) == 0:
                continue
            sv, cp = ecdf(vals)
            ax.plot(sv, cp, label=line_labels[(version, rcp)], **style)

        rcp26_actual = YEAR_MAP["rcp26"][nominal_year]
        rcp85_actual = YEAR_MAP["rcp85"][nominal_year]
        ax.set_title(
            f"Nominal {nominal_year}\n"
            f"(rcp26→{rcp26_actual} | rcp85→{rcp85_actual})",
            fontsize=9,
        )
        ax.set_xlabel("Wind speed  [m/s]", fontsize=9)
        ax.grid(True, linewidth=0.4, alpha=0.5)
        ax.legend(fontsize=7)

    axes[0].set_ylabel("Cumulative probability", fontsize=10)
    fig.suptitle("Plot 3 — Empirical CDFs of downscaled wind speed\n"
                 "Old QDM (solid) vs New delta-only (dashed) | "
                 "RCP 2.6 (blue) vs RCP 8.5 (red)\n"
                 "at turbine locations", fontsize=11)
    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Plot 3 saved → {out_path}")

# =============================================================================
# Diagnostic mean loader (reads wind_means_diagnostic_{rcp}_{year}.nc fresh,
# no cache — always reflects the latest run of wind_bias_correction.py)
# =============================================================================

def load_diagnostic_means(rcp: str, actual_year: int) -> dict | None:
    """
    Read mean_obs / mean_simp / mean_corrected from a diagnostic NC file and
    return their spatial nanmean over all valid (non-NaN) pixels.

    Returns None if the file does not exist.
    """
    path = DIAG_DIR / f"wind_means_diagnostic_{rcp}_{actual_year}.nc"
    if not path.exists():
        print(f"  SKIP — not found: {path.name}")
        return None
    # Always open fresh — no caching — so we always reflect the latest run
    with xr.open_dataset(path) as ds:
        result = {
            var: float(np.nanmean(ds[var].values))
            for var in ("mean_obs", "mean_simp", "mean_corrected")
        }
    print(
        f"  {path.name}:  obs={result['mean_obs']:.3f}"
        f"  simp={result['mean_simp']:.3f}"
        f"  corrected={result['mean_corrected']:.3f}"
    )
    return result


def load_all_diagnostic_means() -> dict:
    """
    Load diagnostic means for all RCP × nominal-year combinations.

    Returns {(rcp, nominal_year): {"mean_obs", "mean_simp", "mean_corrected"} | None}
    """
    data: dict = {}
    for rcp in ["rcp26", "rcp85"]:
        for nominal_year in NOMINAL_YEARS:
            actual_year = YEAR_MAP[rcp][nominal_year]
            data[(rcp, nominal_year)] = load_diagnostic_means(rcp, actual_year)
    return data


# =============================================================================
# Plot 4 (diagnostic) — obs / simp / corrected means from diagnostic NC files
# =============================================================================

def plot4_from_diagnostics(diag_data: dict, out_path: Path) -> None:
    """
    Two panels (rcp26 | rcp85).  For each nominal year: three bars —
      • obs mean       (historical reference)
      • simp mean      (raw climate model projection)
      • corrected mean (bias-corrected output)

    Key check: corrected bar should equal simp bar exactly (signal-preserving QDM).
    Data comes straight from wind_means_diagnostic_{rcp}_{year}.nc — never cached.

    diag_data: {(rcp, nominal_year): {"mean_obs", "mean_simp", "mean_corrected"} | None}
    """
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), sharey=True)
    x     = np.arange(len(NOMINAL_YEARS))
    width = 0.25

    bar_styles = {
        "mean_obs":       dict(color="#aec7e8", edgecolor="k", linewidth=0.6),
        "mean_simp":      dict(color="#ffbb78", edgecolor="k", linewidth=0.6),
        "mean_corrected": dict(color="#98df8a", edgecolor="k", linewidth=0.6),
    }
    bar_labels = {
        "mean_obs":       "Obs mean  (historical reference)",
        "mean_simp":      "Simp mean  (raw climate model)",
        "mean_corrected": "Corrected mean  (downscaled output)",
    }
    offsets = {"mean_obs": -width, "mean_simp": 0.0, "mean_corrected": width}

    for ax, rcp in zip(axes, ["rcp26", "rcp85"]):
        for var, offset in offsets.items():
            vals = [
                (diag_data[(rcp, ny)] or {}).get(var)
                for ny in NOMINAL_YEARS
            ]
            bars = ax.bar(
                x + offset, [v if v is not None else 0 for v in vals],
                width * 0.9, label=bar_labels[var], **bar_styles[var]
            )
            for bar, v in zip(bars, vals):
                if v is None:
                    bar.set_facecolor("lightgrey")
                    bar.set_hatch("//")
                    bar.set_height(0.05)
                else:
                    ax.text(
                        bar.get_x() + bar.get_width() / 2, v + 0.02,
                        f"{v:.3f}", ha="center", va="bottom", fontsize=7
                    )

        actual_labels = [f"{ny}\n(→{YEAR_MAP[rcp][ny]})" for ny in NOMINAL_YEARS]
        ax.set_xticks(x)
        ax.set_xticklabels(actual_labels, fontsize=9)
        ax.set_xlabel("Nominal year  (→ actual model year)", fontsize=9)
        ax.set_title(LABELS[rcp], fontsize=11)
        ax.legend(fontsize=8)
        ax.grid(axis="y", linewidth=0.4, alpha=0.5)

    axes[0].set_ylabel("Spatial mean wind speed  [m/s]", fontsize=10)
    fig.suptitle(
        "Plot 4 — Signal preservation check  (from diagnostic NC files, always fresh)\n"
        "corrected mean should equal simp mean  (signal-preserving QDM)\n"
        "Spatial mean over all valid domain pixels",
        fontsize=11,
    )
    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Plot 4 saved → {out_path}")


# =============================================================================
# Plot 4 — 11 km 3h raw vs delta-mapping, per RCP and year
# =============================================================================

def plot4_raw_vs_delta(raw_future: dict, delta_means: dict,
                       historic_ws: float, out_path: Path) -> None:
    """
    Two panels (rcp26 | rcp85).  For each nominal year: two bars side by side —
    11 km 3h raw (coarse model) and delta-mapping downscaled.
    Historic 2016 drawn as a dashed reference line.

    raw_future  : {(rcp, nominal_year): float}   — mean at actual year from raw NC
    delta_means : {(version, rcp, nominal_year): float or None}  — version="new"
    """
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    x     = np.arange(len(NOMINAL_YEARS))
    width = 0.35

    bar_styles = {
        "raw":   dict(color="#7fbfff", edgecolor="k", linewidth=0.6),
        "delta": dict(color="#ff9955", edgecolor="k", linewidth=0.6),
    }

    for ax, rcp in zip(axes, ["rcp26", "rcp85"]):
        raw_vals   = [raw_future.get((rcp, ny))            for ny in NOMINAL_YEARS]
        delta_vals = [delta_means.get(("new", rcp, ny))    for ny in NOMINAL_YEARS]

        def _h(v): return v if v is not None else 0.0

        bars_raw   = ax.bar(x - width / 2, [_h(v) for v in raw_vals],
                            width * 0.9, label="11 km 3h (raw model)", **bar_styles["raw"])
        bars_delta = ax.bar(x + width / 2, [_h(v) for v in delta_vals],
                            width * 0.9, label="Delta-mapping (250 m 1h)", **bar_styles["delta"])

        # Value labels and grey-out missing
        for bars, vals in [(bars_raw, raw_vals), (bars_delta, delta_vals)]:
            for bar, v in zip(bars, vals):
                if v is None:
                    bar.set_facecolor("lightgrey")
                    bar.set_hatch("//")
                    bar.set_height(0.05)
                else:
                    ax.text(bar.get_x() + bar.get_width() / 2, v + 0.03,
                            f"{v:.2f}", ha="center", va="bottom", fontsize=8)

        ax.axhline(historic_ws, color="k", linewidth=1.2, linestyle="--",
                   label=f"Historic 2016 ({historic_ws:.2f} m/s)")

        actual_labels = [f"{ny}\n(→{YEAR_MAP[rcp][ny]})" for ny in NOMINAL_YEARS]
        ax.set_xticks(x)
        ax.set_xticklabels(actual_labels, fontsize=9)
        ax.set_xlabel("Nominal year  (→ actual model year)", fontsize=9)
        ax.set_title(f"{'RCP 2.6' if rcp == 'rcp26' else 'RCP 8.5'}", fontsize=11)
        ax.legend(fontsize=9)
        ax.grid(axis="y", linewidth=0.4, alpha=0.5)

    axes[0].set_ylabel("Mean wind speed at turbine locations  [m/s]", fontsize=10)
    fig.suptitle("11 km 3h raw model  vs  delta-mapping downscaled (250 m 1h)\n"
                 "at turbine locations — annual mean wind speed", fontsize=12)
    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Plot 4 saved → {out_path}")


# =============================================================================
# Main
# =============================================================================

def main():
    import dask

    # --- Performance ---
    available_ram_gb, dask_threads = load_performance_cfg(CONFIG_PATH)
    print(f"Available RAM : {available_ram_gb} GB  |  Dask threads: {dask_threads}")
    if dask_threads > 0:
        dask.config.set(scheduler="threads", num_workers=dask_threads)

    # --- Turbine placements ---
    print(f"\nLoading GeoJSON …")
    gdf = gpd.read_file(GEOJSON)
    if gdf.crs.to_epsg() != 4326:
        gdf = gdf.to_crs("EPSG:4326")
    print(f"  {len(gdf)} turbines")

    # =========================================================================
    # Load existing cache state (or start empty if FORCE_RELOAD)
    # =========================================================================

    if FORCE_RELOAD:
        means, cdfs, historic_ws, raw_means = {}, {}, None, {}
        print("  FORCE_RELOAD — ignoring cache")
    else:
        cache = load_cache(CACHE_PATH)
        if cache is not None:
            means       = cache["means"]
            cdfs        = cache["cdfs"]
            historic_ws = cache["historic_ws"]
            raw_means   = cache["raw_means"]
            n_means = sum(v is not None for v in means.values())
            n_cdfs  = len(cdfs)
            print(f"  {n_means}/{len(means)} means cached  |  {n_cdfs} CDFs cached")
        else:
            means, cdfs, historic_ws, raw_means = {}, {}, None, {}

    # =========================================================================
    # Determine what still needs to be computed
    # =========================================================================

    need_cdf = RUN_PLOT3

    # A combination needs (re)computation when:
    #   • its mean is not yet cached (key absent or None = previously skipped),
    #     AND a file for it now exists  — or —
    #   • its CDF is needed but not yet cached
    to_compute = []
    for version in ["old", "new"]:
        for rcp in ["rcp26", "rcp85"]:
            for nominal_year in NOMINAL_YEARS:
                k = (version, rcp, nominal_year)
                has_mean = k in means and means[k] is not None
                has_cdf  = k in cdfs   # cdfs only stored when non-None
                if has_mean and (has_cdf or not need_cdf):
                    continue            # fully satisfied from cache
                to_compute.append(k)

    any_new_data = False

    if to_compute or historic_ws is None or not raw_means:
        # --- KDTree (all downscaled files share the same 250 m grid) ---
        print("\n  Building KDTree for downscaled grid …")
        ds_ref = xr.open_dataset(DOWNSCALED_OLD["rcp26"])
        da_ref = ds_ref[DS_VAR]
        ds_tree, ds_n_lons = build_kdtree(da_ref)
        ds_u_cells, _ = unique_cells_for_gdf(gdf, ds_tree)
        ds_u_rows = ds_u_cells // ds_n_lons
        ds_u_cols = ds_u_cells % ds_n_lons
        print(f"  {len(gdf)} turbines → {len(ds_u_cells)} unique downscaled cells")

        new_means: dict = {}
        new_cdfs:  dict = {}

        for (version, rcp, nominal_year) in to_compute:
            actual_year = YEAR_MAP[rcp][nominal_year]
            k = (version, rcp, nominal_year)

            # --- Resolve NC path ---
            if version == "old":
                path = DOWNSCALED_OLD[rcp]
                if not Path(path).exists():
                    warnings.warn(f"  SKIP [{version} {rcp} {nominal_year}] — file not found")
                    new_means.setdefault(k, None)
                    continue
            else:
                path = resolve_new_path(rcp, actual_year)
                if path is None:
                    print(f"  SKIP [new {rcp}] nominal {nominal_year} "
                          f"(actual {actual_year}) — no file found")
                    new_means.setdefault(k, None)
                    continue

            has_mean = k in means and means[k] is not None
            print(f"\n  [{version}  {rcp}]  nominal {nominal_year} → actual {actual_year}"
                  f"  ({Path(path).name})", end=" … ")
            vals = load_downscaled_year(
                path, actual_year, ds_u_rows, ds_u_cols, available_ram_gb
            )

            if vals is not None:
                if not has_mean:
                    new_means[k] = float(np.nanmean(vals))
                    print(f"mean = {new_means[k]:.4f} m/s  ({len(vals):,} values)")
                else:
                    print(f"({len(vals):,} values, mean already cached)")
                if need_cdf and k not in cdfs:
                    new_cdfs[k] = vals
            else:
                print("(skipped — year not in file)")
                new_means.setdefault(k, None)

        # Merge into main dicts
        means.update(new_means)
        cdfs.update(new_cdfs)
        any_new_data = bool(new_means or new_cdfs)

        # --- Historic 2016 mean from TIF (if not cached) ---
        if historic_ws is None:
            print("\nSampling historic 2016 mean from TIF …", end=" ", flush=True)
            historic_vals = sample_tif_at_turbines(HISTORICAL_MEAN_TIF, gdf)
            historic_ws   = float(np.nanmean(historic_vals))
            print(f"done  →  {historic_ws:.4f} m/s")
            any_new_data = True

        # --- Raw 2016 from 11 km NC (if not cached) ---
        if not raw_means:
            print("  Loading raw 2016 wind speeds from 11 km NC …")
            raw_means = {"historic": historic_ws}
            for rcp in ["rcp26", "rcp85"]:
                raw_means[rcp] = float(np.mean(load_raw_2016(rcp, gdf, available_ram_gb)))
                print(f"    {rcp} 2016 (raw): {raw_means[rcp]:.4f} m/s")
            any_new_data = True

        # --- Raw future-year means for Plot 4 (cached under raw__rcp__nominalyear) ---
        if RUN_PLOT4:
            for rcp in ["rcp26", "rcp85"]:
                for nominal_year in NOMINAL_YEARS:
                    cache_key = f"{rcp}__{nominal_year}"
                    if cache_key not in raw_means:
                        actual_year = YEAR_MAP[rcp][nominal_year]
                        print(f"  Loading raw {rcp} actual {actual_year} (nominal {nominal_year}) …",
                              end=" ", flush=True)
                        vals = load_raw_year(rcp, actual_year, gdf, available_ram_gb)
                        raw_means[cache_key] = float(np.nanmean(vals))
                        print(f"mean = {raw_means[cache_key]:.4f} m/s")
                        any_new_data = True

        # --- Update cache (merge — never overwrite existing data) ---
        if any_new_data:
            update_cache(CACHE_PATH, new_means, new_cdfs, historic_ws, raw_means)

    else:
        print("  All required data loaded from cache — skipping NC loading")

    # =========================================================================
    # Plot 1 — Annual means
    # =========================================================================

    if RUN_PLOT1:
        print("\n--- Plot 1: Annual mean bar chart ---")
        plot1_annual_means(means, OUT_DIR / "compare_downscaled_plot1_annual_means.png",
                           historic_ws)

    # =========================================================================
    # Plot 2 — Calibration check
    # =========================================================================

    if RUN_PLOT2:
        print("\n--- Plot 2: Calibration check ---")
        ds_means_2030 = {}
        for version in ["old", "new"]:
            for rcp in ["rcp26", "rcp85"]:
                m = means.get((version, rcp, 2030))
                ds_means_2030[(version, rcp)] = m
                status = f"{m:.4f} m/s" if m is not None else "N/A"
                print(f"  [{version} {rcp}] 2030: {status}")

        plot2_calibration(raw_means, ds_means_2030,
                          OUT_DIR / "compare_downscaled_plot2_calibration.png",
                          historic_ws)

    # =========================================================================
    # Plot 3 — CDFs
    # =========================================================================

    if RUN_PLOT3:
        print("\n--- Plot 3: CDF comparison ---")
        plot3_cdfs(cdfs, OUT_DIR / "compare_downscaled_plot3_cdfs.png")

    # =========================================================================
    # Plot 4 — diagnostic means (always fresh from NC files, no cache)
    # =========================================================================

    if RUN_PLOT4:
        print("\n--- Plot 4: diagnostic means (fresh read from NC files) ---")
        diag_data = load_all_diagnostic_means()
        plot4_from_diagnostics(
            diag_data,
            OUT_DIR / "compare_downscaled_plot4_raw_vs_delta.png",
        )

    print("\nDone.")


if __name__ == "__main__":
    main()
