"""
Task 1 — Wind speed bias diagnosis for 2016 (before QDM correction)
Author: Jara Spaete
Created: 2026-04-15

Goal: Determine whether the RCP 8.5 bias relative to the historic reference
(2016) is a bulk/uniform shift or a shape distortion across the wind speed
distribution.

Method:
  For the year 2016, extract wind speed time series at all turbine locations
  (nearest-neighbour assignment) from three datasets:
    - Historic  : 1-hourly ~250 m  WindTopo NC  (8760 h after removing Feb 29)
    - RCP 2.6   : 3-hourly 11 km   climate NC   (2920 steps)
    - RCP 8.5   : 3-hourly 11 km   climate NC   (2920 steps)

  Pool all (cell × time) values per dataset → build empirical CDF.
  Compare CDFs and quantiles to diagnose bias structure.

Outputs (saved to modules/test_files/):
  wind_speed_bias_ecdf_qq.png  — two-panel figure:
      Left  : empirical CDFs of all three datasets
      Right : Q-Q plot (historic quantiles vs RCP 2.6 and RCP 8.5)
  wind_speed_bias_quantiles.csv — quantile table at key percentiles

Interpretation guide (printed to console):
  Bulk shift   → Q-Q plot is a nearly straight line offset from the 1:1 diagonal
  Shape change → Q-Q plot curves away from a straight offset (especially in tails)
"""

import os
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
# Paths
# =============================================================================

GEOJSON = (
    "data/3_final_files/wind/turbine_placement/geojson/combined"
    "/turbine_placement_CH3Div_pa_current_adjusted__Wind_Szenario3.geojson"
)
WIND_NC_DIR     = "data/1_inputs/climate_wind/wind_speed_3h_11km"
WIND_NC_PATTERN = "wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_{rcp}.nc"
HISTORICAL_NC   = (
    "data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution"
    "/WindTopo_windspeed_100m_res5x.nc"
)
HISTORICAL_VAR  = "historical_wind_speed"
HISTORICAL_FILL = -9999.0

OUT_DIR = Path(__file__).parent
OUT_FIG = OUT_DIR / "wind_speed_bias_ecdf_qq.png"
OUT_CSV = OUT_DIR / "wind_speed_bias_quantiles.csv"

YEAR           = 2016
STEPS_3H_YEAR  = 2920
STEPS_3H_LEAP  = 2928
STEPS_1H_YEAR  = 8760
STEPS_1H_LEAP  = 8784

PERCENTILES = [10, 25, 50, 75, 90]
CONFIG_PATH = "modules_playlist/run_pipeline.toml"

# =============================================================================
# Helpers
# =============================================================================

def load_performance_cfg(config_path: str) -> tuple:
    """Return (available_ram_gb, dask_threads) from run_pipeline.toml."""
    with open(config_path, "rb") as f:
        cfg = tomllib.load(f)
    perf = cfg.get("performance", {})
    return perf.get("available_ram_gb", 0), perf.get("dask_threads", 0)


def ram_aware_load(da_year: xr.DataArray, available_ram_gb: float) -> np.ndarray:
    """Load a year slice into RAM using the same strategy as wind_node_nc.py."""
    n_elements = da_year.time.size * len(da_year["lat"]) * len(da_year["lon"])
    slice_gb = n_elements * np.dtype("float32").itemsize / 1e9
    if available_ram_gb > 0 and slice_gb <= available_ram_gb:
        print(f"    Loading into RAM ({slice_gb:.3f} GB) …", end=" ")
        arr = da_year.values
    else:
        print(f"    Loading via dask ({slice_gb:.3f} GB) …", end=" ")
        arr = da_year.compute().values
    print("done")
    return arr

def build_kdtree(da: xr.DataArray):
    lats = da["lat"].values
    lons = da["lon"].values
    lon_grid, lat_grid = np.meshgrid(lons, lats)
    flat_lats = lat_grid.ravel()
    flat_lons = lon_grid.ravel()
    return KDTree(np.column_stack([flat_lats, flat_lons])), len(lons)


def assign_unique_cells(gdf: gpd.GeoDataFrame, kdtree: KDTree):
    """Return unique flat cell indices and inverse mapping for the turbine GDF."""
    pts = np.column_stack([gdf.geometry.y.values, gdf.geometry.x.values])
    _, indices = kdtree.query(pts)
    return np.unique(indices, return_inverse=True)


def strip_leap_day_3h(year_np: np.ndarray, da_year: xr.DataArray) -> np.ndarray:
    if year_np.shape[0] == STEPS_3H_LEAP:
        t = pd.DatetimeIndex(da_year.time.values)
        year_np = year_np[~((t.month == 2) & (t.day == 29))]
    if year_np.shape[0] != STEPS_3H_YEAR:
        raise ValueError(f"Unexpected 3h step count: {year_np.shape[0]}")
    return year_np


def strip_leap_day_1h(profiles: np.ndarray) -> np.ndarray:
    if profiles.shape[0] == STEPS_1H_LEAP:
        t = pd.date_range("2016-01-01", periods=STEPS_1H_LEAP, freq="1h")
        profiles = profiles[~((t.month == 2) & (t.day == 29))]
    if profiles.shape[0] != STEPS_1H_YEAR:
        raise ValueError(f"Unexpected 1h step count: {profiles.shape[0]}")
    return profiles


def ecdf(data: np.ndarray):
    """Return (sorted_values, cumulative_probabilities) for an empirical CDF."""
    s = np.sort(data)
    p = np.arange(1, len(s) + 1) / len(s)
    return s, p


# =============================================================================
# Data extraction
# =============================================================================

def extract_rcp_values(rcp: str, gdf: gpd.GeoDataFrame,
                       available_ram_gb: float) -> np.ndarray:
    """
    Extract all 2016 3-hourly wind speed values at turbine-assigned cells.

    Returns a 1-D array of all (unique_cell × time) values pooled together.
    """
    path = os.path.join(WIND_NC_DIR, WIND_NC_PATTERN.format(rcp=rcp))
    print(f"  Opening {rcp}: {path}")
    ds = xr.open_dataset(path, chunks={"time": -1, "lat": -1, "lon": -1})
    da = ds[list(ds.data_vars)[0]]

    kdtree, n_lons = build_kdtree(da)
    unique_cells, _ = assign_unique_cells(gdf, kdtree)
    u_rows = unique_cells // n_lons
    u_cols = unique_cells % n_lons

    da_year = da.sel(time=da.time.dt.year == YEAR)
    print(f"    {da_year.time.size} timesteps found for {YEAR}")

    year_np = ram_aware_load(da_year, available_ram_gb)   # (time, lat, lon)
    year_np = strip_leap_day_3h(year_np, da_year)

    profiles = year_np[:, u_rows, u_cols]   # (2920, n_unique)
    values = profiles.ravel()
    values = values[~np.isnan(values)]
    print(f"    {len(values):,} values  ({len(unique_cells)} unique cells × {STEPS_3H_YEAR} steps)")
    return values.astype(float)


def extract_historic_values(gdf: gpd.GeoDataFrame,
                             available_ram_gb: float) -> np.ndarray:
    """
    Extract all 2016 1-hourly historic wind speed values at turbine-assigned cells.

    The historic NC is ~40 GB full.  Strategy:
      - If it fits in available_ram_gb → load full array and index directly
        (fastest for many repeated cell accesses).
      - Otherwise → use xarray vectorised indexing via dask to load only the
        unique cells (never touches the rest of the array).
    Fill values (-9999) and NaN are removed.
    Returns a 1-D array pooled across cells and time.
    """
    print(f"  Opening historic NC: {HISTORICAL_NC}")
    ds = xr.open_dataset(HISTORICAL_NC, chunks={"time": 720, "lat": -1, "lon": -1})
    da = ds[HISTORICAL_VAR]
    print(f"    Shape: {da.shape}")

    kdtree, n_lons = build_kdtree(da)
    unique_cells, _ = assign_unique_cells(gdf, kdtree)
    u_rows = unique_cells // n_lons
    u_cols = unique_cells % n_lons

    full_gb = da.time.size * len(da["lat"]) * len(da["lon"]) * 4 / 1e9

    if available_ram_gb > 0 and full_gb <= available_ram_gb:
        # Load full array once → fast numpy indexing
        print(f"    Full array fits in RAM ({full_gb:.1f} GB) — loading …", end=" ")
        full_np = da.values                               # (8784, lat, lon)
        print("done")
        profiles = full_np[:, u_rows, u_cols]            # (8784, n_unique)
    else:
        # Extract only unique cells via dask vectorised indexing
        row_idx = xr.DataArray(u_rows, dims="cell")
        col_idx = xr.DataArray(u_cols, dims="cell")
        n_cell_elements = da.time.size * len(unique_cells)
        cell_gb = n_cell_elements * 4 / 1e9
        print(f"    Extracting {len(unique_cells)} unique cells via dask "
              f"({cell_gb:.3f} GB) …", end=" ")
        profiles = da.isel(lat=row_idx, lon=col_idx).compute().values  # (8784, n_unique)
        print("done")

    profiles = profiles.astype(float)
    profiles[profiles == HISTORICAL_FILL] = np.nan
    profiles = strip_leap_day_1h(profiles)

    values = profiles.ravel()
    values = values[~np.isnan(values)]
    print(f"    {len(values):,} values  ({len(unique_cells)} unique cells × {STEPS_1H_YEAR} steps, "
          f"NaN removed)")
    return values


# =============================================================================
# Plotting
# =============================================================================

COLORS = {
    "Historic 2016": "#2c7bb6",
    "RCP 2.6 2016":  "#1a9641",
    "RCP 8.5 2016":  "#d7191c",
}


def plot_ecdf_and_qq(ws_hist, ws_rcp26, ws_rcp85, out_path: Path) -> None:
    """
    Two-panel figure:
      Left  — empirical CDFs of all three datasets
      Right — Q-Q plot: historic (x-axis) vs RCP 2.6 and RCP 8.5 (y-axis)
    """
    # Quantile levels for Q-Q plot (100 points for smooth curve)
    probs   = np.linspace(0.01, 0.99, 200)
    q_hist  = np.quantile(ws_hist,  probs)
    q_rcp26 = np.quantile(ws_rcp26, probs)
    q_rcp85 = np.quantile(ws_rcp85, probs)

    fig = plt.figure(figsize=(14, 6))
    gs  = gridspec.GridSpec(1, 2, figure=fig, wspace=0.35)
    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1])

    # --- Left: ECDFs ---
    for ws, label in [(ws_hist,  "Historic 2016"),
                      (ws_rcp26, "RCP 2.6 2016"),
                      (ws_rcp85, "RCP 8.5 2016")]:
        sv, cp = ecdf(ws)
        ax1.plot(sv, cp, color=COLORS[label], linewidth=1.8, label=label)

    # Mark the key percentiles on each CDF
    for ws, label in [(ws_hist,  "Historic 2016"),
                      (ws_rcp26, "RCP 2.6 2016"),
                      (ws_rcp85, "RCP 8.5 2016")]:
        for p in PERCENTILES:
            qv = np.percentile(ws, p)
            ax1.scatter(qv, p / 100, color=COLORS[label], s=30, zorder=4)

    ax1.set_xlabel("Wind speed  [m/s]", fontsize=10)
    ax1.set_ylabel("Cumulative probability", fontsize=10)
    ax1.set_title("Empirical CDFs — 2016 wind speed\nat turbine locations", fontsize=10)
    ax1.legend(fontsize=9)
    ax1.grid(True, linewidth=0.4, alpha=0.5)

    # --- Right: Q-Q plot ---
    # 1:1 diagonal
    all_q = np.concatenate([q_hist, q_rcp26, q_rcp85])
    lim   = (all_q.min() * 0.97, all_q.max() * 1.03)
    ax2.plot(lim, lim, color="0.5", linewidth=1.0, linestyle="--",
             zorder=1, label="1 : 1  (no bias)")

    ax2.plot(q_hist, q_rcp26, color=COLORS["RCP 2.6 2016"],
             linewidth=2.0, label="RCP 2.6 vs historic")
    ax2.plot(q_hist, q_rcp85, color=COLORS["RCP 8.5 2016"],
             linewidth=2.0, label="RCP 8.5 vs historic")

    # Annotate key percentiles
    for p in PERCENTILES:
        qh  = np.percentile(ws_hist,  p)
        q26 = np.percentile(ws_rcp26, p)
        q85 = np.percentile(ws_rcp85, p)
        ax2.scatter([qh, qh], [q26, q85],
                    c=[COLORS["RCP 2.6 2016"], COLORS["RCP 8.5 2016"]],
                    s=50, zorder=5)
        ax2.annotate(f"P{p}", (qh, q85),
                     textcoords="offset points", xytext=(4, 2),
                     fontsize=7, color="0.3")

    ax2.set_xlim(lim)
    ax2.set_ylim(lim)
    ax2.set_xlabel("Historic 2016 quantile  [m/s]", fontsize=10)
    ax2.set_ylabel("RCP quantile  [m/s]", fontsize=10)
    ax2.set_title("Q-Q plot — RCP vs historic 2016\n"
                  "Straight offset = bulk shift  |  Curve = shape distortion",
                  fontsize=10)
    ax2.legend(fontsize=9)
    ax2.grid(True, linewidth=0.4, alpha=0.5)

    plt.suptitle("Wind speed bias diagnosis — 2016, before QDM", fontsize=12, y=1.01)
    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"\n  Figure saved → {out_path}")


# =============================================================================
# Quantile table
# =============================================================================

def quantile_table(ws_hist, ws_rcp26, ws_rcp85) -> pd.DataFrame:
    rows = []
    for p in PERCENTILES:
        qh  = np.percentile(ws_hist,  p)
        q26 = np.percentile(ws_rcp26, p)
        q85 = np.percentile(ws_rcp85, p)
        rows.append({
            "percentile":          p,
            "historic_m_s":        round(qh,  3),
            "rcp26_m_s":           round(q26, 3),
            "rcp85_m_s":           round(q85, 3),
            "diff_rcp26_hist_m_s": round(q26 - qh, 3),
            "diff_rcp85_hist_m_s": round(q85 - qh, 3),
            "diff_rcp26_hist_pct": round((q26 - qh) / qh * 100, 2),
            "diff_rcp85_hist_pct": round((q85 - qh) / qh * 100, 2),
        })
    return pd.DataFrame(rows)


def print_interpretation(df: pd.DataFrame) -> None:
    diffs85 = df["diff_rcp85_hist_m_s"].values
    spread  = diffs85.max() - diffs85.min()
    mean_d  = diffs85.mean()
    print("\n" + "=" * 60)
    print("DIAGNOSIS — RCP 8.5 vs historic 2016")
    print("=" * 60)
    print(df[["percentile", "historic_m_s", "rcp85_m_s",
              "diff_rcp85_hist_m_s", "diff_rcp85_hist_pct"]].to_string(index=False))
    print(f"\n  Mean offset (RCP8.5 − historic): {mean_d:+.3f} m/s")
    print(f"  Spread of offset across percentiles: {spread:.3f} m/s")
    if spread < 0.3 * abs(mean_d):
        print("\n  → BULK SHIFT: offset is roughly uniform across quantiles.")
        print("    QDM applies a nearly constant upward correction to all RCP 8.5")
        print("    values, which then amplifies all future deltas uniformly.")
    else:
        print("\n  → SHAPE DISTORTION: offset varies significantly across quantiles.")
        print("    QDM applies stronger corrections at some quantiles than others.")
    print("=" * 60)


# =============================================================================
# Main
# =============================================================================

def main():
    import dask

    # --- Performance config ---
    available_ram_gb, dask_threads = load_performance_cfg(CONFIG_PATH)
    print(f"Available RAM : {available_ram_gb} GB")
    print(f"Dask threads  : {dask_threads}")
    if dask_threads > 0:
        dask.config.set(scheduler="threads", num_workers=dask_threads)

    print("\nLoading turbine placements …")
    gdf = gpd.read_file(GEOJSON)
    if gdf.crs.to_epsg() != 4326:
        gdf = gdf.to_crs("EPSG:4326")
    print(f"  {len(gdf)} turbines")

    print("\nExtracting RCP 2.6 — 2016 …")
    ws_rcp26 = extract_rcp_values("rcp26", gdf, available_ram_gb)

    print("\nExtracting RCP 8.5 — 2016 …")
    ws_rcp85 = extract_rcp_values("rcp85", gdf, available_ram_gb)

    print("\nExtracting historic — 2016 …")
    ws_hist = extract_historic_values(gdf, available_ram_gb)

    print("\nComputing quantile table …")
    df_q = quantile_table(ws_hist, ws_rcp26, ws_rcp85)
    df_q.to_csv(OUT_CSV, index=False)
    print(f"  Quantile table saved → {OUT_CSV}")
    print_interpretation(df_q)

    print("\nPlotting …")
    plot_ecdf_and_qq(ws_hist, ws_rcp26, ws_rcp85, OUT_FIG)

    print("\nDone.")


if __name__ == "__main__":
    main()
