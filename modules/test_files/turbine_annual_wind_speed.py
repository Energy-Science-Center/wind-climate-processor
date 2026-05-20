"""
Test: Annual mean wind speed per turbine, per RCP, per Nexus-E year
Author: Jara Spaete
Created: 2026-04-14

Uses two wind speed data sources:

1. 3-hourly 11 km RCP NC files (wind100m) — rcp26 and rcp85
   Years: from run_pipeline.toml [year_map] + 2016 (hardcoded, both RCPs)

2. 1-hourly ~250 m historical NC (historical_wind_speed) — 2016 only
   Large dataset (~40 GB); only the unique grid cells used by turbines are
   extracted via xarray vectorised indexing (no full-array load).

Per turbine and year the following are computed:
  - wind_speed      : annual mean wind speed [m/s]
  - wind_speed_cubed: annual mean of v³ [m³/s³]  (wind power density proxy)
  - cf_pc           : annual mean CF from power curve — mean(PC(v_t)) per timestep

Outputs
-------
RUN_NEXUS_YEARS + RUN_HISTORIC → Excel with Sheet1 (long) and Sheet2 (pivot)
RUN_ALL_YEARS                  → CSV  (year, rcp26_cf_mean, rcp85_cf_mean)
                                 PNG scatter plot (rcp26 vs rcp85 CF, one dot/year)

Diff formula: (a - b) / a  where a is the first (higher/newer) scenario.
Power curve source: modules/test_files/power_curve_E-92_2350.csv (values in W).
"""

import os
import numpy as np
import pandas as pd
import geopandas as gpd
import xarray as xr
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.spatial import KDTree

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

# =============================================================================
# Run flags — set to False to skip that section
# =============================================================================

RUN_NEXUS_YEARS = False   # per-turbine stats for Nexus-E years → Excel
RUN_HISTORIC    = False   # per-turbine stats from historical NC   → Excel
RUN_ALL_YEARS   = True   # mean CF for all available years        → CSV + scatter plot

# =============================================================================
# Paths and constants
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

POWER_CURVE_CSV   = Path(__file__).parent / "power_curve_E-92_2350.csv"
CONFIG_PATH       = "modules_playlist/run_pipeline.toml"
OUTPUT_EXCEL      = "modules/test_files/turbine_annual_wind_speed.xlsx"
OUTPUT_ALL_YRS_CSV  = "modules/test_files/all_years_cf_mean.csv"
OUTPUT_SCATTER      = "modules/test_files/all_years_cf_scatter.png"
OUTPUT_TIMESERIES   = "modules/test_files/all_years_cf_timeseries.png"

# 3-hourly RCP data
VAR_NAME       = "wind100m"
STEPS_PER_YEAR = 2920   # 3-hourly non-leap (365 × 8)
STEPS_LEAP     = 2928   # 3-hourly leap     (366 × 8)

# 1-hourly historical data
STEPS_1H_YEAR = 8760    # 1-hourly non-leap
STEPS_1H_LEAP = 8784    # 1-hourly leap

# 2016 is added to both RCPs to allow comparison with the historical baseline
EXTRA_YEAR = 2016

# =============================================================================
# Config helpers
# =============================================================================

def load_config(config_path: str) -> dict:
    with open(config_path, "rb") as f:
        return tomllib.load(f)


def load_year_map(cfg: dict) -> dict:
    """Return {rcp: {nexus_year: source_year}} from run_pipeline.toml."""
    raw = cfg.get("year_map", {})
    return {
        rcp: {int(k): int(v) for k, v in years.items()}
        for rcp, years in raw.items()
    }


# =============================================================================
# Power curve
# =============================================================================

def load_power_curve(csv_path: Path):
    """
    Load power curve CSV and return (wind_speeds, cf_values) for np.interp.

    Values in the CSV are in W (column name 'power_kW' is a misnomer).
    CF is normalised by rated power (max value) so cf ∈ [0, 1].
    """
    df = pd.read_csv(csv_path)
    ws  = df["wind_speed"].values.astype(float)
    pwr = df["power_kW"].values.astype(float)
    cf  = pwr / pwr.max()
    print(f"  Power curve: {len(ws)} points  |  "
          f"cut-in ~{ws[cf > 0].min():.1f} m/s  |  "
          f"rated at {ws[cf == 1.0].min():.1f} m/s")
    return ws, cf


# =============================================================================
# KDTree helpers
# =============================================================================

def build_kdtree(da: xr.DataArray):
    """Build KDTree from NC lat/lon grid. Returns (kdtree, flat_lats, flat_lons)."""
    lats = da["lat"].values
    lons = da["lon"].values
    lon_grid, lat_grid = np.meshgrid(lons, lats)
    flat_lats = lat_grid.ravel()
    flat_lons = lon_grid.ravel()
    kdtree = KDTree(np.column_stack([flat_lats, flat_lons]))
    return kdtree, flat_lats, flat_lons


def assign_cells(gdf: gpd.GeoDataFrame, kdtree: KDTree) -> np.ndarray:
    """Return flat cell index per turbine (nearest grid cell)."""
    pts = np.column_stack([gdf.geometry.y.values, gdf.geometry.x.values])
    _, indices = kdtree.query(pts)
    return indices


# =============================================================================
# RCP data (3-hourly, 11 km)
# =============================================================================

def load_wind_nc(rcp: str) -> xr.DataArray:
    """Open 3-hourly wind speed NC lazily, return DataArray."""
    path = os.path.join(WIND_NC_DIR, WIND_NC_PATTERN.format(rcp=rcp))
    print(f"  Opening: {path}")
    ds = xr.open_dataset(path, chunks={"time": -1, "lat": -1, "lon": -1})
    da = ds[VAR_NAME]
    print(f"  Shape: {da.shape}  lat {float(da.lat.min()):.2f}–{float(da.lat.max()):.2f}  "
          f"lon {float(da.lon.min()):.2f}–{float(da.lon.max()):.2f}")
    return da


def preload_years(da: xr.DataArray, source_years: list, available_ram_gb: float) -> dict:
    """
    Pre-load each unique source year into RAM (same strategy as wind_node_nc.py).

    Returns {source_year: np.ndarray shape (STEPS_PER_YEAR, lat, lon)}.
    """
    cache = {}
    for source_year in sorted(source_years):
        da_year = da.sel(time=da.time.dt.year == source_year)
        if da_year.time.size == 0:
            raise ValueError(f"Year {source_year} not found in dataset")

        n_elements = da_year.time.size * len(da_year["lat"]) * len(da_year["lon"])
        slice_gb = n_elements * np.dtype("float32").itemsize / 1e9

        if available_ram_gb > 0 and slice_gb <= available_ram_gb:
            print(f"  Pre-loading year {source_year} into RAM ({slice_gb:.3f} GB) …", end=" ")
            year_np = da_year.values
        else:
            print(f"  Pre-loading year {source_year} via dask ({slice_gb:.3f} GB) …", end=" ")
            year_np = da_year.compute().values

        # Strip leap day → STEPS_PER_YEAR
        if year_np.shape[0] == STEPS_LEAP:
            time_idx = pd.DatetimeIndex(da_year.time.values)
            not_feb29 = ~((time_idx.month == 2) & (time_idx.day == 29))
            year_np = year_np[not_feb29]

        if year_np.shape[0] != STEPS_PER_YEAR:
            raise ValueError(
                f"Unexpected step count {year_np.shape[0]} for year {source_year}"
            )

        print(f"done  ({year_np.shape[0]} steps)")
        cache[source_year] = year_np
    return cache


def annual_wind_stats(year_np: np.ndarray, cell_indices: np.ndarray,
                      pc_ws: np.ndarray, pc_cf: np.ndarray):
    """
    Compute annual mean wind speed, mean(v³), and power-curve CF per turbine.

    year_np: shape (steps, lat, lon)
    Returns (wind_speed, wind_speed_cubed, cf_pc), each shape (n_turbines,).
    """
    n_lons = year_np.shape[2]
    unique_cells, inverse = np.unique(cell_indices, return_inverse=True)
    u_rows = unique_cells // n_lons
    u_cols = unique_cells % n_lons

    profiles = year_np[:, u_rows, u_cols]                # (steps, n_unique)
    unique_ws  = profiles.mean(axis=0)
    unique_ws3 = (profiles ** 3).mean(axis=0)

    cf_profiles = np.interp(profiles, pc_ws, pc_cf, left=0.0, right=pc_cf[-1])
    unique_cf   = cf_profiles.mean(axis=0)

    return unique_ws[inverse], unique_ws3[inverse], unique_cf[inverse]


# =============================================================================
# Historical data (1-hourly, ~250 m)
# =============================================================================

def compute_historic_stats(gdf: gpd.GeoDataFrame,
                            pc_ws: np.ndarray, pc_cf: np.ndarray,
                            available_ram_gb: float):
    """
    Compute historic wind stats for 2016 from the high-resolution WindTopo NC.

    Uses xarray vectorised indexing to extract only the unique cells assigned
    to turbines — avoids loading the full ~40 GB array.

    Returns (ws, ws3, cf_pc) arrays of shape (n_turbines,).
    """
    print(f"\n  Opening historical NC: {HISTORICAL_NC}")
    ds = xr.open_dataset(
        HISTORICAL_NC,
        chunks={"time": 720, "lat": -1, "lon": -1},  # 720 h = 30 days
    )
    da = ds[HISTORICAL_VAR]
    print(f"  Shape: {da.shape}  lat {float(da.lat.min()):.4f}–{float(da.lat.max()):.4f}  "
          f"lon {float(da.lon.min()):.4f}–{float(da.lon.max()):.4f}")

    # Build KDTree and assign turbines
    kdtree, _, _ = build_kdtree(da)
    cell_indices = assign_cells(gdf, kdtree)

    n_unique = len(np.unique(cell_indices))
    print(f"  {len(gdf)} turbines → {n_unique} unique historic grid cells")

    # Extract only the unique cells via vectorised indexing
    unique_cells, inverse = np.unique(cell_indices, return_inverse=True)
    n_lons = len(da["lon"])
    u_rows = unique_cells // n_lons
    u_cols = unique_cells % n_lons

    row_idx = xr.DataArray(u_rows, dims="cell")
    col_idx = xr.DataArray(u_cols, dims="cell")

    n_unique_elements = da.time.size * n_unique
    slice_gb = n_unique_elements * np.dtype("float32").itemsize / 1e9
    print(f"  Extracting {n_unique} cell profiles ({slice_gb:.3f} GB) via dask …", end=" ")
    profiles_da = da.isel(lat=row_idx, lon=col_idx)   # (time, cell) — lazy
    profiles_np = profiles_da.compute().values         # (time, n_unique)
    print("done")

    # Replace fill value with NaN
    profiles_np = profiles_np.astype(float)
    profiles_np[profiles_np == HISTORICAL_FILL] = np.nan

    # Strip leap day (2016 is a leap year) → STEPS_1H_YEAR
    if profiles_np.shape[0] == STEPS_1H_LEAP:
        # Reconstruct time index to identify Feb 29
        time_vals = pd.date_range("2016-01-01", periods=STEPS_1H_LEAP, freq="1h")
        not_feb29 = ~((time_vals.month == 2) & (time_vals.day == 29))
        profiles_np = profiles_np[not_feb29]

    if profiles_np.shape[0] != STEPS_1H_YEAR:
        raise ValueError(f"Unexpected historic step count: {profiles_np.shape[0]}")

    # Compute stats per unique cell, then distribute to turbines
    unique_ws  = np.nanmean(profiles_np, axis=0)
    unique_ws3 = np.nanmean(profiles_np ** 3, axis=0)

    cf_profiles = np.interp(profiles_np, pc_ws, pc_cf, left=0.0, right=pc_cf[-1])
    # NaN wind speed → interp returns 0 (left fill), which is correct (no wind = 0 CF)
    unique_cf = cf_profiles.mean(axis=0)

    return unique_ws[inverse], unique_ws3[inverse], unique_cf[inverse]


# =============================================================================
# All-years CF analysis
# =============================================================================

def compute_all_years_cf(gdf: gpd.GeoDataFrame, rcps: list,
                          pc_ws: np.ndarray, pc_cf: np.ndarray,
                          available_ram_gb: float) -> pd.DataFrame:
    """
    Compute annual mean CF (power curve) for every available year in both RCP NCs.

    All years are pre-loaded into RAM per RCP (35 years × ~11 MB ≈ 385 MB total).
    Returns a DataFrame with columns: year, rcp26_cf_mean, rcp85_cf_mean.
    """
    rcp_means = {}   # {rcp: {year: cf_mean}}

    for rcp in rcps:
        print(f"\n  [{rcp}] loading NC …")
        da = load_wind_nc(rcp)

        kdtree, _, _ = build_kdtree(da)
        cell_indices  = assign_cells(gdf, kdtree)
        unique_cells, inverse = np.unique(cell_indices, return_inverse=True)
        n_lons = len(da["lon"])
        u_rows = unique_cells // n_lons
        u_cols = unique_cells % n_lons

        available_years = sorted(set(da.time.dt.year.values.tolist()))
        print(f"  [{rcp}] {len(available_years)} years: {available_years[0]}–{available_years[-1]}")

        year_cache = preload_years(da, available_years, available_ram_gb)

        rcp_means[rcp] = {}
        for year, year_np in sorted(year_cache.items()):
            profiles = year_np[:, u_rows, u_cols]                        # (steps, n_unique)
            cf_profiles = np.interp(profiles, pc_ws, pc_cf,
                                    left=0.0, right=pc_cf[-1])           # (steps, n_unique)
            unique_cf = cf_profiles.mean(axis=0)                         # (n_unique,)
            turbine_cf = unique_cf[inverse]                              # (n_turbines,)
            rcp_means[rcp][year] = float(turbine_cf.mean())

    # Combine into DataFrame — only years present in both RCPs
    all_years = sorted(set(rcp_means[rcps[0]]) & set(rcp_means[rcps[1]]))
    df = pd.DataFrame({
        "year":          all_years,
        "rcp26_cf_mean": [rcp_means["rcp26"][y] for y in all_years],
        "rcp85_cf_mean": [rcp_means["rcp85"][y] for y in all_years],
    })
    df["diff_cf_mean"] = (df["rcp85_cf_mean"] - df["rcp26_cf_mean"]) / df["rcp85_cf_mean"]
    return df


def plot_cf_scatter(df: pd.DataFrame, out_path: str) -> None:
    """
    Scatter plot: rcp26_cf_mean (x) vs rcp85_cf_mean (y), one dot per year.

    Includes a y=x diagonal reference line and year labels on each point.
    Color-codes dots by whether rcp85 > rcp26.
    """
    fig, ax = plt.subplots(figsize=(8, 7))

    colors = ["#d73027" if r85 > r26 else "#4575b4"
              for r26, r85 in zip(df["rcp26_cf_mean"], df["rcp85_cf_mean"])]

    ax.scatter(df["rcp26_cf_mean"], df["rcp85_cf_mean"],
               c=colors, s=60, zorder=3)

    for _, row in df.iterrows():
        ax.annotate(str(int(row["year"])),
                    (row["rcp26_cf_mean"], row["rcp85_cf_mean"]),
                    textcoords="offset points", xytext=(4, 4),
                    fontsize=7, color="0.3")

    # y = x reference line
    all_vals = pd.concat([df["rcp26_cf_mean"], df["rcp85_cf_mean"]])
    lim_min = all_vals.min() * 0.97
    lim_max = all_vals.max() * 1.03
    ax.plot([lim_min, lim_max], [lim_min, lim_max],
            color="0.5", linewidth=1, linestyle="--", zorder=1, label="y = x")

    ax.set_xlim(lim_min, lim_max)
    ax.set_ylim(lim_min, lim_max)
    ax.set_xlabel("RCP 2.6  annual mean CF  (power curve)", fontsize=11)
    ax.set_ylabel("RCP 8.5  annual mean CF  (power curve)", fontsize=11)
    ax.set_title("Annual mean CF — all available years\n"
                 "Red = RCP 8.5 higher  |  Blue = RCP 2.6 higher", fontsize=11)
    ax.legend(fontsize=9)
    ax.grid(True, linewidth=0.4, alpha=0.5)

    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()
    print(f"  Scatter plot saved → {out_path}")


def plot_cf_timeseries(df: pd.DataFrame, out_path: str, roll: int = 5) -> None:
    """
    Dual-panel line plot showing CF over all available years.

    Top panel   : rcp26 and rcp85 annual mean CF, with 5-year rolling mean.
    Bottom panel: relative diff (rcp85 - rcp26) / rcp85 per year,
                  with rolling mean and zero reference line.
    """
    years = df["year"].values
    r26   = df["rcp26_cf_mean"].values
    r85   = df["rcp85_cf_mean"].values
    diff  = df["diff_cf_mean"].values

    roll26  = df["rcp26_cf_mean"].rolling(roll, center=True).mean().values
    roll85  = df["rcp85_cf_mean"].rolling(roll, center=True).mean().values
    rolldif = df["diff_cf_mean"].rolling(roll, center=True).mean().values

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 8), sharex=True,
                                   gridspec_kw={"height_ratios": [2, 1]})

    # --- Top: absolute CF ---
    ax1.plot(years, r26,  color="#4575b4", linewidth=0.8, alpha=0.4)
    ax1.plot(years, r85,  color="#d73027", linewidth=0.8, alpha=0.4)
    ax1.plot(years, roll26,  color="#4575b4", linewidth=2.0, label=f"RCP 2.6  ({roll}-yr mean)")
    ax1.plot(years, roll85,  color="#d73027", linewidth=2.0, label=f"RCP 8.5  ({roll}-yr mean)")
    ax1.set_ylabel("Annual mean CF  (power curve)", fontsize=10)
    ax1.set_title("Annual mean CF — all available years (3h / 11 km wind speed)", fontsize=11)
    ax1.legend(fontsize=9)
    ax1.grid(True, linewidth=0.4, alpha=0.5)

    # --- Bottom: relative diff ---
    ax2.bar(years, diff * 100,
            color=["#d73027" if d > 0 else "#4575b4" for d in diff],
            alpha=0.5, width=0.8, label="Annual diff")
    ax2.plot(years, rolldif * 100, color="k", linewidth=2.0,
             label=f"{roll}-yr rolling mean")
    ax2.axhline(0, color="k", linewidth=0.8, linestyle="--")
    ax2.set_ylabel("(RCP8.5 − RCP2.6) / RCP8.5  [%]", fontsize=10)
    ax2.set_xlabel("Year", fontsize=10)
    ax2.legend(fontsize=9)
    ax2.grid(True, linewidth=0.4, alpha=0.5)

    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()
    print(f"  Time-series plot saved → {out_path}")


# =============================================================================
# Main
# =============================================================================

def main():
    # --- Config ---
    cfg = load_config(CONFIG_PATH)
    year_map = load_year_map(cfg)
    rcps = list(year_map.keys())
    available_ram_gb: float = cfg.get("performance", {}).get("available_ram_gb", 0)
    print(f"Year map (toml): {year_map}")
    print(f"Available RAM: {available_ram_gb} GB")

    # Inject EXTRA_YEAR into both RCPs (not in toml)
    for rcp in rcps:
        year_map[rcp][EXTRA_YEAR] = EXTRA_YEAR
    print(f"Year map (with {EXTRA_YEAR}): {year_map}")

    # --- Power curve ---
    print(f"\nLoading power curve: {POWER_CURVE_CSV}")
    pc_ws, pc_cf = load_power_curve(POWER_CURVE_CSV)

    # --- Turbine placements ---
    print(f"\nLoading GeoJSON: {GEOJSON}")
    gdf = gpd.read_file(GEOJSON)
    if gdf.crs.to_epsg() != 4326:
        gdf = gdf.to_crs("EPSG:4326")
    mask_name = Path(GEOJSON).stem.replace("turbine_placement_", "")
    gdf["turbine_id"] = gdf.index
    print(f"Turbines: {len(gdf)}  |  mask: {mask_name}")

    # -------------------------------------------------------------------------
    # All-years CF analysis (independent of nexus/historic runs)
    # -------------------------------------------------------------------------
    if RUN_ALL_YEARS:
        print(f"\n{'='*60}\nAll-years CF analysis\n{'='*60}")
        df_all = compute_all_years_cf(gdf, rcps, pc_ws, pc_cf, available_ram_gb)
        csv_path = Path(OUTPUT_ALL_YRS_CSV)
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        df_all.to_csv(csv_path, index=False, float_format="%.6f")
        print(f"  CSV saved → {csv_path}  ({len(df_all)} years)")
        plot_cf_scatter(df_all, OUTPUT_SCATTER)
        plot_cf_timeseries(df_all, OUTPUT_TIMESERIES)

    if not (RUN_NEXUS_YEARS or RUN_HISTORIC):
        print("\nRUN_NEXUS_YEARS and RUN_HISTORIC both False — skipping Excel output.")
        return

    records = []

    # -------------------------------------------------------------------------
    # RCP scenarios (3-hourly, 11 km)
    # -------------------------------------------------------------------------
    if RUN_NEXUS_YEARS:
        for rcp in rcps:
            print(f"\n{'='*60}\nRCP: {rcp}\n{'='*60}")

            da = load_wind_nc(rcp)
            kdtree, _, _ = build_kdtree(da)
            cell_indices = assign_cells(gdf, kdtree)

            n_unique = len(np.unique(cell_indices))
            print(f"  {len(gdf)} turbines → {n_unique} unique grid cells "
                  f"(avg {len(gdf)/n_unique:.1f} turbines/cell)")

            source_years = list(set(year_map[rcp].values()))
            year_cache = preload_years(da, source_years, available_ram_gb)

            for nexus_year, source_year in sorted(year_map[rcp].items()):
                print(f"  nexus {nexus_year} → source {source_year}", end="  ")
                ws, ws3, cf_pc = annual_wind_stats(year_cache[source_year], cell_indices,
                                                   pc_ws, pc_cf)
                print(f"mean ws={ws.mean():.3f} m/s  mean(v³)={ws3.mean():.3f}  cf_pc={cf_pc.mean():.4f}")

                for i, row in enumerate(gdf.itertuples()):
                    records.append({
                        "source":           "rcp_3h_11km",
                        "mask":             mask_name,
                        "turbine_id":       row.turbine_id,
                        "municipality":     row.municipality,
                        "node_id":          row.node_id,
                        "rcp":              rcp,
                        "year":             nexus_year,
                        "wind_speed":       float(ws[i]),
                        "wind_speed_cubed": float(ws3[i]),
                        "cf_pc":            float(cf_pc[i]),
                    })

    # -------------------------------------------------------------------------
    # Historical baseline (1-hourly, ~250 m) — 2016 only
    # -------------------------------------------------------------------------
    if RUN_HISTORIC:
        print(f"\n{'='*60}\nHistorical baseline (2016)\n{'='*60}")
        ws_h, ws3_h, cf_h = compute_historic_stats(gdf, pc_ws, pc_cf, available_ram_gb)
        print(f"  Historic: mean ws={ws_h.mean():.3f} m/s  "
              f"mean(v³)={ws3_h.mean():.3f}  cf_pc={cf_h.mean():.4f}")

        for i, row in enumerate(gdf.itertuples()):
            records.append({
                "source":           "historic_1h_250m",
                "mask":             mask_name,
                "turbine_id":       row.turbine_id,
                "municipality":     row.municipality,
                "node_id":          row.node_id,
                "rcp":              "historic",
                "year":             EXTRA_YEAR,
                "wind_speed":       float(ws_h[i]),
                "wind_speed_cubed": float(ws3_h[i]),
                "cf_pc":            float(cf_h[i]),
            })

    if not records:
        print("\nNo records to write (RUN_NEXUS_YEARS and RUN_HISTORIC both False).")
        return

    df_long = pd.DataFrame(records)
    print(f"\nSheet1: {len(df_long)} rows")

    # -------------------------------------------------------------------------
    # Sheet2: pivot to wide format
    # -------------------------------------------------------------------------
    # Pivot RCP columns
    df_rcp = df_long[df_long["rcp"] != "historic"].pivot_table(
        index=["turbine_id", "municipality", "node_id", "year"],
        columns="rcp",
        values=["wind_speed", "wind_speed_cubed", "cf_pc"],
    )
    df_rcp.columns = [f"{rcp}_{var}" for var, rcp in df_rcp.columns]
    df_rcp = df_rcp.reset_index()
    df_rcp.columns.name = None

    # Historic columns (only year 2016)
    df_hist = (
        df_long[df_long["rcp"] == "historic"]
        [["turbine_id", "municipality", "node_id", "year",
          "wind_speed", "wind_speed_cubed", "cf_pc"]]
        .rename(columns={
            "wind_speed":       "historic_wind_speed",
            "wind_speed_cubed": "historic_wind_speed_cubed",
            "cf_pc":            "historic_cf_pc",
        })
    )

    df_pivot = df_rcp.merge(df_hist, on=["turbine_id", "municipality", "node_id", "year"],
                            how="left")

    # Relative diffs:  (a - b) / a
    for var in ["wind_speed", "wind_speed_cubed", "cf_pc"]:
        r26 = f"rcp26_{var}"
        r85 = f"rcp85_{var}"
        h   = f"historic_{var}"

        df_pivot[f"diff_{var}"]              = (df_pivot[r85] - df_pivot[r26]) / df_pivot[r85]
        df_pivot[f"diff_rcp26_vs_historic_{var}"] = (df_pivot[r26] - df_pivot[h]) / df_pivot[r26]
        df_pivot[f"diff_rcp85_vs_historic_{var}"] = (df_pivot[r85] - df_pivot[h]) / df_pivot[r85]

    # Reorder columns
    base_cols = ["turbine_id", "municipality", "node_id", "year"]
    metric_cols = []
    for var in ["wind_speed", "wind_speed_cubed", "cf_pc"]:
        metric_cols += [
            f"rcp26_{var}", f"rcp85_{var}", f"historic_{var}",
            f"diff_{var}",
            f"diff_rcp26_vs_historic_{var}",
            f"diff_rcp85_vs_historic_{var}",
        ]
    df_pivot = df_pivot[base_cols + metric_cols]

    print(f"Sheet2: {len(df_pivot)} rows")

    # -------------------------------------------------------------------------
    # Write Excel
    # -------------------------------------------------------------------------
    out_path = Path(OUTPUT_EXCEL)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"\nWriting: {out_path}")

    with pd.ExcelWriter(out_path, engine="openpyxl") as writer:
        df_long.to_excel(writer, sheet_name="Sheet1", index=False)
        df_pivot.to_excel(writer, sheet_name="Sheet2", index=False)

    print("Done.")


if __name__ == "__main__":
    main()
