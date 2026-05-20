"""
Test: Annual mean CF per turbine, per RCP, per Nexus-E year
Author: Jara Spaete
Created: 2026-04-14

For a single combined-placement GeoJSON, compute the annual mean capacity factor
per turbine for each RCP scenario and each Nexus-E year (from year_map in
run_pipeline.toml).  No node aggregation, no hourly resolution.

Output: single Excel file with two sheets.
  Sheet1 (long):  dataset, turbine_id, municipality, node_id, rcp, year, cf_mean
  Sheet2 (pivot): turbine_id, municipality, node_id, year,
                  rcp26_cf_mean, rcp85_cf_mean, diff_cf_mean (relative),
                  E_ann_rcp26 [MWh], E_ann_rcp85 [MWh], E_ann_diff (relative)

Year mapping used: run_pipeline.toml [year_map]
  rcp26: nexus 2030 → source 2030, nexus 2040 → source 2039, nexus 2050 → source 2050
  rcp85: nexus 2030 → source 2030, nexus 2040 → source 2042, nexus 2050 → source 2048
"""

import os
import numpy as np
import pandas as pd
import geopandas as gpd
import xarray as xr
from pathlib import Path
from scipy.spatial import KDTree

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

# =============================================================================
# Paths and constants
# =============================================================================

GEOJSON = (
    "data/3_final_files/wind/turbine_placement/geojson/combined"
    "/turbine_placement_CH3Div_pa_current_adjusted__Wind_Szenario3.geojson"
)
CF_NC_DIR = "data/1_inputs/climate_wind/capacity_factor_1h_250m"
CONFIG_PATH = "modules_playlist/run_pipeline.toml"
OUTPUT_EXCEL = "modules/test_files/turbine_annual_cf.xlsx"

TURBINE_MW = 2.35       # MW per turbine (E-92/2350)
HOURS_PER_YEAR = 8760

# =============================================================================
# Helpers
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


def load_cf_nc(rcp: str) -> xr.DataArray:
    """Load CF NC (or zarr fallback) lazily, return full DataArray."""
    nc_path = os.path.join(CF_NC_DIR, f"wind_power_{rcp}.nc")
    zarr_path = os.path.join(CF_NC_DIR, f"wind_power_{rcp}.zarr")

    if os.path.exists(nc_path):
        print(f"  Loading NC: {nc_path}")
        ds = xr.open_dataset(nc_path, chunks={})
    else:
        print(f"  Loading zarr: {zarr_path}")
        ds = xr.open_zarr(zarr_path, chunks={})

    var = list(ds.data_vars)[0]
    da = ds[var]
    print(f"  Full shape: {da.shape}")
    return da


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
    """Return flat cell index per turbine (nearest NC grid cell)."""
    pts = np.column_stack([gdf.geometry.y.values, gdf.geometry.x.values])
    _, indices = kdtree.query(pts)
    return indices


def preload_years(
    da: xr.DataArray,
    source_years: list,
    available_ram_gb: float,
) -> dict:
    """
    Pre-load each unique source year into RAM once (same strategy as wind_node_nc.py).

    If the year slice fits within available_ram_gb, load via .values (fastest).
    Otherwise fall back to .compute().values.
    Returns {source_year: np.ndarray of shape (8760, lat, lon)}.
    """
    cache = {}
    for source_year in sorted(source_years):
        da_year = da.sel(time=slice(f"{source_year}-01-01", f"{source_year}-12-31"))
        if da_year.time.size == 0:
            raise ValueError(f"Year {source_year} not found in dataset")

        n_elements = da_year.time.size * len(da_year["lat"]) * len(da_year["lon"])
        slice_gb = n_elements * np.dtype("float32").itemsize / 1e9

        if available_ram_gb > 0 and slice_gb <= available_ram_gb:
            print(f"  Pre-loading year {source_year} into RAM ({slice_gb:.1f} GB) …", end=" ")
            year_np = da_year.values
        else:
            print(f"  Pre-loading year {source_year} via dask ({slice_gb:.1f} GB) …", end=" ")
            year_np = da_year.compute().values

        # Strip leap day → 8760 h
        if year_np.shape[0] == 8784:
            time_idx = pd.DatetimeIndex(da_year.time.values)
            not_feb29 = ~((time_idx.month == 2) & (time_idx.day == 29))
            year_np = year_np[not_feb29]

        if year_np.shape[0] != HOURS_PER_YEAR:
            raise ValueError(f"Unexpected profile length {year_np.shape[0]} for year {source_year}")

        print(f"done.")
        cache[source_year] = year_np
    return cache


def annual_mean_cf(year_np: np.ndarray, cell_indices: np.ndarray) -> np.ndarray:
    """
    Compute annual mean CF per turbine from a pre-loaded year array.

    year_np: shape (8760, lat, lon)
    Returns: cf_means of shape (n_turbines,)
    """
    n_lons = year_np.shape[2]
    unique_cells, inverse = np.unique(cell_indices, return_inverse=True)
    u_rows = unique_cells // n_lons
    u_cols = unique_cells % n_lons
    unique_means = year_np[:, u_rows, u_cols].mean(axis=0)  # (n_unique,)
    return unique_means[inverse]  # (n_turbines,)


# =============================================================================
# Main
# =============================================================================

def main():
    # --- Config ---
    cfg = load_config(CONFIG_PATH)
    year_map = load_year_map(cfg)
    rcps = list(year_map.keys())  # ["rcp26", "rcp85"]
    available_ram_gb: float = cfg.get("performance", {}).get("available_ram_gb", 0)
    print(f"Year map: {year_map}")
    print(f"Available RAM: {available_ram_gb} GB")

    # --- Turbine placements ---
    print(f"\nLoading GeoJSON: {GEOJSON}")
    gdf = gpd.read_file(GEOJSON)
    if gdf.crs.to_epsg() != 4326:
        gdf = gdf.to_crs("EPSG:4326")

    dataset_name = Path(GEOJSON).stem.replace("turbine_placement_", "")
    gdf["turbine_id"] = gdf.index
    n_turbines = len(gdf)
    print(f"Turbines: {n_turbines}  |  dataset: {dataset_name}")

    # --- Compute CF per turbine, per RCP, per Nexus year ---
    records = []

    for rcp in rcps:
        print(f"\n{'='*60}")
        print(f"RCP: {rcp}")
        print(f"{'='*60}")

        da = load_cf_nc(rcp)
        kdtree, _, _ = build_kdtree(da)
        cell_indices = assign_cells(gdf, kdtree)

        # Pre-load all unique source years into RAM once
        source_years = list(set(year_map[rcp].values()))
        year_cache = preload_years(da, source_years, available_ram_gb)

        for nexus_year, source_year in sorted(year_map[rcp].items()):
            print(f"  nexus year {nexus_year} → source year {source_year}", end=" ")
            cf_means = annual_mean_cf(year_cache[source_year], cell_indices)
            print(f"  mean CF = {cf_means.mean():.4f}")

            for i, row in enumerate(gdf.itertuples()):
                records.append({
                    "dataset":      dataset_name,
                    "turbine_id":   row.turbine_id,
                    "municipality": row.municipality,
                    "node_id":      row.node_id,
                    "rcp":          rcp,
                    "year":         nexus_year,
                    "cf_mean":      float(cf_means[i]),
                })

    df_long = pd.DataFrame(records)
    print(f"\nSheet1: {len(df_long)} rows")

    # --- Sheet2: pivot to wide format ---
    df_pivot = df_long.pivot_table(
        index=["turbine_id", "municipality", "node_id", "year"],
        columns="rcp",
        values="cf_mean",
    ).reset_index()
    df_pivot.columns.name = None
    df_pivot = df_pivot.rename(columns={"rcp26": "rcp26_cf_mean", "rcp85": "rcp85_cf_mean"})

    # diff (relative): (rcp85 - rcp26) / rcp85
    df_pivot["diff_cf_mean"] = (
        (df_pivot["rcp85_cf_mean"] - df_pivot["rcp26_cf_mean"]) / df_pivot["rcp85_cf_mean"]
    )

    # Annual energy [MWh]
    df_pivot["E_ann_rcp26"] = df_pivot["rcp26_cf_mean"] * TURBINE_MW * HOURS_PER_YEAR
    df_pivot["E_ann_rcp85"] = df_pivot["rcp85_cf_mean"] * TURBINE_MW * HOURS_PER_YEAR
    df_pivot["E_ann_diff"]  = (
        (df_pivot["E_ann_rcp85"] - df_pivot["E_ann_rcp26"]) / df_pivot["E_ann_rcp85"]
    )

    print(f"Sheet2: {len(df_pivot)} rows")

    # --- Write Excel ---
    out_path = Path(OUTPUT_EXCEL)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"\nWriting: {out_path}")

    with pd.ExcelWriter(out_path, engine="openpyxl") as writer:
        df_long.to_excel(writer, sheet_name="Sheet1", index=False)
        df_pivot.to_excel(writer, sheet_name="Sheet2", index=False)

    print("Done.")


if __name__ == "__main__":
    main()
