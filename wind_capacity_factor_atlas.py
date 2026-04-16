"""
Standalone script: compute annual wind capacity factors from Swiss Wind Atlas.

Reads Weibull wind distribution parameters (A, k) from a geodatabase and a
turbine power curve CSV, then integrates the power curve over the Weibull PDF
to produce an annual capacity factor for every spatial unit.

No dependencies on the rest of this repository.

Inputs
------
GDB_PATH        : ESRI File Geodatabase containing WEI_A and WEI_K fields
POWER_CURVE_PATH: CSV with columns  wind_speed [m/s]  and  power_kW [W]
OUTPUT_TIF      : GeoTIFF raster of capacity factors (one pixel per polygon)
OUTPUT_GPKG     : GeoPackage vector file with capacity_factor column (optional)

Notes
-----
- Wind atlas data is at 100 m height; assumes turbine hub is also at 100 m
  (no wind shear correction applied).
- Power curve column is named  power_kW  but contains values in Watts.
  Rated power is derived as the maximum value in that column.
- CF is computed as:
      CF = ∫₀^∞ P_norm(v) · f_Weibull(v; A, k) dv
  using vectorized trapezoid integration on a fine wind-speed grid.
- Processing is done in chunks to limit peak memory usage.
- The GeoTIFF is produced by rasterizing the vector polygons onto a regular
  grid.  Resolution is set by RASTER_RESOLUTION_M (in the data's CRS units).
"""

import sys
import numpy as np
import pandas as pd
import geopandas as gpd
import fiona
import rasterio
from rasterio.transform import from_bounds
from rasterio.features import rasterize as rio_rasterize

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

GDB_PATH = "data/1_inputs/Windatlas_100.gdb"
POWER_CURVE_PATH = "modules/test_files/power_curve_E-92_2350.csv"
OUTPUT_TIF  = "data/wind_atlas_capacity_factors.tif"
OUTPUT_GPKG = "data/wind_atlas_capacity_factors.gpkg"  # set to None to skip

# Layer name inside the GDB. Set to None to auto-select the first layer.
LAYER_NAME = None

# Raster output resolution in the CRS units of the GDB (metres for Swiss CRS,
# degrees for WGS84).  Adjust to match the Wind Atlas grid spacing.
RASTER_RESOLUTION = 100  # metres (if CRS is projected) or degrees (if geographic)

# Wind speed integration grid (m/s)
V_MIN = 0.0
V_MAX = 30.0
V_STEPS = 3000

# Chunk size for processing rows (controls peak memory use)
CHUNK_SIZE = 10_000

# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------

def load_power_curve(path: str) -> tuple[np.ndarray, np.ndarray]:
    """Return (wind_speed_array, normalized_power_array) from a CSV file.

    The CSV must have columns  wind_speed  and  power_kW  (values in Watts).
    Normalized power is in [0, 1] where 1 == rated power.
    """
    df = pd.read_csv(path)
    required = {"wind_speed", "power_kW"}
    if not required.issubset(df.columns):
        raise ValueError(
            f"Power curve CSV must contain columns {required}. "
            f"Found: {list(df.columns)}"
        )
    df = df.sort_values("wind_speed").reset_index(drop=True)

    # Ensure a zero-power entry at v = 0
    if df["wind_speed"].iloc[0] > 0:
        zero_row = pd.DataFrame({"wind_speed": [0.0], "power_kW": [0.0]})
        df = pd.concat([zero_row, df], ignore_index=True)

    rated_power = df["power_kW"].max()
    if rated_power == 0:
        raise ValueError("All power values in the curve are zero.")

    v = df["wind_speed"].to_numpy(dtype=float)
    p_norm = (df["power_kW"] / rated_power).to_numpy(dtype=float)

    print(f"  Power curve loaded: {len(v)} points, "
          f"rated power = {rated_power/1e3:.1f} kW, "
          f"cut-in ≈ {v[p_norm > 0][0]:.1f} m/s, "
          f"cut-out = {v[-1]:.1f} m/s")
    return v, p_norm


def compute_capacity_factors(
    A: np.ndarray,
    k: np.ndarray,
    v_grid: np.ndarray,
    p_norm_grid: np.ndarray,
) -> np.ndarray:
    """Vectorized capacity factor for arrays of Weibull parameters A and k.

    Parameters
    ----------
    A, k        : 1-D arrays of shape (N,) — Weibull scale and shape
    v_grid      : 1-D array of wind speeds for integration
    p_norm_grid : 1-D normalized power at each v_grid point

    Returns
    -------
    cf : 1-D array of shape (N,) with capacity factors in [0, 1]
    """
    # Guard against zero / NaN parameters
    valid = (A > 0) & (k > 0) & np.isfinite(A) & np.isfinite(k)

    cf = np.full(len(A), np.nan)
    if not valid.any():
        return cf

    A_v = A[valid, np.newaxis]          # (M, 1)
    k_v = k[valid, np.newaxis]          # (M, 1)
    v = v_grid[np.newaxis, :]           # (1, V)

    # Weibull PDF: f(v) = (k/A)(v/A)^(k-1) exp(-(v/A)^k)
    # Handle v=0 carefully (PDF is 0 there for k > 1, but 0^(k-1) may be inf)
    with np.errstate(divide="ignore", invalid="ignore"):
        va = np.where(v > 0, v / A_v, 0.0)
        pdf = np.where(
            v > 0,
            (k_v / A_v) * va ** (k_v - 1) * np.exp(-(va ** k_v)),
            0.0,
        )

    integrand = pdf * p_norm_grid       # (M, V)
    cf[valid] = np.trapz(integrand, v_grid, axis=1)
    return cf


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    # --- Discover GDB layer ------------------------------------------------
    print(f"\nReading geodatabase: {GDB_PATH}")
    layers = fiona.listlayers(GDB_PATH)
    print(f"  Available layers: {layers}")

    layer = LAYER_NAME if LAYER_NAME else layers[0]
    print(f"  Using layer: {layer}")

    # --- Load GDB ----------------------------------------------------------
    print("  Loading features (this may take a moment for large files)…")
    gdf = gpd.read_file(GDB_PATH, layer=layer)
    print(f"  Loaded {len(gdf):,} features | CRS: {gdf.crs}")

    for col in ("WEI_A", "WEI_K"):
        if col not in gdf.columns:
            print(f"ERROR: column '{col}' not found. Available: {list(gdf.columns)}")
            sys.exit(1)

    print(f"  WEI_A range: {gdf['WEI_A'].min():.2f} – {gdf['WEI_A'].max():.2f} m/s")
    print(f"  WEI_K range: {gdf['WEI_K'].min():.2f} – {gdf['WEI_K'].max():.2f}")

    # --- Load power curve --------------------------------------------------
    print(f"\nLoading power curve: {POWER_CURVE_PATH}")
    curve_v, curve_p_norm = load_power_curve(POWER_CURVE_PATH)

    # Build fine integration grid
    v_grid = np.linspace(V_MIN, V_MAX, V_STEPS)
    p_norm_grid = np.interp(v_grid, curve_v, curve_p_norm, left=0.0, right=0.0)

    # --- Compute capacity factors in chunks --------------------------------
    print(f"\nComputing capacity factors ({len(gdf):,} features, chunk size {CHUNK_SIZE:,})…")
    A_all = gdf["WEI_A"].to_numpy(dtype=float)
    k_all = gdf["WEI_K"].to_numpy(dtype=float)

    cf_all = np.empty(len(gdf), dtype=float)
    n_chunks = int(np.ceil(len(gdf) / CHUNK_SIZE))

    for i in range(n_chunks):
        start = i * CHUNK_SIZE
        end = min(start + CHUNK_SIZE, len(gdf))
        cf_all[start:end] = compute_capacity_factors(
            A_all[start:end], k_all[start:end], v_grid, p_norm_grid
        )
        print(f"  Chunk {i+1}/{n_chunks} done ({end:,}/{len(gdf):,})")

    gdf["capacity_factor"] = cf_all

    # --- Summary -----------------------------------------------------------
    cf_valid = cf_all[np.isfinite(cf_all)]
    print(f"\nCapacity factor summary ({len(cf_valid):,} valid features):")
    print(f"  Min  : {cf_valid.min():.4f} ({cf_valid.min()*100:.1f}%)")
    print(f"  Mean : {cf_valid.mean():.4f} ({cf_valid.mean()*100:.1f}%)")
    print(f"  Max  : {cf_valid.max():.4f} ({cf_valid.max()*100:.1f}%)")

    # --- Save GeoPackage (vector) ------------------------------------------
    if OUTPUT_GPKG:
        print(f"\nWriting vector output to: {OUTPUT_GPKG}")
        gdf.to_file(OUTPUT_GPKG, driver="GPKG")

    # --- Rasterize to GeoTIFF ----------------------------------------------
    print(f"\nRasterizing to GeoTIFF: {OUTPUT_TIF}")
    bounds = gdf.total_bounds          # (minx, miny, maxx, maxy)
    minx, miny, maxx, maxy = bounds

    width  = max(1, int(np.ceil((maxx - minx) / RASTER_RESOLUTION)))
    height = max(1, int(np.ceil((maxy - miny) / RASTER_RESOLUTION)))
    transform = from_bounds(minx, miny, maxx, maxy, width, height)

    print(f"  Grid size: {width} x {height} pixels "
          f"at {RASTER_RESOLUTION} {gdf.crs.axis_info[0].unit_name} resolution")

    # Build (geometry, value) pairs for rasterize — skip NaN rows
    shapes = [
        (geom, float(val))
        for geom, val in zip(gdf.geometry, gdf["capacity_factor"])
        if geom is not None and np.isfinite(val)
    ]

    raster = rio_rasterize(
        shapes,
        out_shape=(height, width),
        transform=transform,
        fill=np.nan,
        dtype="float32",
        all_touched=False,
    )

    crs_wkt = gdf.crs.to_wkt() if gdf.crs else None
    with rasterio.open(
        OUTPUT_TIF,
        "w",
        driver="GTiff",
        height=height,
        width=width,
        count=1,
        dtype="float32",
        crs=crs_wkt,
        transform=transform,
        nodata=np.nan,
        compress="deflate",
    ) as dst:
        dst.write(raster, 1)

    print("Done.")


if __name__ == "__main__":
    main()
