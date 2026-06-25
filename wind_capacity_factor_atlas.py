"""
Standalone script: compute annual wind capacity factors from Swiss Wind Atlas.

Reads Weibull wind distribution parameters (A, k) from a geodatabase and a
turbine power curve CSV, then integrates the power curve over the Weibull PDF
to produce an annual capacity factor for every spatial unit.

No dependencies on the rest of this repository.

Inputs
------
GDB_DIR         : Directory containing Windatlas_<height>.gdb folders
POWER_CURVE_DIR : Directory containing power curve CSV files
OUTPUT_DIR      : Directory for output files

Notes
-----
- Wind atlas data is available at 50, 75, 100, 125, 150 m heights.
- For turbines whose hub height falls between two atlas levels, Weibull scale
  parameter A is extrapolated using the power law; k is assumed height-invariant.
- Power curve column is named  power_kW  but contains values in Watts.
  Rated power is derived as the maximum value in that column.
- CF is computed as:
      CF = integral_0^inf P_norm(v) * f_Weibull(v; A, k) dv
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

GDB_DIR = "data/1_inputs/windatlas"
POWER_CURVE_DIR = "modules/test_files"
OUTPUT_DIR = "data"

# Layer name inside each GDB. Set to None to auto-select the first layer.
LAYER_NAME = None

RASTER_RESOLUTION = 100  # metres (if CRS is projected)

# Wind speed integration grid (m/s)
V_MIN = 0.0
V_MAX = 30.0
V_STEPS = 3000

CHUNK_SIZE = 10_000

TURBINES = [
    {
        "name": "enercon_e92_2350",
        "curve": "power_curve_E-92_2350.csv",
        "hub_m": 98,
        "atlas_heights": [100],
    },
    {
        "name": "leitwind_ltw90_2000",
        "curve": "power_curve_leitwind_ltw90_2000.csv",
        "hub_m": 80,
        "atlas_heights": [75, 100],
    },
    {
        "name": "enercon_e141_4200",
        "curve": "power_curve_enercon_e141_4200.csv",
        "hub_m": 114,
        "atlas_heights": [100, 125],
    },
]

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

    if df["wind_speed"].iloc[0] > 0:
        zero_row = pd.DataFrame({"wind_speed": [0.0], "power_kW": [0.0]})
        df = pd.concat([zero_row, df], ignore_index=True)

    rated_power = df["power_kW"].max()
    if rated_power == 0:
        raise ValueError("All power values in the curve are zero.")

    v = df["wind_speed"].to_numpy(dtype=float)
    p_norm = (df["power_kW"] / rated_power).to_numpy(dtype=float)

    print(f"  Power curve loaded: {len(v)} points, "
          f"rated power = {rated_power/1e6:.3f} MW, "
          f"cut-in ≈ {v[p_norm > 0][0]:.1f} m/s, "
          f"cut-out = {v[-1]:.1f} m/s")
    return v, p_norm


def load_gdb(gdb_path: str) -> gpd.GeoDataFrame:
    """Load a Wind Atlas GDB and return the GeoDataFrame with WEI_A and WEI_K."""
    layers = fiona.listlayers(gdb_path)
    layer = LAYER_NAME if LAYER_NAME else layers[0]
    print(f"  Loading {gdb_path} (layer: {layer})…")
    gdf = gpd.read_file(gdb_path, layer=layer)
    print(f"  Loaded {len(gdf):,} features | CRS: {gdf.crs}")
    for col in ("WEI_A", "WEI_K"):
        if col not in gdf.columns:
            print(f"ERROR: column '{col}' not found. Available: {list(gdf.columns)}")
            sys.exit(1)
    return gdf


def extrapolate_weibull_A(
    A_lo: np.ndarray,
    A_hi: np.ndarray,
    h_lo: float,
    h_hi: float,
    h_target: float,
) -> np.ndarray:
    """Extrapolate Weibull scale A to hub height using per-polygon power law exponent.

    k is assumed height-invariant and is not modified.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        alpha = np.where(
            (A_lo > 0) & (A_hi > 0),
            np.log(A_hi / A_lo) / np.log(h_hi / h_lo),
            0.143,  # fallback: 1/7 rule
        )
    return A_lo * (h_target / h_lo) ** alpha


def compute_capacity_factors(
    A: np.ndarray,
    k: np.ndarray,
    v_grid: np.ndarray,
    p_norm_grid: np.ndarray,
) -> np.ndarray:
    """Vectorized capacity factor for arrays of Weibull parameters A and k."""
    valid = (A > 0) & (k > 0) & np.isfinite(A) & np.isfinite(k)

    cf = np.full(len(A), np.nan)
    if not valid.any():
        return cf

    A_v = A[valid, np.newaxis]
    k_v = k[valid, np.newaxis]
    v = v_grid[np.newaxis, :]

    with np.errstate(divide="ignore", invalid="ignore"):
        va = np.where(v > 0, v / A_v, 0.0)
        pdf = np.where(
            v > 0,
            (k_v / A_v) * va ** (k_v - 1) * np.exp(-(va ** k_v)),
            0.0,
        )

    integrand = pdf * p_norm_grid
    cf[valid] = np.trapz(integrand, v_grid, axis=1)
    return cf


def write_outputs(gdf: gpd.GeoDataFrame, cf_all: np.ndarray, name: str) -> None:
    """Write capacity factors to GeoPackage and GeoTIFF."""
    gdf = gdf.copy()
    gdf["capacity_factor"] = cf_all

    cf_valid = cf_all[np.isfinite(cf_all)]
    print(f"\n  CF summary ({len(cf_valid):,} valid features):")
    print(f"    Min : {cf_valid.min():.4f} ({cf_valid.min()*100:.1f}%)")
    print(f"    Mean: {cf_valid.mean():.4f} ({cf_valid.mean()*100:.1f}%)")
    print(f"    Max : {cf_valid.max():.4f} ({cf_valid.max()*100:.1f}%)")

    gpkg_path = f"{OUTPUT_DIR}/wind_atlas_cf_{name}.gpkg"
    print(f"\n  Writing vector output: {gpkg_path}")
    gdf.to_file(gpkg_path, driver="GPKG")

    tif_path = f"{OUTPUT_DIR}/wind_atlas_cf_{name}.tif"
    print(f"  Rasterizing to: {tif_path}")
    bounds = gdf.total_bounds
    minx, miny, maxx, maxy = bounds
    width = max(1, int(np.ceil((maxx - minx) / RASTER_RESOLUTION)))
    height = max(1, int(np.ceil((maxy - miny) / RASTER_RESOLUTION)))
    transform = from_bounds(minx, miny, maxx, maxy, width, height)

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
        tif_path, "w",
        driver="GTiff", height=height, width=width,
        count=1, dtype="float32", crs=crs_wkt,
        transform=transform, nodata=np.nan, compress="deflate",
    ) as dst:
        dst.write(raster, 1)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    # Load all required GDB heights once
    required_heights = sorted({h for t in TURBINES for h in t["atlas_heights"]})
    print(f"Loading Wind Atlas GDBs for heights: {required_heights} m")
    gdbs: dict[int, gpd.GeoDataFrame] = {}
    for h in required_heights:
        gdb_path = f"{GDB_DIR}/Windatlas_{h}.gdb"
        gdbs[h] = load_gdb(gdb_path)

    v_grid = np.linspace(V_MIN, V_MAX, V_STEPS)

    for turbine in TURBINES:
        name = turbine["name"]
        hub_m = turbine["hub_m"]
        heights = turbine["atlas_heights"]
        curve_path = f"{POWER_CURVE_DIR}/{turbine['curve']}"

        print(f"\n{'='*60}")
        print(f"Turbine: {name}  (hub {hub_m} m)")

        # --- Power curve ---
        print(f"Loading power curve: {curve_path}")
        curve_v, curve_p_norm = load_power_curve(curve_path)
        p_norm_grid = np.interp(v_grid, curve_v, curve_p_norm, left=0.0, right=0.0)

        # --- Weibull parameters at hub height ---
        gdf_ref = gdbs[heights[0]]
        A_all = gdf_ref["WEI_A"].to_numpy(dtype=float)
        k_all = gdf_ref["WEI_K"].to_numpy(dtype=float)

        if len(heights) == 2:
            h_lo, h_hi = heights[0], heights[1]
            A_lo = gdbs[h_lo]["WEI_A"].to_numpy(dtype=float)
            A_hi = gdbs[h_hi]["WEI_A"].to_numpy(dtype=float)
            A_all = extrapolate_weibull_A(A_lo, A_hi, h_lo, h_hi, hub_m)
            print(f"  Extrapolated A from {h_lo} m + {h_hi} m → {hub_m} m hub")

        # --- Capacity factors in chunks ---
        print(f"\nComputing capacity factors ({len(gdf_ref):,} features)…")
        cf_all = np.empty(len(gdf_ref), dtype=float)
        n_chunks = int(np.ceil(len(gdf_ref) / CHUNK_SIZE))
        for i in range(n_chunks):
            start = i * CHUNK_SIZE
            end = min(start + CHUNK_SIZE, len(gdf_ref))
            cf_all[start:end] = compute_capacity_factors(
                A_all[start:end], k_all[start:end], v_grid, p_norm_grid
            )
            print(f"  Chunk {i+1}/{n_chunks} done ({end:,}/{len(gdf_ref):,})")

        write_outputs(gdf_ref, cf_all, name)

    print(f"\n{'='*60}")
    print("Done.")


if __name__ == "__main__":
    main()
