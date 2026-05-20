"""
One-time script to seed compare_downscaled_cache.npz from known values.

Run this once to create the cache so compare_downscaled_wind.py can load
plots 1 and 2 without re-reading the NC files.

CDFs are not seeded (no way to reconstruct full value arrays from terminal
output). Plot 3 will be skipped until a full re-run with FORCE_RELOAD=True.
"""

import numpy as np
from pathlib import Path

CACHE_PATH = Path(__file__).parent / "compare_downscaled_cache.npz"

# =============================================================================
# Values from the 2026-04-15 run
# =============================================================================

historic_ws = 4.5563

raw_means = {
    "historic": 4.5563,
    "rcp26":    4.3320,
    "rcp85":    4.1661,
}

# means[(version, rcp, nominal_year)] — NaN for skipped years
means = {
    ("old", "rcp26", 2030): 4.5421,
    ("old", "rcp26", 2040): 4.5513,
    ("old", "rcp26", 2050): 4.5915,
    ("old", "rcp85", 2030): 4.9252,
    ("old", "rcp85", 2040): 4.7302,
    ("old", "rcp85", 2050): 5.0135,
    ("new", "rcp26", 2030): None,     # year not yet in file
    ("new", "rcp26", 2040): None,     # year not yet in file
    ("new", "rcp26", 2050): 4.5941,
    ("new", "rcp85", 2030): None,     # year not yet in file
    ("new", "rcp85", 2040): None,     # year not yet in file
    ("new", "rcp85", 2050): 5.0128,
}

# =============================================================================
# Build npz arrays  (same encoding as save_cache in compare_downscaled_wind.py)
# =============================================================================

arrays: dict = {"historic_ws": np.array(historic_ws)}

for k, v in raw_means.items():
    arrays[f"raw__{k}"] = np.array(v)

for (version, rcp, nominal_year), val in means.items():
    key = f"means__{version}__{rcp}__{nominal_year}"
    arrays[key] = np.array(val if val is not None else np.nan)

# No cdfs — load_cache fills missing keys with None automatically

np.savez_compressed(CACHE_PATH, **arrays)
print(f"Cache seeded: {CACHE_PATH}")
print(f"  {len([v for v in means.values() if v is not None])} means written, "
      f"0 CDFs (set RUN_PLOT3=False until FORCE_RELOAD rerun)")
