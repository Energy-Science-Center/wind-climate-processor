"""
windtopo_cf_cap_scale_vs_experiment.py

Compares the density-corrected mean CF of Stage 0 (band 2 of the cf_cap_scale TIF, table lookup on the 0.01 m/s power curve,
8784 hours) with the tested experiment (windtopo_density_windpowerlib.cf_density_corrected, interpolated curve, 8760 hours
without Feb 29) on the Jura box of phase 2.

Usage (from the repository root):
    python -m experiments.windtopo_cf_cap_scale_vs_experiment
"""

import numpy as np
import rasterio

from climate_to_nexus.constants import HUB_HEIGHT_M
from climate_to_nexus.power_curves import compute_smooth_power_curve
from experiments.windtopo_cf_cap_scale_check import ELEVATION_TIF, SCALE_TIF
from experiments.windtopo_density_regions import BOXES
from experiments.windtopo_density_windpowerlib import cf_density_corrected
from experiments.windtopo_ridge_hourly import TURBINE, WT_NC, load_box

BOX = "Jura (phase 2 box)"


def main():
    ws, lat, lon = load_box(WT_NC, *BOXES[BOX])
    with rasterio.open(SCALE_TIF) as raster:
        stage0_cf = raster.read(2)
        transform = raster.transform
    with rasterio.open(ELEVATION_TIF) as raster:
        elevation = raster.read(1)
    rows = np.floor((lat - transform.f) / transform.e).astype(int)
    cols = np.floor((lon - transform.c) / transform.a).astype(int)

    experiment_cf = cf_density_corrected(ws, elevation[rows, cols] + HUB_HEIGHT_M, compute_smooth_power_curve(TURBINE))
    stage0 = stage0_cf[rows, cols]
    difference = stage0 - experiment_cf
    relative = difference[experiment_cf > 0.02] / experiment_cf[experiment_cf > 0.02] * 100
    print(f"{BOX}: {len(lat)} pixels, mean CF (-) annual mean 2016, {TURBINE}, density-corrected at hub altitude")
    print(f"Stage 0 minus experiment (-): max abs {np.abs(difference).max():.4f}, mean {difference.mean():.5f}")
    print(f"relative difference (% of the experiment, pixels with mean CF > 0.02): median {np.median(relative):.3f}, "
          f"5th to 95th percentile {np.percentile(relative, 5):.3f} to {np.percentile(relative, 95):.3f}")


if __name__ == "__main__":
    main()
