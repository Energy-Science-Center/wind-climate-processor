"""
windtopo_cf_cap_scale_check.py

Gate 4.2 check of the Stage 0 rasters: statistics of the density-corrected mean CF, cf_cap_scale and the elevation of the
valid WindTopo pixels, and a map of mean CF and cf_cap_scale.

Usage (from the repository root):
    python -m experiments.windtopo_cf_cap_scale_check
"""

from pathlib import Path

import matplotlib
import numpy as np
import rasterio

matplotlib.use("Agg")
import matplotlib.pyplot as plt

RASTER_DIR = Path("data/1_inputs/climate_wind/historical_1h_265m")
SCALE_TIF = RASTER_DIR / "WindTopo_cf_cap_scale_res5x.tif"
ELEVATION_TIF = RASTER_DIR / "WindTopo_elevation_100m_res5x.tif"
OUT = Path("windtopo_correction/phase4")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with rasterio.open(SCALE_TIF) as raster:
        scale, mean_cf, tags, bounds = raster.read(1), raster.read(2), raster.tags(), raster.bounds
    with rasterio.open(ELEVATION_TIF) as raster:
        elevation = raster.read(1)
    valid = np.isfinite(mean_cf)
    capped = mean_cf * scale

    print(tags)
    print(f"valid pixels {valid.sum()}; elevation (m) min {elevation[valid].min():.0f}, "
          f"median {np.median(elevation[valid]):.0f}, max {elevation[valid].max():.0f}")
    print(f"mean CF (-, annual mean 2016, density-corrected): max {mean_cf[valid].max():.3f}, "
          f"pixels > 0.30: {(mean_cf[valid] > .30).sum()}, > 0.25: {(mean_cf[valid] > .25).sum()}")
    print(f"mean CF after cf_cap_scale: max {np.nanmax(capped):.4f}, pixels >= 0.30: {(capped[valid] >= .30).sum()}")
    print(f"cf_cap_scale (-): min {np.nanmin(scale):.3f}, below 1 at {(scale[valid] < 1).sum()} pixels "
          f"({(scale[valid] < 1).mean() * 100:.2f} % of valid pixels)")

    fig, axes = plt.subplots(1, 2, figsize=(14, 4.5))
    extent = [bounds.left, bounds.right, bounds.bottom, bounds.top]
    for axis, values, title, vmin, vmax in [(axes[0], mean_cf, "mean CF, density-corrected (-)", 0, .45),
                                            (axes[1], scale, "cf_cap_scale (-)", .6, 1)]:
        image = axis.imshow(values, extent=extent, vmin=vmin, vmax=vmax, cmap="viridis")
        axis.set_title(title)
        plt.colorbar(image, ax=axis, shrink=.8)
    plt.tight_layout()
    plt.savefig(OUT / "cf_cap_scale_map.png", dpi=90)


if __name__ == "__main__":
    main()
