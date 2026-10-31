"""
windtopo_ridge_atlas_check.py

Compares the WindTopo mean CF with the Wind Atlas mean CF on the phase 2 test box, by distance to the core and by
WindTopo mean CF, before and after correction S1 (thr 0.25, cap 0.30). Reads only the phase 2 per-pixel table.

Usage (from the repository root):
    python -m experiments.windtopo_ridge_atlas_check
"""

from pathlib import Path

import numpy as np
import pandas as pd

from experiments.windtopo_ridge_correction_test import CAP_CF, THR_CF, compress
from experiments.windtopo_ridge_hourly import md_table

PHASE2 = Path("windtopo_correction/phase2/per_pixel.csv")
OUT = Path("windtopo_correction/phase3/atlas_check.md")


def main():
    px = pd.read_csv(PHASE2)
    px["cf_s1"] = compress(px.mean_cf, THR_CF, CAP_CF)

    edges = [-0.1, 0.0, 0.5, 1, 2, 3, 5, 10]
    labels = ["core", "0-0.5 km", "0.5-1 km", "1-2 km", "2-3 km", "3-5 km", "5-10 km"]
    px["dist_bin"] = pd.cut(px.dist_to_core_km, edges, labels=labels)
    by_dist = px.groupby("dist_bin", observed=True).agg(
        n=("mean_cf", "size"), windtopo=("mean_cf", "median"), after_S1=("cf_s1", "median"),
        atlas=("atlas_mean_cf", "median")).reset_index()
    by_dist["windtopo / atlas"] = by_dist.windtopo / by_dist.atlas
    by_dist["after S1 / atlas"] = by_dist.after_S1 / by_dist.atlas

    cf_edges = np.arange(0, 0.55, 0.05)
    px["cf_bin"] = pd.cut(px.mean_cf, cf_edges)
    by_cf = px.groupby("cf_bin", observed=True).agg(
        n=("mean_cf", "size"), windtopo=("mean_cf", "median"), atlas_median=("atlas_mean_cf", "median"),
        atlas_p10=("atlas_mean_cf", lambda s: s.quantile(.1)), atlas_p90=("atlas_mean_cf", lambda s: s.quantile(.9)),
        share_core_or_ring1=("group", lambda s: float((s <= 1).mean()))).reset_index()
    by_cf["cf_bin"] = by_cf.cf_bin.astype(str)
    by_cf["atlas / windtopo"] = by_cf.atlas_median / by_cf.windtopo

    md = [
        "# Wind Atlas check of the WindTopo excess on the test box",
        "",
        "Area: phase 2 test box, 3901 pixels of about 265 m. All values are mean CF (-) of the E-92/2350 curve, WindTopo 2016; "
        "the Wind Atlas mean CF (-) is averaged onto the WindTopo grid and its turbine type is not stated, so only ratios between "
        "groups are interpreted, not the level. Values are medians over the pixels of each bin.",
        "",
        "## By distance to the core",
        "",
        md_table(by_dist),
        "",
        "## By WindTopo mean CF (bins of 0.05)",
        "",
        md_table(by_cf),
    ]
    OUT.write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
