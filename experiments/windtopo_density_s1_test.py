"""
windtopo_density_s1_test.py

Tests on the phase 2 test box: air density correction of the hourly WindTopo speed (D), and D followed by the S1 cap
(thr 0.25, cap 0.30 on the mean CF), on the WindTopo level and after Stage 1 (rcp26 target years).

Usage (from the repository root):
    python -m experiments.windtopo_density_s1_test
"""

import logging
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.spatial import cKDTree

from climate_to_nexus.downscaling import apply_pooled_percentile_qdm, build_pooled_simh
from climate_to_nexus.power_curves import compute_smooth_power_curve
from experiments.compare_downscaling_region import _climate_file, _hourly_year, _to_cells
from experiments.windtopo_density_check import density_ratio
from experiments.windtopo_ridge_correction_test import CAP_CF, THR_CF, compress, make_cf_fn, solve_scale
from experiments.windtopo_ridge_hourly import LAT_RANGE, LON_RANGE, TURBINE, WT_NC, load_box, md_table

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
log = logging.getLogger(__name__)

PX = Path("windtopo_correction/phase3/ridge/per_pixel_crest.csv")
OUT = Path("windtopo_correction/phase3/density_s1.md")
RCP = "rcp26"
VARIANTS = ["original", "D", "D+S1"]
GROUP_NAMES = {0: "core", 1: "ring 1", 2: "ring 2", 3: "ring 3", -1: "beyond 10 km"}


def main():
    with open("modules_playlist/run_pipeline.toml", "rb") as f:
        config = tomllib.load(f)
    proc, paths, year_map = config["processing"], config["paths"], config["year_map"]
    cf_mean = make_cf_fn(compute_smooth_power_curve(TURBINE))

    ws, lat, lon = load_box(WT_NC, LAT_RANGE, LON_RANGE)
    px = pd.read_csv(PX)
    assert np.allclose(px.lat, lat) and np.allclose(px.lon, lon)
    grp, elev = px.group.to_numpy(), px.elev_m.to_numpy()

    d_ws = (ws * (density_ratio(elev) ** (1 / 3)).astype(np.float32)).astype(np.float32)
    cf_d = cf_mean(d_ws)
    k = np.ones(ws.shape[1])
    sel = cf_d > THR_CF
    k[sel] = solve_scale(d_ws[:, sel], compress(cf_d, THR_CF, CAP_CF)[sel], cf_mean)
    fields = {"original": ws, "D": d_ws, "D+S1": (d_ws * k).astype(np.float32)}
    cf = {v: cf_mean(f) for v, f in fields.items()}
    mean_v = {v: f.mean(0) for v, f in fields.items()}

    px["elev_band"] = pd.cut(elev, [0, 1100, 1300, 1500, 3000], labels=["< 1100 m", "1100-1300 m", "1300-1500 m", "> 1500 m"])
    px["group_name"] = [GROUP_NAMES[g] for g in grp]

    def table(by):
        rows = []
        for key, idx in px.groupby(by, observed=True).groups.items():
            i = np.asarray(idx)
            r = {by: str(key), "n": len(i)}
            for v in VARIANTS:
                r[f"median CF {v}"] = np.median(cf[v][i])
            for v in VARIANTS:
                r[f"max CF {v}"] = cf[v][i].max()
            r["pixels > 0.30 original / D / D+S1"] = " / ".join(str(int((cf[v][i] > CAP_CF + 1e-6).sum())) for v in VARIANTS)
            r["median speed ratio to atlas original / D+S1"] = (
                f"{np.median(mean_v['original'][i]) / np.median(px.v_atlas.to_numpy()[i]):.2f} / "
                f"{np.median(mean_v['D+S1'][i]) / np.median(px.v_atlas.to_numpy()[i]):.2f}")
            rows.append(r)
        return pd.DataFrame(rows)

    t_band, t_group = table("elev_band"), table("group_name")

    # Stage 1 on the box
    clim_file = _climate_file(paths["climate_3h_11km_dir"], proc["climate_model"], RCP)
    with xr.open_dataset(clim_file) as ds:
        sim_lat, sim_lon = ds.lat.values, ds.lon.values
        wind_3h = ds["wind100m"].load()
    la, lo = np.meshgrid(sim_lat, sim_lon, indexing="ij")
    _, nn = cKDTree(np.column_stack([la.ravel(), lo.ravel()])).query(np.column_stack([lat, lon]))
    used, cell_of_px = np.unique(nn, return_inverse=True)
    simh_da, pooled_years = build_pooled_simh(proc["reference_years"], clim_file)
    simh = _to_cells(simh_da, used)
    del simh_da
    years = list(year_map[RCP])
    s1_cf = {v: {} for v in VARIANTS}
    for ny, src in year_map[RCP].items():
        log.info(f"Stage 1 {RCP} Nexus {ny} (model {src})")
        simp = _to_cells(_hourly_year(wind_3h, src), used)
        for v, f in fields.items():
            out = apply_pooled_percentile_qdm(f, simh, simp, cell_of_px, proc.get("n_percentiles", 99))
            s1_cf[v][ny] = cf_mean(out)
            del out
    rows = []
    for gname in ["core", "ring 1", "ring 2", "ring 3"]:
        m = (px.group_name == gname).to_numpy()
        for v in VARIANTS:
            arr = np.stack([s1_cf[v][y] for y in years])[:, m]
            rows.append({"group": gname, "variant": v, "median mean CF": np.median(arr), "max mean CF": arr.max(),
                         "pixel-years above 0.30": int((arr > CAP_CF + 1e-6).sum()), "pixel-years": arr.size})
    t_s1 = pd.DataFrame(rows)

    md = [
        "# Density correction (D) and D + S1 cap on the test box",
        "",
        f"Area: phase 2 test box, {len(px)} pixels of about 265 m, hourly WindTopo 2016, {TURBINE}. D = hourly speed times (rho / rho0)^(1/3), rho from the "
        f"standard atmosphere at the pixel elevation (Copernicus 30 m DEM). D+S1 = D, then a per-pixel scale of the hourly series so that the mean CF equals "
        f"compress(mean CF of D) with thr {THR_CF}, cap {CAP_CF}. CF (-) = mean CF of the pixel; medians per bin. The speed ratio is the median mean speed "
        "(m/s) of WindTopo over the median Wind Atlas mean speed at 100 m (m/s) of the same pixels; D does not change speeds.",
        "",
        "## By elevation band",
        "",
        md_table(t_band),
        "",
        "## By phase 2 group",
        "",
        md_table(t_group),
        "",
        f"## After Stage 1 ({RCP}, pooled percentile QDM, reference years {pooled_years[0]}-{pooled_years[-1]}, Nexus years {', '.join(years)})",
        "",
        md_table(t_s1),
        "",
        f"S1 on top of D changes {int(sel.sum())} pixels ({sel.mean() * 100:.1f} % of the box); scale range {k[sel].min():.3f} to 1.",
    ]
    OUT.write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
