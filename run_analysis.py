"""
run_analysis.py  —  consolidated analysis and plot script
Run from repo root: python run_analysis.py

Reads all paths from modules_playlist/run_pipeline.toml.
Analysis-specific settings (scenarios, year toggles) come from
modules_playlist/run_analysis.toml.

Which analyses to run is controlled by [run] booleans in run_analysis.toml.
"""

from __future__ import annotations

import logging
import os
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s — %(levelname)s — %(message)s",
)
log = logging.getLogger(__name__)

PIPELINE_TOML = Path("modules_playlist/run_pipeline.toml")
ANALYSIS_TOML = Path("modules_playlist/run_analysis.toml")
TARGET_CRS = "EPSG:4326"

POWER_CURVE_CSV = Path("modules/test_files/power_curve_E-92_2350.csv")
TURBINE_MW = 2.35
HOURS_PER_YEAR = 8760


# =============================================================================
# Config loading
# =============================================================================

def _load_toml(path: Path) -> dict:
    with open(path, "rb") as fh:
        return tomllib.load(fh)


def load_configs() -> tuple[dict, dict]:
    pipeline = _load_toml(PIPELINE_TOML)
    analysis = _load_toml(ANALYSIS_TOML)
    return pipeline, analysis


def build_year_map(analysis_cfg: dict) -> dict:
    raw = analysis_cfg.get("year_map", {})
    return {
        rcp: {int(k): int(v) for k, v in years.items()}
        for rcp, years in raw.items()
    }


def out_dir(name: str) -> Path:
    p = Path("data/4_plots") / name
    p.mkdir(parents=True, exist_ok=True)
    return p


# =============================================================================
# Shared spatial helpers
# =============================================================================

def _apply_windtopo_mask(da, hist_nc_path: str):
    """
    Mask a DataArray to valid wind-domain pixels using the WindTopo NC grid.
    Builds a boolean mask from the first timestep (non-null and > 0),
    then reindexes it to da's spatial grid (nearest-neighbour).
    """
    import xarray as xr

    ds_mask = xr.open_dataset(hist_nc_path)
    hist = ds_mask["historical_wind_speed"].isel(time=0, drop=True)
    valid = (~hist.isnull()) & (hist > 0)
    mask_on_da = valid.reindex_like(da.isel(time=0, drop=True), method="nearest")
    ds_mask.close()
    return da.where(mask_on_da, drop=False)


def _write_stat_tifs(mean_map, min_map, max_map, stem: str, out: Path):
    """Write mean/min/max DataArrays as GeoTIFFs under out/."""
    import numpy as np

    for tag, da_stat in [("mean", mean_map), ("min", min_map), ("max", max_map)]:
        tif = out / f"{stem}_{tag}.tif"
        da_out = (
            da_stat
            .rename({"lat": "y", "lon": "x"})
            .rio.set_spatial_dims(x_dim="x", y_dim="y")
            .rio.write_crs(da_stat.rio.crs or TARGET_CRS)
        )
        da_out.rio.to_raster(tif, dtype=np.float32, compress="deflate")
        log.info(f"Saved TIF: {tif}")


def _compute_stats(da_year):
    """Return (mean_map, min_map, max_map) computed together via dask."""
    from dask import compute as dask_compute

    mean_map = da_year.mean("time", skipna=True)
    min_map  = da_year.min("time",  skipna=True)
    max_map  = da_year.max("time",  skipna=True)
    mean_map, min_map, max_map = dask_compute(mean_map, min_map, max_map)
    return mean_map, min_map, max_map


# =============================================================================
# KDTree helpers (shared across turbine analyses)
# =============================================================================

def _build_kdtree(da):
    from scipy.spatial import KDTree
    lats = da["lat"].values
    lons = da["lon"].values
    lon_grid, lat_grid = np.meshgrid(lons, lats)
    tree = KDTree(np.column_stack([lat_grid.ravel(), lon_grid.ravel()]))
    return tree, len(lons)


def _assign_cells(gdf, kdtree) -> np.ndarray:
    pts = np.column_stack([gdf.geometry.y.values, gdf.geometry.x.values])
    _, indices = kdtree.query(pts)
    return indices


def _preload_year(da, source_year: int, available_ram_gb: float,
                  steps_per_year: int) -> np.ndarray:
    da_year = da.sel(time=da.time.dt.year == source_year)
    if da_year.time.size == 0:
        raise ValueError(f"Year {source_year} not found in dataset")

    n_el = da_year.time.size * len(da_year["lat"]) * len(da_year["lon"])
    slice_gb = n_el * np.dtype("float32").itemsize / 1e9

    if available_ram_gb > 0 and slice_gb <= available_ram_gb:
        log.info(f"  Loading year {source_year} into RAM ({slice_gb:.2f} GB) …")
        arr = da_year.values
    else:
        log.info(f"  Loading year {source_year} via dask ({slice_gb:.2f} GB) …")
        arr = da_year.compute().values

    if arr.shape[0] == steps_per_year + 24 * 8:
        t_idx = pd.DatetimeIndex(da_year.time.values)
        arr = arr[~((t_idx.month == 2) & (t_idx.day == 29))]
    if arr.shape[0] != steps_per_year:
        raise ValueError(
            f"Unexpected step count {arr.shape[0]} for year {source_year}"
        )
    return arr


def _load_power_curve():
    df = pd.read_csv(POWER_CURVE_CSV)
    ws  = df["wind_speed"].values.astype(float)
    pwr = df["power_kW"].values.astype(float)
    cf  = pwr / pwr.max()
    return ws, cf


# =============================================================================
# 1. coarse_wind_annual_maps
# =============================================================================

def coarse_wind_annual_maps(paths: dict, year_map: dict, scenarios: list):
    """
    Annual mean/min/max TIFs of the raw 11 km climate wind speed per RCP/year.
    Upsamples to the fine WindTopo mask grid, crops to valid wind-zone pixels.
    """
    import xarray as xr
    import rioxarray as rxr

    wind_dir  = paths["climate_3h_11km_dir"]
    mask_path = paths["wind_topo_mask"]

    mask = rxr.open_rasterio(mask_path).squeeze(drop=True)
    if mask.rio.crs is None:
        mask = mask.rio.write_crs(TARGET_CRS)
    mask = mask.rename({"y": "lat", "x": "lon"})
    valid_mask = (~mask.isnull()) & (mask > -900) & (mask != 0)

    for rcp in scenarios:
        nc_file = (
            Path(wind_dir) /
            f"wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_{rcp}.nc"
        )
        log.info(f"[coarse_wind] Opening {nc_file.name} …")
        ds = xr.open_dataset(
            nc_file,
            chunks={"time": 2920, "lat": -1, "lon": -1},
        )
        wind_var = list(ds.data_vars)[0]

        source_years = sorted(set(year_map[rcp].values()))
        if 2016 not in source_years:
            source_years = [2016] + source_years

        od = out_dir("coarse_wind_annual_maps")
        rows = []

        for year in source_years:
            da_year = ds[wind_var].sel(time=ds["time"].dt.year == year)
            if da_year.time.size == 0:
                log.warning(f"[coarse_wind] {rcp} year {year}: no data, skipping")
                continue

            mean_map, min_map, max_map = _compute_stats(da_year)

            ds_stats = xr.Dataset({"mean": mean_map, "min": min_map, "max": max_map})
            if ds_stats.rio.crs is None:
                ds_stats = ds_stats.rio.write_crs(TARGET_CRS)

            ds_xy = ds_stats.rename({"lat": "y", "lon": "x"}).rio.set_spatial_dims(
                x_dim="x", y_dim="y"
            )
            mask_xy = mask.rename({"lat": "y", "lon": "x"}).rio.set_spatial_dims(
                x_dim="x", y_dim="y"
            )
            ds_match = ds_xy.interp(y=mask_xy["y"], x=mask_xy["x"], method="nearest")
            ds_match = ds_match.rename({"y": "lat", "x": "lon"})
            ds_crop  = ds_match.where(valid_mask)

            mean_all = ds_crop["mean"].mean(("lat", "lon"), skipna=True).item()
            min_all  = ds_crop["min"].min(("lat", "lon"),  skipna=True).item()
            max_all  = ds_crop["max"].max(("lat", "lon"),  skipna=True).item()
            rows.append({"rcp": rcp, "year": year,
                         "mean": mean_all, "min": min_all, "max": max_all})
            log.info(
                f"[coarse_wind] {rcp} {year}: mean={mean_all:.3f} "
                f"min={min_all:.3f} max={max_all:.3f}"
            )

            _write_stat_tifs(
                ds_crop["mean"], ds_crop["min"], ds_crop["max"],
                stem=f"coarse_wind_{rcp}_{year}",
                out=od,
            )

        pd.DataFrame(rows).to_csv(od / f"coarse_wind_annual_summary_{rcp}.csv", index=False)
        ds.close()
    log.info("[coarse_wind] done.")


# =============================================================================
# 2. historical_wind_maps
# =============================================================================

def historical_wind_maps(paths: dict):
    """
    Annual mean/min/max TIFs of WindTopo historical wind speed (2016).
    """
    import xarray as xr

    hist_nc = paths["wind_historical_nc_dir"]
    nc_file = Path(hist_nc) / "WindTopo_windspeed_100m_res5x.nc"

    log.info(f"[hist_wind] Opening {nc_file.name} …")
    ds = xr.open_dataset(
        nc_file,
        chunks={"time": -1, "lat": 200, "lon": 200},
    )

    years = [2016]
    od = out_dir("historical_wind_maps")
    rows = []

    for year in years:
        da_year = ds["historical_wind_speed"].sel(
            time=ds["time"].dt.year == year
        )
        if da_year.time.size == 0:
            log.warning(f"[hist_wind] year {year}: no data, skipping")
            continue

        mean_map, min_map, max_map = _compute_stats(da_year)

        mean_all = mean_map.mean(("lat", "lon"), skipna=True).item()
        min_all  = min_map.min(("lat", "lon"),   skipna=True).item()
        max_all  = max_map.max(("lat", "lon"),   skipna=True).item()
        rows.append({"year": year,
                     "mean": mean_all, "min": min_all, "max": max_all})
        log.info(
            f"[hist_wind] {year}: mean={mean_all:.3f} "
            f"min={min_all:.3f} max={max_all:.3f}"
        )

        crs = ds.rio.crs or TARGET_CRS
        for tag, da_stat in [
            ("mean", mean_map), ("min", min_map), ("max", max_map)
        ]:
            tif = od / f"historical_wind_{year}_{tag}.tif"
            (
                da_stat
                .rename({"lat": "y", "lon": "x"})
                .rio.set_spatial_dims(x_dim="x", y_dim="y")
                .rio.write_crs(crs)
                .rio.to_raster(tif, dtype=np.float32, compress="deflate")
            )
            log.info(f"Saved TIF: {tif}")

    pd.DataFrame(rows).to_csv(od / "historical_wind_annual_summary.csv", index=False)
    ds.close()
    log.info("[hist_wind] done.")


# =============================================================================
# 3. downscaled_wind_maps
# =============================================================================

def downscaled_wind_maps(paths: dict, year_map: dict, scenarios: list):
    """
    Annual mean/min/max TIFs of bias-corrected wind speed per RCP/year.
    Masks to valid WindTopo pixels via nearest-neighbour reindex.
    """
    import xarray as xr

    ds_dir  = paths["wind_downscaled_dir"]
    hist_nc = Path(paths["wind_historical_nc_dir"]) / "WindTopo_windspeed_100m_res5x.nc"
    od = out_dir("downscaled_wind_maps")

    for rcp in scenarios:
        for nominal_year, source_year in sorted(year_map[rcp].items()):
            nc_file = Path(ds_dir) / f"wind_speed_100m_downscaled_{rcp}_{source_year}.nc"
            if not nc_file.exists():
                nc_file = Path(ds_dir) / f"wind_speed_100m_downscaled_{rcp}.nc"
            if not nc_file.exists():
                log.warning(
                    f"[ds_wind] No NC found for {rcp} {source_year}, skipping."
                )
                continue

            log.info(f"[ds_wind] Opening {nc_file.name} …")
            ds_in = xr.open_dataset(
                nc_file,
                chunks={"time": -1, "lat": 200, "lon": 200},
            )
            wind_var = list(ds_in.data_vars)[0]
            da_year  = ds_in[wind_var].sel(
                time=ds_in["time"].dt.year == source_year
            )
            if da_year.time.size == 0:
                log.warning(
                    f"[ds_wind] {rcp} source year {source_year} not in file, skipping"
                )
                ds_in.close()
                continue

            da_masked = _apply_windtopo_mask(da_year, str(hist_nc))
            mean_map, min_map, max_map = _compute_stats(da_masked)

            stem = f"downscaled_wind_{rcp}_{nominal_year}"
            _write_stat_tifs(mean_map, min_map, max_map, stem=stem, out=od)
            ds_in.close()

    log.info("[ds_wind] done.")


# =============================================================================
# 4. downscaling_bias_check
# =============================================================================

def downscaling_bias_check(paths: dict, year_map: dict):
    """
    ECDF / Q-Q figure + calibration + CDF comparison PNGs for the downscaling
    bias check.  Requires a turbine GeoJSON to define the spatial sample.

    Runs all four compare_downscaled_wind plots:
      plot1 — annual mean bar chart old-QDM vs new delta
      plot2 — calibration year sanity check
      plot3 — empirical CDFs per nominal year
      plot4 — signal preservation check from diagnostic NC files
    Plus the separate ECDF/Q-Q bias diagnosis (wind_speed_bias_diagnosis logic).
    """
    import dask
    import geopandas as gpd
    import xarray as xr
    import matplotlib.pyplot as plt
    import matplotlib.gridspec as gridspec
    from scipy.spatial import KDTree

    wind_dir  = paths["climate_3h_11km_dir"]
    hist_nc   = Path(paths["wind_historical_nc_dir"]) / "WindTopo_windspeed_100m_res5x.nc"
    ds_dir    = paths["wind_downscaled_dir"]
    geojson_dir = paths["turbine_placement_geojson_dir"]
    perf_cfg    = paths.get("_performance", {})
    available_ram_gb: float = perf_cfg.get("available_ram_gb", 0)
    dask_threads: int       = perf_cfg.get("dask_threads", 0)

    if dask_threads > 0:
        dask.config.set(scheduler="threads", num_workers=dask_threads)

    geojson_candidates = sorted(Path(geojson_dir).glob("*.geojson"))
    if not geojson_candidates:
        log.error("[bias_check] No GeoJSON found in turbine_placement_geojson_dir — skipping.")
        return
    geojson = geojson_candidates[0]
    log.info(f"[bias_check] Using GeoJSON: {geojson.name}")

    gdf = gpd.read_file(geojson)
    if gdf.crs.to_epsg() != 4326:
        gdf = gdf.to_crs("EPSG:4326")
    log.info(f"[bias_check] {len(gdf)} turbines")

    od = out_dir("downscaling_bias_check")

    YEAR = 2016
    STEPS_3H = 2920
    STEPS_1H = 8760

    nominal_years = [2030, 2040, 2050]

    # ----- helpers -----------------------------------------------------------

    def _build_tree_from_nc(nc_path: str):
        ds = xr.open_dataset(nc_path, chunks={"time": -1, "lat": -1, "lon": -1})
        da = ds[list(ds.data_vars)[0]]
        tree, n_lons = _build_kdtree(da)
        ds.close()
        return tree, n_lons

    def _extract_values(nc_path: str, year: int,
                        u_rows, u_cols, steps_per_year: int) -> np.ndarray | None:
        if not Path(nc_path).exists():
            return None
        ds = xr.open_dataset(nc_path, chunks={"time": -1, "lat": -1, "lon": -1})
        da = ds[list(ds.data_vars)[0]]
        da_year = da.sel(time=da.time.dt.year == year)
        if da_year.time.size == 0:
            ds.close()
            return None
        n_el = da_year.time.size * len(da["lat"]) * len(da["lon"])
        if available_ram_gb > 0 and n_el * 4 / 1e9 <= available_ram_gb:
            arr = da_year.values
        else:
            arr = da_year.compute().values
        t_idx = pd.DatetimeIndex(da_year.time.values)
        arr = arr[~((t_idx.month == 2) & (t_idx.day == 29))]
        if arr.shape[0] != steps_per_year:
            ds.close()
            return None
        profiles = arr[:, u_rows, u_cols].ravel().astype(float)
        ds.close()
        return profiles[~np.isnan(profiles)]

    # ----- extract 2016 raw values for ECDF/Q-Q ------------------------------
    log.info("[bias_check] Extracting RCP 2016 raw values …")

    raw_nc_26 = str(
        Path(wind_dir) /
        f"wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_rcp26.nc"
    )
    raw_nc_85 = str(
        Path(wind_dir) /
        f"wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_rcp85.nc"
    )

    tree_raw, n_lons_raw = _build_tree_from_nc(raw_nc_26)
    u_cells_raw, _ = np.unique(
        _assign_cells(gdf, tree_raw), return_inverse=True
    )
    u_cells_raw  = np.unique(_assign_cells(gdf, tree_raw))
    u_rows_raw   = u_cells_raw // n_lons_raw
    u_cols_raw   = u_cells_raw % n_lons_raw

    ws_rcp26 = _extract_values(raw_nc_26, YEAR, u_rows_raw, u_cols_raw, STEPS_3H)
    ws_rcp85 = _extract_values(raw_nc_85, YEAR, u_rows_raw, u_cols_raw, STEPS_3H)

    # extract historic 2016 values
    log.info("[bias_check] Extracting historic 2016 values …")
    ds_hist = xr.open_dataset(
        str(hist_nc), chunks={"time": 720, "lat": -1, "lon": -1}
    )
    da_hist = ds_hist["historical_wind_speed"]
    tree_hist, n_lons_hist = _build_kdtree(da_hist)
    u_cells_hist = np.unique(_assign_cells(gdf, tree_hist))
    u_rows_hist  = u_cells_hist // n_lons_hist
    u_cols_hist  = u_cells_hist % n_lons_hist

    row_idx = xr.DataArray(u_rows_hist, dims="cell")
    col_idx = xr.DataArray(u_cols_hist, dims="cell")
    da_hist_year = da_hist.sel(time=da_hist.time.dt.year == YEAR)
    profiles_hist = da_hist_year.isel(lat=row_idx, lon=col_idx).compute().values.astype(float)
    profiles_hist[profiles_hist == -9999.0] = np.nan

    t_hist = pd.DatetimeIndex(da_hist_year.time.values)
    profiles_hist = profiles_hist[~((t_hist.month == 2) & (t_hist.day == 29))]
    ws_hist = profiles_hist.ravel()
    ws_hist = ws_hist[~np.isnan(ws_hist)]
    ds_hist.close()

    # ----- ECDF / Q-Q plot ---------------------------------------------------
    if ws_rcp26 is not None and ws_rcp85 is not None and len(ws_hist) > 0:
        COLORS_EQ = {
            "Historic 2016": "#2c7bb6",
            "RCP 2.6 2016":  "#1a9641",
            "RCP 8.5 2016":  "#d7191c",
        }
        PERCENTILES = [10, 25, 50, 75, 90]
        probs   = np.linspace(0.01, 0.99, 200)
        q_hist  = np.quantile(ws_hist,  probs)
        q_rcp26 = np.quantile(ws_rcp26, probs)
        q_rcp85 = np.quantile(ws_rcp85, probs)

        def _ecdf(data):
            s = np.sort(data)
            p = np.arange(1, len(s) + 1) / len(s)
            return s, p

        fig = plt.figure(figsize=(14, 6))
        gs  = gridspec.GridSpec(1, 2, figure=fig, wspace=0.35)
        ax1 = fig.add_subplot(gs[0])
        ax2 = fig.add_subplot(gs[1])

        for ws, label in [(ws_hist,  "Historic 2016"),
                          (ws_rcp26, "RCP 2.6 2016"),
                          (ws_rcp85, "RCP 8.5 2016")]:
            sv, cp = _ecdf(ws)
            ax1.plot(sv, cp, color=COLORS_EQ[label], linewidth=1.8, label=label)
            for p in PERCENTILES:
                qv = np.percentile(ws, p)
                ax1.scatter(qv, p / 100, color=COLORS_EQ[label], s=30, zorder=4)

        ax1.set_xlabel("Wind speed  [m/s]")
        ax1.set_ylabel("Cumulative probability")
        ax1.set_title("Empirical CDFs — 2016 wind speed\nat turbine locations")
        ax1.legend(fontsize=9)
        ax1.grid(True, linewidth=0.4, alpha=0.5)

        all_q = np.concatenate([q_hist, q_rcp26, q_rcp85])
        lim   = (all_q.min() * 0.97, all_q.max() * 1.03)
        ax2.plot(lim, lim, color="0.5", linewidth=1.0, linestyle="--",
                 zorder=1, label="1:1 (no bias)")
        ax2.plot(q_hist, q_rcp26, color=COLORS_EQ["RCP 2.6 2016"],
                 linewidth=2.0, label="RCP 2.6 vs historic")
        ax2.plot(q_hist, q_rcp85, color=COLORS_EQ["RCP 8.5 2016"],
                 linewidth=2.0, label="RCP 8.5 vs historic")
        for p in PERCENTILES:
            qh  = np.percentile(ws_hist,  p)
            q26 = np.percentile(ws_rcp26, p)
            q85 = np.percentile(ws_rcp85, p)
            ax2.scatter([qh, qh], [q26, q85],
                        c=[COLORS_EQ["RCP 2.6 2016"], COLORS_EQ["RCP 8.5 2016"]],
                        s=50, zorder=5)
            ax2.annotate(f"P{p}", (qh, q85),
                         textcoords="offset points", xytext=(4, 2),
                         fontsize=7, color="0.3")
        ax2.set_xlim(lim); ax2.set_ylim(lim)
        ax2.set_xlabel("Historic 2016 quantile  [m/s]")
        ax2.set_ylabel("RCP quantile  [m/s]")
        ax2.set_title("Q-Q plot — RCP vs historic 2016")
        ax2.legend(fontsize=9)
        ax2.grid(True, linewidth=0.4, alpha=0.5)

        plt.suptitle("Wind speed bias diagnosis — 2016, before QDM", fontsize=12)
        plt.tight_layout()
        fig_path = od / "wind_speed_bias_ecdf_qq.png"
        plt.savefig(fig_path, dpi=150, bbox_inches="tight")
        plt.close()
        log.info(f"[bias_check] Saved {fig_path}")

        # quantile CSV
        rows_q = []
        for p in PERCENTILES:
            qh  = np.percentile(ws_hist,  p)
            q26 = np.percentile(ws_rcp26, p)
            q85 = np.percentile(ws_rcp85, p)
            rows_q.append({
                "percentile":          p,
                "historic_m_s":        round(qh,  3),
                "rcp26_m_s":           round(q26, 3),
                "rcp85_m_s":           round(q85, 3),
                "diff_rcp26_hist_m_s": round(q26 - qh, 3),
                "diff_rcp85_hist_m_s": round(q85 - qh, 3),
                "diff_rcp26_hist_pct": round((q26 - qh) / qh * 100, 2),
                "diff_rcp85_hist_pct": round((q85 - qh) / qh * 100, 2),
            })
        pd.DataFrame(rows_q).to_csv(od / "wind_speed_bias_quantiles.csv", index=False)

    # ----- diagnostic mean plots (Plot 4 from compare_downscaled_wind) -------
    diag_data: dict = {}
    for rcp in ["rcp26", "rcp85"]:
        for nominal_year in nominal_years:
            actual_year = year_map[rcp].get(nominal_year)
            if actual_year is None:
                continue
            diag_path = Path(ds_dir) / f"wind_means_diagnostic_{rcp}_{actual_year}.nc"
            if not diag_path.exists():
                diag_data[(rcp, nominal_year)] = None
                continue
            with xr.open_dataset(diag_path) as dds:
                diag_data[(rcp, nominal_year)] = {
                    var: float(np.nanmean(dds[var].values))
                    for var in ("mean_obs", "mean_simp", "mean_corrected")
                    if var in dds
                }

    if any(v is not None for v in diag_data.values()):
        import matplotlib.pyplot as plt
        LABELS_RCP = {"rcp26": "RCP 2.6", "rcp85": "RCP 8.5"}
        COLORS_RCP = {"rcp26": "#4575b4", "rcp85": "#d73027"}
        fig, axes = plt.subplots(1, 2, figsize=(14, 5), sharey=True)
        x     = np.arange(len(nominal_years))
        width = 0.25
        bar_styles = {
            "mean_obs":       dict(color="#aec7e8", edgecolor="k", linewidth=0.6),
            "mean_simp":      dict(color="#ffbb78", edgecolor="k", linewidth=0.6),
            "mean_corrected": dict(color="#98df8a", edgecolor="k", linewidth=0.6),
        }
        bar_labels = {
            "mean_obs":       "Obs (historical reference)",
            "mean_simp":      "Simp (raw climate model)",
            "mean_corrected": "Corrected (downscaled output)",
        }
        offsets = {"mean_obs": -width, "mean_simp": 0.0, "mean_corrected": width}

        for ax, rcp in zip(axes, ["rcp26", "rcp85"]):
            for var, offset in offsets.items():
                vals = [
                    (diag_data.get((rcp, ny)) or {}).get(var)
                    for ny in nominal_years
                ]
                bars = ax.bar(
                    x + offset, [v if v is not None else 0 for v in vals],
                    width * 0.9, label=bar_labels[var], **bar_styles[var]
                )
                for bar, v in zip(bars, vals):
                    if v is None:
                        bar.set_facecolor("lightgrey"); bar.set_hatch("//"); bar.set_height(0.05)
                    else:
                        ax.text(
                            bar.get_x() + bar.get_width() / 2, v + 0.02,
                            f"{v:.3f}", ha="center", va="bottom", fontsize=7
                        )
            actual_labels = [
                f"{ny}\n(→{year_map[rcp].get(ny, '?')})"
                for ny in nominal_years
            ]
            ax.set_xticks(x); ax.set_xticklabels(actual_labels, fontsize=9)
            ax.set_title(LABELS_RCP[rcp], fontsize=11)
            ax.legend(fontsize=8); ax.grid(axis="y", linewidth=0.4, alpha=0.5)
        axes[0].set_ylabel("Spatial mean wind speed  [m/s]", fontsize=10)
        fig.suptitle(
            "Signal preservation check — corrected mean should equal simp mean",
            fontsize=11,
        )
        plt.tight_layout()
        fig_path = od / "compare_downscaled_calibration.png"
        plt.savefig(fig_path, dpi=150, bbox_inches="tight")
        plt.close()
        log.info(f"[bias_check] Saved {fig_path}")

    # ----- downscaled annual-mean CDF comparison per nominal year ------------
    import matplotlib.pyplot as plt

    COLORS_CDF = {"rcp26": "#4575b4", "rcp85": "#d73027"}
    fig, axes = plt.subplots(1, len(nominal_years), figsize=(15, 5), sharey=True)
    for ax, nominal_year in zip(axes, nominal_years):
        any_line = False
        for rcp in ["rcp26", "rcp85"]:
            actual_year = year_map[rcp].get(nominal_year)
            if actual_year is None:
                continue
            nc_file = Path(ds_dir) / f"wind_speed_100m_downscaled_{rcp}_{actual_year}.nc"
            if not nc_file.exists():
                nc_file = Path(ds_dir) / f"wind_speed_100m_downscaled_{rcp}.nc"
            if not nc_file.exists():
                continue
            tree_ds, n_lons_ds = _build_tree_from_nc(str(nc_file))
            u_cells_ds = np.unique(_assign_cells(gdf, tree_ds))
            u_rows_ds  = u_cells_ds // n_lons_ds
            u_cols_ds  = u_cells_ds % n_lons_ds
            vals = _extract_values(
                str(nc_file), actual_year, u_rows_ds, u_cols_ds, HOURS_PER_YEAR
            )
            if vals is None or len(vals) == 0:
                continue
            sv = np.sort(vals)
            cp = np.arange(1, len(sv) + 1) / len(sv)
            ax.plot(sv, cp, color=COLORS_CDF[rcp], linewidth=1.8,
                    label=f"{rcp} (→{actual_year})")
            any_line = True
        ax.set_title(f"Nominal {nominal_year}", fontsize=9)
        ax.set_xlabel("Wind speed  [m/s]", fontsize=9)
        ax.grid(True, linewidth=0.4, alpha=0.5)
        if any_line:
            ax.legend(fontsize=7)
    axes[0].set_ylabel("Cumulative probability", fontsize=10)
    fig.suptitle(
        "Empirical CDFs of downscaled wind speed per nominal year",
        fontsize=11,
    )
    plt.tight_layout()
    cdf_path = od / "compare_downscaled_cdfs.png"
    plt.savefig(cdf_path, dpi=150, bbox_inches="tight")
    plt.close()
    log.info(f"[bias_check] Saved {cdf_path}")

    log.info("[bias_check] done.")


# =============================================================================
# 5. cf_annual_maps
# =============================================================================

def cf_annual_maps(paths: dict, year_map: dict, scenarios: list):
    """
    Annual mean CF TIFs at 265 m per RCP/year.
    Masks to valid WindTopo pixels.
    """
    import xarray as xr
    from dask import compute as dask_compute

    cf_dir   = paths["wind_capacity_factor_dir"]
    hist_nc  = Path(paths["wind_historical_nc_dir"]) / "WindTopo_windspeed_100m_res5x.nc"
    od = out_dir("cf_annual_maps")

    for rcp in scenarios:
        nc_path = Path(cf_dir) / f"wind_power_{rcp}.nc"
        zarr_path = Path(cf_dir) / f"wind_power_{rcp}.zarr"

        if nc_path.exists():
            ds = xr.open_dataset(str(nc_path))
        elif zarr_path.exists():
            ds = xr.open_zarr(str(zarr_path))
        else:
            log.warning(f"[cf_maps] No CF file found for {rcp}, skipping.")
            continue

        cf_var = list(ds.data_vars)[0]
        log.info(f"[cf_maps] {rcp}: variable '{cf_var}', shape {ds[cf_var].shape}")

        rows = []
        for nominal_year, source_year in sorted(year_map[rcp].items()):
            da_year = ds[cf_var].sel(time=ds["time"].dt.year == source_year)
            if da_year.time.size == 0:
                log.warning(f"[cf_maps] {rcp} source year {source_year}: no data")
                continue

            da_masked = _apply_windtopo_mask(da_year, str(hist_nc))
            mean_map, = dask_compute(da_masked.mean("time", skipna=True))

            mean_all = mean_map.mean(("lat", "lon"), skipna=True).item()
            rows.append({"rcp": rcp, "nominal_year": nominal_year,
                         "source_year": source_year, "mean_cf": mean_all})
            log.info(
                f"[cf_maps] {rcp} nominal={nominal_year} "
                f"source={source_year}: mean CF={mean_all:.4f}"
            )

            tif = od / f"cf_annual_mean_{rcp}_{nominal_year}.tif"
            (
                mean_map
                .rename({"lat": "y", "lon": "x"})
                .rio.set_spatial_dims(x_dim="x", y_dim="y")
                .rio.write_crs(mean_map.rio.crs or TARGET_CRS)
                .rio.to_raster(tif, dtype=np.float32, compress="deflate")
            )
            log.info(f"Saved TIF: {tif}")

        pd.DataFrame(rows).to_csv(od / f"cf_annual_mean_summary_{rcp}.csv", index=False)
        ds.close()

    log.info("[cf_maps] done.")


# =============================================================================
# 6. cf_boxplots
# =============================================================================

def cf_boxplots(paths: dict, year_map: dict, scenarios: list):
    """
    PNG boxplots of grid-cell CF distribution per RCP/year.
    """
    import xarray as xr
    import matplotlib.pyplot as plt

    cf_dir  = paths["wind_capacity_factor_dir"]
    hist_nc = Path(paths["wind_historical_nc_dir"]) / "WindTopo_windspeed_100m_res5x.nc"
    od = out_dir("cf_boxplots")

    for rcp in scenarios:
        nc_path   = Path(cf_dir) / f"wind_power_{rcp}.nc"
        zarr_path = Path(cf_dir) / f"wind_power_{rcp}.zarr"
        if nc_path.exists():
            ds = xr.open_dataset(str(nc_path))
        elif zarr_path.exists():
            ds = xr.open_zarr(str(zarr_path))
        else:
            log.warning(f"[cf_boxplots] No CF file for {rcp}, skipping.")
            continue

        cf_var = list(ds.data_vars)[0]
        source_years = sorted(year_map[rcp].values())
        nominal_years_sorted = sorted(year_map[rcp].keys())

        percentiles = [0.05, 0.25, 0.5, 0.75, 0.95]
        q_per_year  = []

        for source_year in source_years:
            da_year = ds[cf_var].sel(time=ds["time"].dt.year == source_year)
            if da_year.time.size == 0:
                q_per_year.append(np.full(len(percentiles), np.nan))
                continue
            da_masked = _apply_windtopo_mask(da_year, str(hist_nc))
            q = (
                da_masked
                .quantile(percentiles, dim=["time", "lat", "lon"], skipna=True)
                .compute()
            )
            q_per_year.append(q.values)

        labels = [
            f"{ny}\n(src {sy})"
            for ny, sy in sorted(year_map[rcp].items())
        ]
        fig, ax = plt.subplots()
        ax.boxplot(
            [np.column_stack(q_per_year)[:, i] if not np.all(np.isnan(q_per_year[i])) else [0]
             for i in range(len(source_years))],
            labels=labels,
            whis=(5, 95),
            showfliers=False,
        )
        ax.set_xlabel("Nexus-E year  (source year)")
        ax.set_ylabel("Capacity factor (E-92/2350)")
        ax.set_title(f"Grid-cell CF distribution — {rcp}")
        plt.tight_layout()
        out_fig = od / f"cf_boxplot_{rcp}.png"
        plt.savefig(out_fig, dpi=300)
        plt.close()
        log.info(f"[cf_boxplots] Saved {out_fig}")
        ds.close()

    log.info("[cf_boxplots] done.")


# =============================================================================
# 7. cf_spatial_comparison
# =============================================================================

def cf_spatial_comparison(paths: dict):
    """
    SVG side-by-side map of mean-CF TIFs for rcp26 vs rcp85.
    """
    import rasterio
    from rasterio.transform import xy as rasterio_xy
    import matplotlib.pyplot as plt
    import matplotlib.colors as mcolors
    import matplotlib.patches as mpatches

    cf_tif_dir = paths["climate_cf_mean_tif_dir"]
    od = out_dir("cf_spatial_comparison")

    BINS = [0.12, 0.15, 0.20, 0.25, 0.30]
    try:
        import matplotlib.colormaps as _cmaps
        _viridis = _cmaps["viridis"]
    except ImportError:
        import matplotlib.cm as _cm
        _viridis = _cm.get_cmap("viridis")

    COLORS_MAP = [_viridis(v) for v in [0.1, 0.3, 0.55, 0.75, 0.95]]
    BELOW_COLOR  = "#aaaaaa"
    NO_DATA_COLOR = "#ffffff"

    def _read_raster(path):
        with rasterio.open(path) as src:
            data = src.read(1).astype(float)
            if src.nodata is not None:
                data[data == src.nodata] = np.nan
            transform = src.transform
            height, width = data.shape
            rows = np.arange(height)
            cols = np.arange(width)
            lons, _ = rasterio_xy(transform, np.zeros(len(cols), dtype=int), cols)
            _, lats = rasterio_xy(transform, rows, np.zeros(len(rows), dtype=int))
        return data, np.array(lons), np.array(lats)

    def _classify(data):
        cls = np.full(data.shape, np.nan)
        has = ~np.isnan(data)
        cls[has & (data < 0.12)] = 1
        for i, (lo, hi) in enumerate(zip(BINS[:-1], BINS[1:]), start=2):
            cls[has & (data >= lo) & (data < hi)] = i
        cls[has & (data >= 0.30)] = 6
        return cls

    color_list = [NO_DATA_COLOR, BELOW_COLOR] + COLORS_MAP
    cmap  = mcolors.ListedColormap(color_list)
    bounds = [-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5]
    norm  = mcolors.BoundaryNorm(bounds, cmap.N)

    legend_labels = [
        "No data", "< 0.12", "0.12–0.15",
        "0.15–0.20", "0.20–0.25", "0.25–0.30", "≥ 0.30",
    ]
    patches = [
        mpatches.Patch(facecolor=c, edgecolor="grey", linewidth=0.5, label=l)
        for c, l in zip(color_list, legend_labels)
    ]

    rcp_tifs = {}
    for rcp in ["rcp26", "rcp85"]:
        candidate = Path(cf_tif_dir) / f"{rcp}_mean_cf.tif"
        if not candidate.exists():
            # also try resampled variant
            candidate = Path(cf_tif_dir) / f"climate_cf_mean_{rcp}_resampled.tif"
        if not candidate.exists():
            log.warning(f"[cf_comparison] TIF for {rcp} not found in {cf_tif_dir}")
            return
        rcp_tifs[rcp] = candidate

    fig, axes = plt.subplots(1, 2, figsize=(14, 8))
    for ax, rcp in zip(axes, ["rcp26", "rcp85"]):
        data, lons, lats = _read_raster(str(rcp_tifs[rcp]))
        cls = _classify(data)
        extent = [lons.min(), lons.max(), lats.min(), lats.max()]
        ax.imshow(cls, origin="upper", extent=extent,
                  cmap=cmap, norm=norm, interpolation="nearest", aspect="equal")
        ax.set_title("RCP 2.6" if rcp == "rcp26" else "RCP 8.5", fontsize=13)
        ax.set_xlabel("Longitude"); ax.set_ylabel("Latitude")

    fig.legend(handles=patches, loc="lower center", ncol=4,
               frameon=False, fontsize=9, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("Climate Capacity Factor Mean", fontsize=14, y=1.01)
    plt.tight_layout()
    svg_path = od / "cf_spatial_comparison.svg"
    plt.savefig(svg_path, format="svg", bbox_inches="tight")
    plt.close()
    log.info(f"[cf_comparison] Saved {svg_path}")
    log.info("[cf_comparison] done.")


# =============================================================================
# 8. cf_dashboard
# =============================================================================

def cf_dashboard(paths: dict):
    """
    Interactive Dash app for CF mean rasters.  Blocks until stopped (Ctrl-C).
    """
    import rasterio
    from rasterio.transform import xy
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    import dash
    from dash import dcc, html, Input, Output, State

    cf_tif_dir = paths["climate_cf_mean_tif_dir"]

    raster_paths = {}
    for rcp in ["rcp26", "rcp85"]:
        candidate = Path(cf_tif_dir) / f"{rcp}_mean_cf.tif"
        if not candidate.exists():
            candidate = Path(cf_tif_dir) / f"climate_cf_mean_{rcp}_resampled.tif"
        if not candidate.exists():
            log.error(f"[cf_dashboard] TIF for {rcp} not found — cannot start dashboard.")
            return
        raster_paths[rcp] = candidate

    BINS_D = [0.12, 0.15, 0.20, 0.25, 0.30]
    LABELS_D = ["No data", "< 0.12", "0.12–0.15",
                "0.15–0.20", "0.20–0.25", "0.25–0.30", "≥ 0.30"]

    try:
        import matplotlib.colormaps as _cmaps
        _viridis = _cmaps["viridis"]
    except ImportError:
        import matplotlib.cm as _cm
        _viridis = _cm.get_cmap("viridis")

    def _to_hex(rgba):
        r, g, b, _ = (int(v * 255) for v in rgba)
        return f"#{r:02x}{g:02x}{b:02x}"

    COLORS_HEX_D = [
        "#ffffff", "#aaaaaa",
        _to_hex(_viridis(0.10)), _to_hex(_viridis(0.30)),
        _to_hex(_viridis(0.55)), _to_hex(_viridis(0.75)),
        _to_hex(_viridis(0.95)),
    ]
    N_CLS = len(COLORS_HEX_D)
    COLORSCALE_D = []
    for i, c in enumerate(COLORS_HEX_D):
        COLORSCALE_D.append([i / N_CLS, c])
        COLORSCALE_D.append([(i + 1) / N_CLS, c])

    def _classify_d(data):
        cls = np.full(data.shape, np.nan)
        has = ~np.isnan(data)
        cls[has & (data < 0.12)] = 1
        for i, (lo, hi) in enumerate(zip(BINS_D[:-1], BINS_D[1:]), start=2):
            cls[has & (data >= lo) & (data < hi)] = i
        cls[has & (data >= 0.30)] = 6
        return cls

    STEP = 3

    def _load_raster(path):
        with rasterio.open(path) as src:
            data = src.read(1).astype(float)
            if src.nodata is not None:
                data[data == src.nodata] = np.nan
            transform = src.transform
            height, width = data.shape
            cols = np.arange(0, width, STEP)
            rows = np.arange(0, height, STEP)
            lons, _ = xy(transform, np.zeros(len(cols), dtype=int), cols)
            _, lats = xy(transform, rows, np.zeros(len(rows), dtype=int))
        return data[::STEP, ::STEP], np.array(lons), np.array(lats)

    log.info("[cf_dashboard] Loading rasters …")
    DATA_D = {k: _load_raster(str(v)) for k, v in raster_paths.items()}
    CLS_D  = {k: _classify_d(arr) for k, (arr, _, _) in DATA_D.items()}
    log.info("[cf_dashboard] Rasters loaded.")

    def _make_trace(key, lons, lats):
        arr, _, _ = DATA_D[key]
        return go.Heatmap(
            z=CLS_D[key], x=lons, y=lats,
            zmin=0, zmax=N_CLS - 1,
            colorscale=COLORSCALE_D, showscale=False,
            customdata=arr,
            hovertemplate="Lon: %{x:.4f}<br>Lat: %{y:.4f}<br>CF: %{customdata:.4f}<extra></extra>",
            name=key,
        )

    def _legend_traces():
        return [
            go.Scatter(x=[None], y=[None], mode="markers",
                       marker=dict(size=12, color=c, symbol="square",
                                   line=dict(width=0.5, color="grey")),
                       name=l, showlegend=True)
            for l, c in zip(LABELS_D, COLORS_HEX_D)
        ]

    app = dash.Dash(__name__)
    app.title = "CF Mean Explorer"
    app.layout = html.Div([
        html.H2("Climate Capacity Factor Mean Explorer",
                style={"margin": "12px 0 4px 12px"}),
        html.Div([
            html.Label("Scenario:", style={"fontWeight": "bold", "marginRight": 8}),
            dcc.RadioItems(
                id="scenario",
                options=[
                    {"label": "RCP 2.6",     "value": "rcp26"},
                    {"label": "RCP 8.5",     "value": "rcp85"},
                    {"label": "Side by side","value": "both"},
                ],
                value="both", inline=True,
            ),
        ], style={"margin": "0 12px 8px 12px"}),
        dcc.Graph(id="map", style={"height": "80vh"},
                  config={"scrollZoom": True, "displayModeBar": True}),
        dcc.Store(id="zoom-store", data={}),
    ], style={"fontFamily": "sans-serif"})

    @app.callback(Output("zoom-store", "data"),
                  Input("map", "relayoutData"),
                  prevent_initial_call=True)
    def _store_zoom(relayout):
        if not relayout:
            return dash.no_update
        if any("autorange" in k for k in relayout):
            return {}
        xr_v = [None, None]; yr_v = [None, None]
        for k, v in relayout.items():
            if "xaxis" in k and "range[0]" in k: xr_v[0] = v
            elif "xaxis" in k and "range[1]" in k: xr_v[1] = v
            elif "yaxis" in k and "range[0]" in k: yr_v[0] = v
            elif "yaxis" in k and "range[1]" in k: yr_v[1] = v
        if xr_v[0] is not None and yr_v[0] is not None:
            return {"xrange": xr_v, "yrange": yr_v}
        return dash.no_update

    @app.callback(Output("map", "figure"),
                  Input("scenario", "value"),
                  State("zoom-store", "data"))
    def _update_figure(scenario, zoom):
        _, lons26, lats26 = DATA_D["rcp26"]
        _, lons85, lats85 = DATA_D["rcp85"]
        if scenario == "both":
            fig = make_subplots(
                rows=1, cols=2, subplot_titles=["RCP 2.6", "RCP 8.5"],
                shared_yaxes=True, horizontal_spacing=0.02,
            )
            fig.add_trace(_make_trace("rcp26", lons26, lats26), row=1, col=1)
            fig.add_trace(_make_trace("rcp85", lons85, lats85), row=1, col=2)
            for tr in _legend_traces():
                fig.add_trace(tr, row=1, col=1)
            fig.update_layout(legend=dict(orientation="h", y=-0.08, x=0.5, xanchor="center"))
        else:
            lons = lons26 if scenario == "rcp26" else lons85
            lats = lats26 if scenario == "rcp26" else lats85
            fig = go.Figure()
            fig.add_trace(_make_trace(scenario, lons, lats))
            for tr in _legend_traces():
                fig.add_trace(tr)
            fig.update_layout(
                title="RCP 2.6" if scenario == "rcp26" else "RCP 8.5",
                legend=dict(orientation="h", y=-0.08, x=0.5, xanchor="center"),
            )
        fig.update_layout(
            margin=dict(l=10, r=10, t=40, b=80),
            plot_bgcolor="white", paper_bgcolor="white",
            yaxis=dict(scaleanchor="x", scaleratio=1),
        )
        fig.update_xaxes(title_text="Longitude")
        fig.update_yaxes(title_text="Latitude")
        if zoom:
            if zoom.get("xrange"): fig.update_xaxes(range=zoom["xrange"])
            if zoom.get("yrange"): fig.update_yaxes(range=zoom["yrange"])
        return fig

    log.info("[cf_dashboard] Starting Dash server on http://127.0.0.1:8053")
    app.run(debug=False, port=8053)


# =============================================================================
# 9. turbine_annual_cf
# =============================================================================

def turbine_annual_cf(paths: dict, year_map: dict, scenarios: list,
                       performance: dict):
    """
    Excel per-turbine annual CF + annual energy for each RCP/Nexus-E year.
    """
    import xarray as xr
    import geopandas as gpd

    cf_dir   = paths["wind_capacity_factor_dir"]
    geo_dir  = paths["turbine_placement_geojson_dir"]
    node_id_col: str = paths.get("_node_id_col", "node_id")
    available_ram_gb: float = performance.get("available_ram_gb", 0)

    geojson_candidates = sorted(Path(geo_dir).glob("*.geojson"))
    if not geojson_candidates:
        log.error("[turbine_cf] No GeoJSON found — skipping.")
        return

    od = out_dir("turbine_annual_cf")

    for geojson in geojson_candidates:
        dataset_name = geojson.stem.replace("turbine_placement_", "")
        log.info(f"[turbine_cf] Processing {dataset_name} …")

        gdf = gpd.read_file(geojson)
        if gdf.crs.to_epsg() != 4326:
            gdf = gdf.to_crs("EPSG:4326")
        gdf["turbine_id"] = gdf.index
        records = []

        for rcp in scenarios:
            nc_path   = Path(cf_dir) / f"wind_power_{rcp}.nc"
            zarr_path = Path(cf_dir) / f"wind_power_{rcp}.zarr"
            if nc_path.exists():
                ds = xr.open_dataset(str(nc_path), chunks={})
            elif zarr_path.exists():
                ds = xr.open_zarr(str(zarr_path), chunks={})
            else:
                log.warning(f"[turbine_cf] No CF file for {rcp}, skipping.")
                continue

            cf_var = list(ds.data_vars)[0]
            da = ds[cf_var]

            kdtree, n_lons = _build_kdtree(da)
            cell_indices = _assign_cells(gdf, kdtree)

            source_years = sorted(set(year_map[rcp].values()))
            year_cache: dict = {}
            for sy in source_years:
                arr = _preload_year(da, sy, available_ram_gb, HOURS_PER_YEAR)
                year_cache[sy] = arr

            for nexus_year, source_year in sorted(year_map[rcp].items()):
                arr = year_cache[source_year]
                unique_cells, inverse = np.unique(cell_indices, return_inverse=True)
                u_rows = unique_cells // n_lons
                u_cols = unique_cells % n_lons
                unique_means = arr[:, u_rows, u_cols].mean(axis=0)
                cf_means = unique_means[inverse]

                log.info(
                    f"[turbine_cf] {rcp} nexus={nexus_year} src={source_year}: "
                    f"mean CF={cf_means.mean():.4f}"
                )

                for i, row in enumerate(gdf.itertuples()):
                    records.append({
                        "dataset":      dataset_name,
                        "turbine_id":   row.turbine_id,
                        "municipality": getattr(row, "municipality", ""),
                        "node_id":      getattr(row, node_id_col, ""),
                        "rcp":          rcp,
                        "year":         nexus_year,
                        "cf_mean":      float(cf_means[i]),
                    })
            ds.close()

        if not records:
            continue

        df_long = pd.DataFrame(records)

        df_pivot = df_long.pivot_table(
            index=["turbine_id", "municipality", "node_id", "year"],
            columns="rcp",
            values="cf_mean",
        ).reset_index()
        df_pivot.columns.name = None
        df_pivot = df_pivot.rename(columns={
            "rcp26": "rcp26_cf_mean",
            "rcp85": "rcp85_cf_mean",
        })
        df_pivot["diff_cf_mean"] = (
            (df_pivot["rcp85_cf_mean"] - df_pivot["rcp26_cf_mean"])
            / df_pivot["rcp85_cf_mean"]
        )
        df_pivot["E_ann_rcp26"] = df_pivot["rcp26_cf_mean"] * TURBINE_MW * HOURS_PER_YEAR
        df_pivot["E_ann_rcp85"] = df_pivot["rcp85_cf_mean"] * TURBINE_MW * HOURS_PER_YEAR
        df_pivot["E_ann_diff"]  = (
            (df_pivot["E_ann_rcp85"] - df_pivot["E_ann_rcp26"])
            / df_pivot["E_ann_rcp85"]
        )

        out_excel = od / f"turbine_annual_cf_{dataset_name}.xlsx"
        with pd.ExcelWriter(out_excel, engine="openpyxl") as writer:
            df_long.to_excel(writer, sheet_name="Sheet1", index=False)
            df_pivot.to_excel(writer, sheet_name="Sheet2", index=False)
        log.info(f"[turbine_cf] Saved {out_excel}")

    log.info("[turbine_cf] done.")


# =============================================================================
# 10. turbine_annual_wind
# =============================================================================

def turbine_annual_wind(paths: dict, year_map: dict, scenarios: list,
                         performance: dict):
    """
    Excel + PNG scatter/timeseries for per-turbine annual wind speed (all years).
    """
    import xarray as xr
    import geopandas as gpd
    import matplotlib.pyplot as plt

    wind_dir  = paths["climate_3h_11km_dir"]
    geo_dir   = paths["turbine_placement_geojson_dir"]
    hist_nc   = Path(paths["wind_historical_nc_dir"]) / "WindTopo_windspeed_100m_res5x.nc"
    node_id_col: str = paths.get("_node_id_col", "node_id")
    available_ram_gb: float = performance.get("available_ram_gb", 0)

    WIND_PATTERN = "wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_{rcp}.nc"
    STEPS_3H = 2920
    HIST_FILL = -9999.0
    EXTRA_YEAR = 2016

    geojson_candidates = sorted(Path(geo_dir).glob("*.geojson"))
    if not geojson_candidates:
        log.error("[turbine_wind] No GeoJSON found — skipping.")
        return

    pc_ws, pc_cf = _load_power_curve()
    od = out_dir("turbine_annual_wind")

    for geojson in geojson_candidates:
        dataset_name = geojson.stem.replace("turbine_placement_", "")
        log.info(f"[turbine_wind] Processing {dataset_name} …")

        gdf = gpd.read_file(geojson)
        if gdf.crs.to_epsg() != 4326:
            gdf = gdf.to_crs("EPSG:4326")
        gdf["turbine_id"] = gdf.index

        # all-years CF timeseries
        rcp_cf_all: dict = {}
        for rcp in scenarios:
            nc_file = Path(wind_dir) / WIND_PATTERN.format(rcp=rcp)
            if not nc_file.exists():
                log.warning(f"[turbine_wind] {nc_file} not found, skipping {rcp}")
                continue
            ds = xr.open_dataset(str(nc_file), chunks={"time": -1, "lat": -1, "lon": -1})
            da = ds[list(ds.data_vars)[0]]

            kdtree, n_lons = _build_kdtree(da)
            cell_indices = _assign_cells(gdf, kdtree)
            unique_cells, inverse = np.unique(cell_indices, return_inverse=True)
            u_rows = unique_cells // n_lons
            u_cols = unique_cells % n_lons

            available_years = sorted(set(da.time.dt.year.values.tolist()))
            log.info(
                f"[turbine_wind] {rcp}: {len(available_years)} years "
                f"({available_years[0]}–{available_years[-1]})"
            )

            rcp_cf_all[rcp] = {}
            for year in available_years:
                arr = _preload_year(da, year, available_ram_gb, STEPS_3H)
                profiles = arr[:, u_rows, u_cols]
                cf_profiles = np.interp(profiles, pc_ws, pc_cf, left=0.0, right=pc_cf[-1])
                unique_cf   = cf_profiles.mean(axis=0)
                turbine_cf  = unique_cf[inverse]
                rcp_cf_all[rcp][year] = float(turbine_cf.mean())

            ds.close()

        if len(rcp_cf_all) < 2:
            log.warning("[turbine_wind] Need both RCPs for comparison plots, skipping CSV/plots.")
            continue

        all_years = sorted(set(rcp_cf_all[scenarios[0]]) & set(rcp_cf_all[scenarios[1]]))
        df_all = pd.DataFrame({
            "year":          all_years,
            "rcp26_cf_mean": [rcp_cf_all["rcp26"][y] for y in all_years],
            "rcp85_cf_mean": [rcp_cf_all["rcp85"][y] for y in all_years],
        })
        df_all["diff_cf_mean"] = (
            (df_all["rcp85_cf_mean"] - df_all["rcp26_cf_mean"])
            / df_all["rcp85_cf_mean"]
        )
        csv_path = od / f"all_years_cf_{dataset_name}.csv"
        df_all.to_csv(csv_path, index=False, float_format="%.6f")
        log.info(f"[turbine_wind] Saved {csv_path}")

        # scatter plot
        fig, ax = plt.subplots(figsize=(8, 7))
        colors = [
            "#d73027" if r85 > r26 else "#4575b4"
            for r26, r85 in zip(df_all["rcp26_cf_mean"], df_all["rcp85_cf_mean"])
        ]
        ax.scatter(df_all["rcp26_cf_mean"], df_all["rcp85_cf_mean"], c=colors, s=60, zorder=3)
        for _, row in df_all.iterrows():
            ax.annotate(str(int(row["year"])),
                        (row["rcp26_cf_mean"], row["rcp85_cf_mean"]),
                        textcoords="offset points", xytext=(4, 4),
                        fontsize=7, color="0.3")
        all_vals = pd.concat([df_all["rcp26_cf_mean"], df_all["rcp85_cf_mean"]])
        lim_min = all_vals.min() * 0.97; lim_max = all_vals.max() * 1.03
        ax.plot([lim_min, lim_max], [lim_min, lim_max],
                color="0.5", linewidth=1, linestyle="--", zorder=1, label="y = x")
        ax.set_xlim(lim_min, lim_max); ax.set_ylim(lim_min, lim_max)
        ax.set_xlabel("RCP 2.6  annual mean CF  (power curve)")
        ax.set_ylabel("RCP 8.5  annual mean CF  (power curve)")
        ax.set_title("Annual mean CF — all available years\n"
                     "Red = RCP 8.5 higher  |  Blue = RCP 2.6 higher")
        ax.legend(fontsize=9); ax.grid(True, linewidth=0.4, alpha=0.5)
        plt.tight_layout()
        scatter_path = od / f"cf_scatter_{dataset_name}.png"
        plt.savefig(scatter_path, dpi=150)
        plt.close()
        log.info(f"[turbine_wind] Saved {scatter_path}")

        # timeseries plot
        roll = 5
        years = df_all["year"].values
        r26   = df_all["rcp26_cf_mean"].values
        r85   = df_all["rcp85_cf_mean"].values
        diff  = df_all["diff_cf_mean"].values
        roll26  = df_all["rcp26_cf_mean"].rolling(roll, center=True).mean().values
        roll85  = df_all["rcp85_cf_mean"].rolling(roll, center=True).mean().values
        rolldif = df_all["diff_cf_mean"].rolling(roll, center=True).mean().values

        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 8), sharex=True,
                                       gridspec_kw={"height_ratios": [2, 1]})
        ax1.plot(years, r26, color="#4575b4", linewidth=0.8, alpha=0.4)
        ax1.plot(years, r85, color="#d73027", linewidth=0.8, alpha=0.4)
        ax1.plot(years, roll26, color="#4575b4", linewidth=2.0, label=f"RCP 2.6  ({roll}-yr)")
        ax1.plot(years, roll85, color="#d73027", linewidth=2.0, label=f"RCP 8.5  ({roll}-yr)")
        ax1.set_ylabel("Annual mean CF  (power curve)")
        ax1.set_title("Annual mean CF — all available years")
        ax1.legend(fontsize=9); ax1.grid(True, linewidth=0.4, alpha=0.5)
        ax2.bar(years, diff * 100,
                color=["#d73027" if d > 0 else "#4575b4" for d in diff],
                alpha=0.5, width=0.8, label="Annual diff")
        ax2.plot(years, rolldif * 100, color="k", linewidth=2.0,
                 label=f"{roll}-yr rolling mean")
        ax2.axhline(0, color="k", linewidth=0.8, linestyle="--")
        ax2.set_ylabel("(RCP8.5 − RCP2.6) / RCP8.5  [%]")
        ax2.set_xlabel("Year")
        ax2.legend(fontsize=9); ax2.grid(True, linewidth=0.4, alpha=0.5)
        plt.tight_layout()
        ts_path = od / f"cf_timeseries_{dataset_name}.png"
        plt.savefig(ts_path, dpi=150)
        plt.close()
        log.info(f"[turbine_wind] Saved {ts_path}")

        # nexus-year Excel with wind-speed stats + historical
        records_excel = []

        for rcp in scenarios:
            nc_file = Path(wind_dir) / WIND_PATTERN.format(rcp=rcp)
            if not nc_file.exists():
                continue
            ds = xr.open_dataset(str(nc_file), chunks={"time": -1, "lat": -1, "lon": -1})
            da = ds[list(ds.data_vars)[0]]

            kdtree, n_lons = _build_kdtree(da)
            cell_indices = _assign_cells(gdf, kdtree)
            source_years = list(set(year_map[rcp].values()))
            if EXTRA_YEAR not in source_years:
                source_years.append(EXTRA_YEAR)

            year_cache: dict = {}
            for sy in source_years:
                try:
                    year_cache[sy] = _preload_year(da, sy, available_ram_gb, STEPS_3H)
                except ValueError as e:
                    log.warning(f"[turbine_wind] {rcp} year {sy}: {e}")

            for nexus_year, source_year in sorted(year_map[rcp].items()):
                arr = year_cache.get(source_year)
                if arr is None:
                    continue
                unique_cells, inverse = np.unique(cell_indices, return_inverse=True)
                u_rows = unique_cells // n_lons
                u_cols = unique_cells % n_lons
                profiles = arr[:, u_rows, u_cols]
                unique_ws  = profiles.mean(axis=0)
                unique_ws3 = (profiles ** 3).mean(axis=0)
                cf_profiles = np.interp(profiles, pc_ws, pc_cf, left=0.0, right=pc_cf[-1])
                unique_cf   = cf_profiles.mean(axis=0)
                ws_all  = unique_ws[inverse]
                ws3_all = unique_ws3[inverse]
                cf_all  = unique_cf[inverse]

                for i, row in enumerate(gdf.itertuples()):
                    records_excel.append({
                        "source": "rcp_3h_11km", "mask": dataset_name,
                        "turbine_id":   row.turbine_id,
                        "municipality": getattr(row, "municipality", ""),
                        "node_id":      getattr(row, node_id_col, ""),
                        "rcp": rcp, "year": nexus_year,
                        "wind_speed":       float(ws_all[i]),
                        "wind_speed_cubed": float(ws3_all[i]),
                        "cf_pc":            float(cf_all[i]),
                    })
            ds.close()

        # historical 2016
        if hist_nc.exists():
            ds_h = xr.open_dataset(str(hist_nc), chunks={"time": 720, "lat": -1, "lon": -1})
            da_h = ds_h["historical_wind_speed"]
            kdtree_h, n_lons_h = _build_kdtree(da_h)
            cell_idx_h = _assign_cells(gdf, kdtree_h)
            unique_cells_h, inverse_h = np.unique(cell_idx_h, return_inverse=True)
            u_rows_h = unique_cells_h // n_lons_h
            u_cols_h = unique_cells_h % n_lons_h

            row_idx = xr.DataArray(u_rows_h, dims="cell")
            col_idx = xr.DataArray(u_cols_h, dims="cell")
            da_h_yr = da_h.sel(time=da_h.time.dt.year == EXTRA_YEAR)
            prof_h  = da_h_yr.isel(lat=row_idx, lon=col_idx).compute().values.astype(float)
            prof_h[prof_h == HIST_FILL] = np.nan

            t_h = pd.DatetimeIndex(da_h_yr.time.values)
            prof_h = prof_h[~((t_h.month == 2) & (t_h.day == 29))]

            unique_ws_h  = np.nanmean(prof_h, axis=0)
            unique_ws3_h = np.nanmean(prof_h ** 3, axis=0)
            cf_h_prof    = np.interp(prof_h, pc_ws, pc_cf, left=0.0, right=pc_cf[-1])
            unique_cf_h  = cf_h_prof.mean(axis=0)

            for i, row in enumerate(gdf.itertuples()):
                records_excel.append({
                    "source": "historic_1h_250m", "mask": dataset_name,
                    "turbine_id":   row.turbine_id,
                    "municipality": getattr(row, "municipality", ""),
                    "node_id":      getattr(row, node_id_col, ""),
                    "rcp": "historic", "year": EXTRA_YEAR,
                    "wind_speed":       float(unique_ws_h[inverse_h][i]),
                    "wind_speed_cubed": float(unique_ws3_h[inverse_h][i]),
                    "cf_pc":            float(unique_cf_h[inverse_h][i]),
                })
            ds_h.close()

        if records_excel:
            df_long_e = pd.DataFrame(records_excel)
            df_rcp = df_long_e[df_long_e["rcp"] != "historic"].pivot_table(
                index=["turbine_id", "municipality", "node_id", "year"],
                columns="rcp",
                values=["wind_speed", "wind_speed_cubed", "cf_pc"],
            )
            df_rcp.columns = [f"{rcp}_{var}" for var, rcp in df_rcp.columns]
            df_rcp = df_rcp.reset_index(); df_rcp.columns.name = None

            df_hist_e = (
                df_long_e[df_long_e["rcp"] == "historic"]
                [["turbine_id", "municipality", "node_id", "year",
                  "wind_speed", "wind_speed_cubed", "cf_pc"]]
                .rename(columns={
                    "wind_speed":       "historic_wind_speed",
                    "wind_speed_cubed": "historic_wind_speed_cubed",
                    "cf_pc":            "historic_cf_pc",
                })
            )
            df_piv_e = df_rcp.merge(
                df_hist_e, on=["turbine_id", "municipality", "node_id", "year"], how="left"
            )
            for var in ["wind_speed", "wind_speed_cubed", "cf_pc"]:
                r26 = f"rcp26_{var}"; r85 = f"rcp85_{var}"; h = f"historic_{var}"
                df_piv_e[f"diff_{var}"] = (df_piv_e[r85] - df_piv_e[r26]) / df_piv_e[r85]
                h_col = df_piv_e[h] if h in df_piv_e.columns else np.nan
                df_piv_e[f"diff_rcp26_vs_historic_{var}"] = (
                    (df_piv_e[r26] - h_col) / df_piv_e[r26]
                )
                df_piv_e[f"diff_rcp85_vs_historic_{var}"] = (
                    (df_piv_e[r85] - h_col) / df_piv_e[r85]
                )

            out_excel_e = od / f"turbine_annual_wind_{dataset_name}.xlsx"
            with pd.ExcelWriter(out_excel_e, engine="openpyxl") as writer:
                df_long_e.to_excel(writer, sheet_name="Sheet1", index=False)
                df_piv_e.to_excel(writer, sheet_name="Sheet2", index=False)
            log.info(f"[turbine_wind] Saved {out_excel_e}")

    log.info("[turbine_wind] done.")


# =============================================================================
# Entry point
# =============================================================================

def main():
    pipeline_cfg, analysis_cfg = load_configs()

    run  = analysis_cfg.get("run", {})
    proc = analysis_cfg.get("processing", {})
    scenarios    = proc.get("scenarios", ["rcp26", "rcp85"])
    year_map_raw = build_year_map(analysis_cfg)

    paths = dict(pipeline_cfg.get("paths", {}))
    perf  = pipeline_cfg.get("performance", {})
    paths["_performance"] = perf
    paths["_node_id_col"] = f"node_{pipeline_cfg.get('processing', {}).get('strgrid')}"

    log.info("run_analysis.py starting …")
    log.info(f"Scenarios: {scenarios}")
    log.info(f"Year map: {year_map_raw}")
    log.info(f"Active analyses: {[k for k, v in run.items() if v]}")

    if run.get("coarse_wind_annual_maps"):
        coarse_wind_annual_maps(paths, year_map_raw, scenarios)

    if run.get("historical_wind_maps"):
        historical_wind_maps(paths)

    if run.get("downscaled_wind_maps"):
        downscaled_wind_maps(paths, year_map_raw, scenarios)

    if run.get("downscaling_bias_check"):
        downscaling_bias_check(paths, year_map_raw)

    if run.get("cf_annual_maps"):
        cf_annual_maps(paths, year_map_raw, scenarios)

    if run.get("cf_boxplots"):
        cf_boxplots(paths, year_map_raw, scenarios)

    if run.get("cf_spatial_comparison"):
        cf_spatial_comparison(paths)

    if run.get("turbine_annual_cf"):
        turbine_annual_cf(paths, year_map_raw, scenarios, perf)

    if run.get("turbine_annual_wind"):
        turbine_annual_wind(paths, year_map_raw, scenarios, perf)

    if run.get("cf_dashboard"):
        cf_dashboard(paths)

    log.info("run_analysis.py finished.")


if __name__ == "__main__":
    main()
