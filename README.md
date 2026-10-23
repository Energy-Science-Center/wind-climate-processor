# s2z_climate_to_nexus

Converts coarse-grid climate model wind speeds into Nexus-E-ready `gens.csv` and `profiles.csv` files.
The full pipeline runs in six sequential stages (plus an optional validation stage), all driven by a **single entry point**: `run_pipeline.py` with one playlist TOML.
A full production run (2 RCPs, 3 years, 4 masks) takes roughly 12 hours on server hardware.
Stages 1 and 4 require over 75 GB of RAM at peak. It is recommended to run on a server, not a laptop.
**Input climate and historical wind data must be in place before running — see [Setup](#1-setup--prerequisites).**

---

## 1. Setup & Prerequisites

**Python 3.11** is required. Create a virtual environment and install dependencies:

```bash
python -m venv .venv
.venv\Scripts\activate          # Windows
# or: source .venv/bin/activate  # Linux / macOS
pip install -r requirements.txt
pip install -r requirements-dev.txt   # only for the tests
```

**The following input data must be available before running.** Files can be stored anywhere — configure the paths in `modules_playlist/run_pipeline.toml`:

| Data | Playlist key | Filename requirement |
|---|---|---|
| Climate wind speed NetCDFs | `[paths] climate_3h_11km_dir` | `wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_{rcp}.nc` |
| WindTopo historical GeoTIFFs | `[paths] wind_historical_tif_dir` | any `.tif` with `_YYYYMMDDHH_YYYYMMDDHH_` timestamps in the name |
| WindTopo mask (extent of Switzerland) | `[paths] windtopo_mask` | one of the WindTopo GeoTIFFs |
| Placement masks | `[paths] placement_masks_dir` | any `.tif` / `.tiff` in EPSG:4326 |
| Strategic grid | `[paths] strgrid_dir` | `strgird{year}/nodeCodes_strgrid{year}.xlsx` and `strgird{year}/strgird{year}_shp/*.shp` (folder names spelt `strgird`) |
| Nexus-E generator template | `[paths] gens_template` | any `.csv` (semicolon-delimited) |
| Municipality shapefile | `[paths] municipalities_shp` | any `.shp` |
| Wind cost data | `[costs] data_dir` | `investment_costs.csv`, `annualization_parameters.csv`, `FOM_costs.csv`, `currency_conversion.csv` of nexus-e-framework (`update_inv_costs/cost_data`, as on `master`) |

The turbine power curves are part of this repository (`climate_to_nexus/power_curve_data/`), so runs need no internet access.

---

## 2. Quick Start & Configuration

All pipeline configuration lives in a single file: `modules_playlist/run_pipeline.toml`.
Edit that file, then run from the repo root:

```bash
python run_pipeline.py
# or with another playlist:
python run_pipeline.py --config modules_playlist/run_pipeline_small.toml
```

The playlist is checked before any stage runs: a missing, unknown or misspelt key stops the run with a message that lists the allowed keys. The run stops at the first stage that fails and exits with code 1.

---

### `[run]` — stage toggles
The time requirements are for running 2 RCPs, 3 years and 4 masks.

```toml
[run]
observations           = false   # Stage 0: WindTopo TIFs -> WindTopo_windspeed_100m_res5x.nc (once)
downscaling            = false   # Stage 1: pooled QDM -> wind_speed_100m_downscaled_{rcp}_{climate_year}.nc (~1 h 46 min)
downscaling_validation = false   # Stage 1.1 (optional): diagnostics -> downscaling_validation_dir
capacity_factors       = false   # Stage 2: power curve -> temp/capacity_factor_{rcp}_{climate_year}.nc (~5 h 52 min)
turbine_placement      = false   # Stage 3: placement -> combined/turbine_placement_{mask}.geojson (~3 h 30 min)
node_aggregation       = false   # Stage 4: node aggregation -> node_profiles_{mask}_{rcp}.nc (~30-45 min)
nexuse_export          = true    # Stage 5: Nexus-E export -> {mask}_{rcp}/profiles.csv + gens.csv (~12 min)
```

---

### `[processing]` — shared parameters

```toml
[processing]
rcps         = ["rcp26", "rcp85"]  # RCP scenarios to run: rcp26 | rcp85
turbine_type = "E-92/2350"         # power curve: E-82/2300 | E-92/2350 | E-141/4200 | V90/2000 | V112/3300
strgrid      = "strgrid2040"       # node grid: strgrid2017 | strgrid2040
turbine_capacity_mw      = 2.35   # rated power of one turbine of turbine_type (MW)
placement_cf_threshold   = 0.12   # Stage 3: minimum mean CF of a turbine site
placement_min_distance_m = 500    # Stage 3: minimum distance between two turbines (m)

# placement_masks = ["CH3Div_pa_target_adjusted__WindStrict_Szenario3"]   # optional: only these masks
single_mask     = false            # true = only the first mask (alphabetical) in all stages

windtopo_full_year = true          # false = first TIF only (~6 h), for a quick spatial check
recompute_cached_files = false     # true: recompute files that stages reuse when they exist

reference_years    = [2016, 2035]  # pooled_percentile_qdm: model reference years, taken from each RCP's own file
n_percentiles      = 99            # pooled_percentile_qdm: percentile levels between 1 % and 99 %
```

`turbine_capacity_mw` must equal the nominal power of `turbine_type` (2.35 MW for the E-92/2350); the run stops otherwise.

---

### `[paths]` — data locations

All paths can be adjusted. The four machine-specific entries must be set before first run; all others default to subdirectories inside `data/`. Keep outputs of different methods or dates in their own subfolders, so no run overwrites another.

```toml
[paths]
# --- external repos (machine-specific) ---
strgrid_dir           = "/path/to/strgrid"
placement_masks_dir   = "/path/to/combined_mask/2026-09-02"
gens_template         = "/path/to/gensTemplate.csv"
municipalities_shp    = "/path/to/municipality_shp.shp"
# --- inputs ---
climate_3h_11km_dir     = "data/1_inputs/climate_wind/wind_speed_3h_11km"
wind_historical_tif_dir = "data/1_inputs/climate_wind/historical_1h_265m_tif"
windtopo_mask           = "data/1_inputs/climate_wind/historical_1h_265m_tif/CH_OREES_mask_2016_1h_quarterPx_2016010100_2016010105_vel_resX5_wt_100.tif"

# --- intermediates ---
wind_historical_nc_dir           = "data/1_inputs/climate_wind/historical_1h_265m"
downscaling_validation_dir       = "data/2_intermediate_files/wind/downscaling_validation"
wind_downscaled_dir              = "data/1_inputs/climate_wind/downscaled_data/pooled-percentile-qdm"
wind_capacity_factor_dir         = "data/1_inputs/climate_wind/capacity_factor_1h_250m/pooled-percentile-qdm"
capacity_factor_mean_tif_dir     = "data/2_intermediate_files/wind/climate_cf_mean/pooled-percentile-qdm"
turbine_placement_validation_dir = "data/2_intermediate_files/wind/turbine_placement/validation/2026-09-23"
node_nc_validation_dir           = "data/2_intermediate_files/wind/node_nc_validation"

# --- outputs ---
turbine_placement_geojson_dir = "data/3_final_files/wind/turbine_placement/geojson/2026-09-23"
node_nc_dir                   = "data/3_final_files/wind/wind_node_nc/2026-09-23"
nexuse_csv_dir                = "data/3_final_files/nexuse/wind/2026-09-23"
analysis_output_dir           = "data/4_plots"
```

Stages 4 and 5 add the `strgrid` as a last folder level (`node_nc_dir/strgrid2040/...`), so runs on different grids never overwrite each other.

---

### `[performance]` — Dask tuning

```toml
[performance]
dask_threads            = 36   # threads of the Dask computations in Stages 2 and 4
```

---

### `[year_map]` — year alignment

Maps each Nexus-E year to the climate model year used for it. The climate years are the "average years" for European costs from ZenGarden runs; the same years are used for all sectors (hydro, solar, cooling, Switzerland and Europe), so all of them share one weather year. They are not chosen from the wind data.

```toml
[year_map.rcp26]
"2030" = 2030
"2040" = 2039
"2050" = 2052

[year_map.rcp85]
"2030" = 2032
"2040" = 2039
"2050" = 2051
```

---

### `[costs]` — cost scenario

```toml
[costs]
data_dir      = "/path/to/nexus-e-framework/nexus_e/core_modules/update_inv_costs/cost_data"
cost_scenario = "Reference"    # Low | Reference | High
```

Selects which cost column is used for the annualised investment and fixed O&M costs in `gens.csv`. Missing or ambiguous cost data stops the run (no default WACC, lifetime or FOM is used).

---

## 3. Pipeline

```
Stage 0  observations              Historical TIFs (6-hourly, ~265 m)
                                         ↓ concatenate + reproject
                                   WindTopo_windspeed_100m_res5x.nc
                                   WindTopo_windspeed_100m_res5x_mean.tif  (QC only)

Stage 1  downscaling               Climate NetCDF (3-hourly, 11 km)
                                   + WindTopo NC (Stage 0 output)
                                         ↓ hourly interpolation + pooled percentile QDM
                                   wind_speed_100m_downscaled_{rcp}_{climate_year}.nc

Stage 2  capacity_factors          Downscaled NetCDFs
                                         ↓ turbine power curve (E-92/2350)
                                   temp/capacity_factor_{rcp}_{climate_year}.nc (hourly CF, ~265 m grid)

Stage 3  turbine_placement         Placement masks + mean CF TIFs (averaged over the RCPs)
                                         ↓ greedy placement (CF threshold + distance)
                                   combined/turbine_placement_{mask}.geojson

Stage 4  node_aggregation          GeoJSONs + hourly CF
                                         ↓ aggregate by (node, CF bin)
                                   node_profiles_{mask}_{rcp}.nc

Stage 5  nexuse_export             Node NetCDFs
                                         ↓ annualise costs, format for the Nexus-E database
                                   {mask}_{rcp}/profiles.csv + gens.csv
```

Each stage is one module of the `climate_to_nexus` package; `[run]` uses the same names.

---

## 4. Data Structure

```
data/
  1_inputs/climate_wind/
    wind_speed_3h_11km/
      wind100m_CNRM-ALADIN63_.._{rcp}.nc          ← raw climate input
    historical_1h_265m_tif/
      CH_OREES_mask_2016_1h_quarterPx_*.tif        ← WindTopo source TIFs (Stage 0 input)
    historical_1h_265m/
      WindTopo_windspeed_100m_res5x.nc             ← Stage 0 output (observations)
      WindTopo_windspeed_100m_res5x_mean.tif       ← Stage 0 output (QC only)
      wind_simp_1h_{rcp}.nc                        ← Stage 1 intermediate (hourly climate years)
    downscaled_data/{method}/
      wind_speed_100m_downscaled_{rcp}_{climate_year}.nc   ← Stage 1 output
    capacity_factor_1h_250m/{method}/temp/
      capacity_factor_{rcp}_{climate_year}.nc      ← Stage 2 output (can be deleted after a run)

  2_intermediate_files/wind/
    downscaling_validation/
      wind_means_diagnostic_{rcp}_{climate_year}.nc        ← Stage 1.1 (optional)
      wind_speed_100m_downscaled_{rcp}_{climate_year}_annual_mean*.tif
      wind_speed_100m_downscaled_{rcp}_{climate_year}_annual_mean_stats.csv
      wind_speed_100m_downscaled_{rcp}_{climate_year}_annual_mean_distribution.png
    climate_cf_mean/{method}/
      capacity_factor_mean_{rcp}.tif               ← Stage 3 (cached)
      capacity_factor_mean_{rcp}_mask_grid.tif     ← Stage 3 (cached)
      capacity_factor_mean_combined_mask_grid.tif  ← Stage 3 (cached)
    turbine_placement/validation/{date}/combined/
      validation_all_masks_{date}.xlsx             ← Stage 3 summary
    node_nc_validation/{strgrid}/
      summary_all_datasets_{date}.xlsx             ← Stage 4 summary

  3_final_files/
    wind/
      turbine_placement/geojson/{date}/combined/
        turbine_placement_{mask}.geojson           ← Stage 3 output
      wind_node_nc/{date}/{strgrid}/
        node_profiles_{mask}_{rcp}.nc              ← Stage 4 output
        node_profiles_{mask}_{rcp}.csv             ← Stage 4 output (same data as CSV)
    nexuse/wind/{date}/{strgrid}/
      {mask}_{rcp}/
        profiles.csv                               ← Stage 5 output
        gens.csv                                   ← Stage 5 output
```

| File | Stage | Description |
|---|---|---|
| `wind100m_CNRM-ALADIN63_.._{rcp}.nc` | input | Raw CNRM-ALADIN63 climate wind speed at 100 m, 3-hourly, ~11 km grid; variable `wind100m` |
| `CH_OREES_mask_2016_1h_quarterPx_*.tif` | input | WindTopo source GeoTIFFs, 6 hourly bands per file, ~265 m resolution; filenames encode start/end timestamps |
| `WindTopo_windspeed_100m_res5x.nc` | 0 → 1 | Full-year historical wind speed (`wind_speed_100m`, m/s) concatenated from the TIFs; the observational reference of Stage 1 |
| `WindTopo_windspeed_100m_res5x_mean.tif` | 0 | Temporal mean of the above; written for spatial QC only, not used downstream |
| `wind_simp_1h_{rcp}.nc` | 1 intermediate | Climate model target years interpolated to hourly (`wind_speed_100m`); simp = simulated projection years |
| `wind_speed_100m_downscaled_{rcp}_{climate_year}.nc` | 1 → 2 | Bias-corrected hourly wind speed at 100 m (`wind_speed_100m`), one file per RCP × climate year |
| `capacity_factor_{rcp}_{climate_year}.nc` | 2 → 3, 4 | Hourly capacity factors (0–1, `capacity_factor`, turbine type in the attribute `turbine_type`) for every ~265 m grid cell |
| `capacity_factor_mean_{rcp}.tif` | 3 cached | Temporal mean CF over the climate years of one RCP; also used by Stage 4 for the CF bins |
| `capacity_factor_mean_combined_mask_grid.tif` | 3 cached | Mean CF averaged over the RCPs, on the grid of the placement masks; the turbines are placed on it |
| `turbine_placement_{mask}.geojson` | 3 → 4 | Turbine locations with mean CF, municipality and, after Stage 4, the node per strgrid (`node_{strgrid}`) |
| `wind_means_diagnostic_{rcp}_{climate_year}.nc` | 1.1 optional | Per-pixel temporal means of simulated / bias-corrected / observed wind for QC |
| `..._annual_mean*.tif` | 1.1 optional | Annual mean rasters at ~265 m for visual QC |
| `..._annual_mean_stats.csv` | 1.1 optional | Summary statistics (min, max, mean, std) of the annual mean raster |
| `..._annual_mean_distribution.png` | 1.1 optional | Wind speed distribution histogram |
| `validation_all_masks_{date}.xlsx` | 3 | Placement summary per mask and municipality: turbine count, capacity, mean CF |
| `node_profiles_{mask}_{rcp}.nc` | 4 → 5 | Node-level profiles; dims `node × year × time × bin`; vars `N`, `P` (MW), `CF_mean`, `E_ann` (GWh), `hourly_profile` |
| `summary_all_datasets_{date}.xlsx` | 4 | Node aggregation summary across all node files |
| `profiles.csv` | 5 | Hourly profiles in MWh (CF × installed capacity), one row per (node, bin, Nexus-E year), 8760 h |
| `gens.csv` | 5 | Generator table in the Nexus-E database format: installed capacity, annualised costs, node metadata |

Files that a stage reuses when they exist (the WindTopo NetCDF, the capacity factor files and the mean CF TIFs) record the settings they were made with and are reused only if these match; otherwise the run stops. Set `recompute_cached_files = true` to recompute them.

---

## 5. Stage Details

### Stage 0 — WindTopo pre-processing (`climate_to_nexus/observations.py`)

Reads the raw WindTopo GeoTIFF files (6-hourly bands, ~265 m resolution), concatenates them into a single full-year dataset, reprojects to EPSG:4326, and writes `WindTopo_windspeed_100m_res5x.nc`, the observational reference of Stage 1. A temporal mean GeoTIFF is also written for spatial QC. Must be run once before first use of Stage 1; skipped on later runs if the NetCDF exists.

| Step | Function | Notes |
|------|----------|-------|
| A | `_read_one_tif()` | reads each 6-band TIF, reprojects to EPSG:4326, assigns hourly timestamps |
| B | `tifs_to_nc()` | concatenates all TIFs into a single NC along the time dimension |
| C | `nc_mean_to_tif()` | computes temporal mean over all hours and saves as a QC GeoTIFF |

---

### Stage 1 — Bias correction (`climate_to_nexus/downscaling.py`)

Takes 3-hourly climate model wind speeds at 100 m on a coarse grid (~11 km) and corrects them to the statistical distribution of the high-resolution WindTopo observations with **pooled percentile quantile delta mapping**. The reference of the model (simh) is the pooled years `reference_years` of the same RCP, so the correction does not depend on one random model year; the target year keeps its own hourly sequence and anomaly.

| Step | Function | Notes |
|------|----------|-------|
| A | `get_simulated_wind_data()` | loads the 3-hourly climate data of the climate years; raises if a year is missing in the file |
| B | `interpolate_to_hourly()` | cubic spline to hourly; negative overshoots are set to 0; writes `wind_simp_1h_{rcp}.nc` |
| C | `build_pooled_simh()` | hourly model reference pooled over `reference_years` (years missing in the file, e.g. 2017, are skipped) |
| D | `apply_pooled_percentile_qdm()` | correction per pixel with 99 percentile levels and constant tails; one climate year at a time to limit RAM |

The methods compared before choosing this one (delta method, cmethods QDM, signal-preserving QDM, coarse-cell scaling) are in `experiments/downscaling_methods.py`; `experiments/compare_downscaling_region.py` compares them on a test region (`[test_region]`).

---

### Stage 1.1 Validation — Downscaling diagnostics (`climate_to_nexus/downscaling_validation.py`)

Optional stage that evaluates the bias correction. It computes temporal means of the simulated, corrected and observed wind fields and writes them, together with annual mean rasters at ~265 m, summary statistics and a wind speed histogram, to `downscaling_validation_dir`. Toggle with `downscaling_validation = true`.

| Step | Function | Notes |
|------|----------|-------|
| A | `_save_means_diagnostic()` | temporal means of simp / bias-corrected / obs as a NetCDF for per-pixel comparison |
| B | `_save_annual_mean_diagnostics()` | annual mean TIF, resampled TIF, summary stats CSV and wind speed histogram |

---

### Stage 2 — Capacity factors (`climate_to_nexus/capacity_factors.py`)

Reads the bias-corrected wind speed NetCDFs and applies a **turbine power curve** to produce hourly capacity factor profiles (0–1) for every grid cell at ~265 m resolution. One file per RCP and climate year goes to `wind_capacity_factor_dir/temp/`; Stages 3 and 4 read the years together.

| Function | Purpose |
|----------|---------|
| `compute_smooth_power_curve(turbine_type)` | reads the stored manufacturer curve, normalises to 0–1, smooths with turbulence intensity (σ = 0.1246, Knorr 2016) |
| `compute_wind_power(wind_speed, power_curve, ...)` | maps wind speed to CF by table lookup with Dask `map_blocks`; 0 below cut-in and above cut-out |
| `read_capacity_factors(config, rcp)` | opens the climate years of one RCP together; raises if a year is missing or the files are for another turbine type |

---

### Stage 3 — Turbine placement (`climate_to_nexus/turbine_placement.py`)

Places turbines once per mask on the mean capacity factor averaged over the RCPs, so all scenarios share the same turbine locations. The mean CF TIF per RCP is computed from the hourly CF (cached), resampled to the mask resolution and averaged over the RCPs. Placement uses a greedy algorithm per mask:

1. Candidate pixels = mask value 1, intersected with the WindTopo valid extent.
2. Discard pixels below `placement_cf_threshold`.
3. Sort remaining pixels by CF descending.
4. Accept a turbine only if it is at least `placement_min_distance_m` from all already placed turbines (distances in EPSG:2056).

| Step | Function | Notes |
|------|----------|-------|
| A | `_get_or_prepare_climate_cf_tif()` | temporal mean CF of one RCP as GeoTIFF; reused if it exists with the same settings |
| B | `_get_or_prepare_resampled_cf_tif()` | resamples the mean CF TIF to the placement mask resolution |
| C | `_process_combined_placement()` | averages the RCPs into `capacity_factor_mean_combined_mask_grid.tif` and places on it |
| D | `_load_windtopo_data_mask()` | WindTopo mask TIF to exclude pixels without observational data |
| E | `_extract_valid_cells()` | applies the land-use mask and the CF threshold |
| F | `_place_turbines_greedy()` | greedy placement; placed turbines are kept per cell of side `placement_min_distance_m` |
| G | `_validate_placement()` | joins turbines to municipalities and computes summary statistics |
| H | `_save_geojson()` | writes the accepted turbines to GeoJSON |

---

### Stage 4 — Node aggregation (`climate_to_nexus/node_aggregation.py`)

Aggregates the placed turbines into one node NetCDF per mask and RCP, with all Nexus-E years. Each turbine is matched to the nearest CF grid cell (KDTree) and its hourly profile of each climate year is extracted. Turbines are then grouped by `(node, CF bin)`; the CF bin comes from the turbine's mean CF of that RCP, with the edges `[0, 0.15, 0.2, 0.25, 0.3, 1]` (`cat5`–`cat1`, a value on an edge belongs to the lower bin, as in nexus-e). Within each group, hourly profiles are averaged and the installed capacity (MW) is summed.

| Step | Function | Notes |
|------|----------|-------|
| A | `_load_cf_aligned()` | loads the hourly CF of one RCP and crops it to the Switzerland bounding box |
| B | `_load_turbine_placements()` | loads the GeoJSON; assigns node IDs via the Voronoi polygons of the strgrid if the column `node_{strgrid}` is missing and writes it back |
| C | `_assign_cf_cells()` | KDTree nearest-cell lookup; the mean CF TIF and the CF NetCDF must be on the same grid (checked) |
| D | `_assign_cf_bins()` | CF bin label (cat1–cat5) from each turbine's mean CF |
| E | `_extract_year_profiles()` | 8760-hour profiles per turbine; raises if a turbine has no CF data |
| F | `_aggregate_by_node_cf_bin()` | groups by (node, bin), averages the profiles, sums the capacity; raises if a turbine has no node or bin |
| G | `_write_node_profiles_netcdf()` | writes all years into `node_profiles_{mask}_{rcp}.nc` (dims `node × year × time × bin`) |

---

### Stage 5 — Nexus-E export (`climate_to_nexus/nexuse_export.py`)

Converts the node NetCDFs into the two CSV files of the Nexus-E database. `profiles.csv` contains one row per `(node, bin)` with capacity and Nexus-E year, with hourly profiles in MWh; names follow `CH_RES_Wind_Cd1_cat{n}_{node}` (`Cd1` marks a candidate unit for the uploader). `gens.csv` contains one row per generator per Nexus-E year with database column names; node codes come from `nodeCodes_{strgrid}.xlsx` and annualised investment and fixed O&M costs from the cost data, using WACC and technology lifetime.

| Step | Function | Notes |
|------|----------|-------|
| A | `_read_cost_data()` | loads investment costs, annualisation parameters, fixed O&M and currency conversion |
| B | `_calculate_annualized_costs()` | annualises the investment cost with WACC and lifetime; raises on missing parameters |
| C | `build_node_info_lookup()` | node-code lookup from `nodeCodes_{strgrid}.xlsx` |
| D | `generate_new_profiles_from_nc()` | one profile per (node, bin) with P > 0, scaled to MWh; raises on missing values |
| E | `generate_new_gens_rows()` | one generator row per profile with cost data and node metadata |
| F | `apply_db_format_gens()` | database column names and order (`climate_to_nexus/column_map.py`) |

---

## 6. Data Sources

| Data | Source |
|------|--------|
| Climate wind speed | CNRM-ALADIN63 / CNRM-CERFACS-CNRM-CM5, variable `wind100m`, 3-hourly |
| Historical wind observations | WIND-TOPO — [Dujardin et al. 2021](https://doi.org/10.1016/j.apenergy.2021.117303), [GitHub](https://github.com/duduclx/wind-topo) |
| Turbine power curves | OpenEnergy database turbine library via windpowerlib 0.2.2, copied on 2026-10-23 |
| Biodiversity / landscape masks | Speed2Zero project |
| Municipality shapefile | Swiss Federal Office |
| Strategic grid (strgrid) | Nexus-E framework (`nexus-e-framework` repo) |
| Cost data | Nexus-E framework (`update_inv_costs/cost_data`) |

---

## 7. Analysis & Plots (`run_analysis.py`)

A separate entry point for analyses and QC plots of the pipeline outputs. It reads paths, RCPs, `year_map` and the turbine from the pipeline playlist; `modules_playlist/run_analysis.toml` only switches the analyses on. Run from the repo root:

```bash
python run_analysis.py
# or for another pipeline playlist:
python run_analysis.py --config modules_playlist/run_pipeline_small.toml
```

All outputs are written to `{analysis_output_dir}/{analysis_name}/`. Toggle analyses in `[run]`:

```toml
[run]
coarse_wind_annual_maps  = false   # annual mean/min/max TIFs of raw 11 km climate wind per RCP/year
historical_wind_maps     = false   # annual mean/min/max TIFs of WindTopo historical wind
downscaled_wind_maps     = false   # annual mean/min/max TIFs of bias-corrected wind per RCP/year
downscaling_bias_check   = false   # ECDF/Q-Q PNG + calibration/CDF comparison PNGs
cf_annual_maps           = false   # annual mean CF TIFs at 265 m per RCP/year
cf_boxplots              = false   # PNG boxplots of grid-cell CF distribution per RCP/year
cf_spatial_comparison    = false   # SVG side-by-side map rcp26 vs rcp85
cf_dashboard             = false   # interactive Dash app (blocks; open http://127.0.0.1:8053)
turbine_annual_cf        = false   # Excel per-turbine annual CF + energy
turbine_annual_wind      = false   # Excel + PNG scatter/timeseries per-turbine wind
```

The capacity factors of the turbine analyses use the same smoothed power curve as Stage 2. `cf_dashboard` needs the package `dash`, which is not in `requirements.txt`.

---

## 8. Important Notes

- **Wind speed must be at 100 m.** No height extrapolation is applied. `extrapolate_wind_speed()` in `climate_to_nexus/power_curves.py` can be used if your input is at a different height.
- **Units:** wind speed in m/s; capacity factors are 0–1 (normalised, not MW); `profiles.csv` values are in MWh (CF × installed capacity in MW).
- **Skipping stages.** Set the `[run]` flags of stages whose outputs already exist to `false`. Within a stage, cached files are reused only if they were made with the same settings (see [Data Structure](#4-data-structure)).
- **The `temp` folder of Stage 2** holds the hourly capacity factors (16 GB per RCP on the full data). Stages 3 and 4 read it; delete it yourself once these stages are done.
- **`single_mask = true`** picks the first `.tif` in `placement_masks_dir` and uses it in all stages.
- **Year source override.** If a climate year has missing data, replace it in `run_pipeline.toml`; Stages 1 to 4 then use the replacement year:
  ```toml
  [year_source_override.rcp26]
  "2050" = 2030   # use climate year 2030 for Nexus-E year 2050
  ```
- **Small test dataset.** `python -m tools.make_small_dataset modules_playlist/run_pipeline_small.toml` crops the inputs to a small box (once); `python run_pipeline.py --config modules_playlist/run_pipeline_small.toml` then runs the whole pipeline on it in about 35 minutes, and `python -m tools.compare_small_outputs <reference> <new>` compares two such runs file by file.
- **Tests.** `python -m pytest` from the repo root.

---

## Authors

| Contribution | Author |
|---|---|
| `turbine_placement.py`, `node_aggregation.py`, `nexuse_export.py`, `run_pipeline.py` | Jara Spaete, ETH Zurich / Speed2Zero |
| `capacity_factors.py`, `power_curves.py` | Yann Yasser Haddad (integrated into this pipeline) |
| `downscaling.py` | Jasmine Garland, Colorado / Speed2Zero |
