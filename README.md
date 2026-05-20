# s2z_climate_to_nexus

Converts coarse-grid climate model wind speeds into Nexus-E-ready `gens.csv` and `profiles.csv` files.
The full pipeline runs in six sequential stages, all driven by a **single entry point**: `run_pipeline.py`.
A full production run (2 RCPs, 3 years, 4 masks) takes roughly 12 hours on server hardware.
Stages 1 and 4 require over 75 GB of RAM at peak. It is recommended to run on a server, not a laptop.
**Input climate and historical wind data must be placed in `data/` before running — see [Before First Run](#before-first-run).**

---

## 1. Setup & Prerequisites

**Python 3.11** is required. Create a virtual environment and install dependencies:

```bash
python -m venv .venv
.venv\Scripts\activate          # Windows
# or: source .venv/bin/activate  # Linux / macOS
pip install -r requirements.txt
```

**The following input data must be available before running.** Files can be stored anywhere — configure the paths in `modules_playlist/run_pipeline.toml → [paths]`:

| Data | `[paths]` key | Filename requirement |
|---|---|---|
| Climate wind speed NetCDFs | `climate_3h_11km_dir` | `wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_{rcp}.nc` |
| WindTopo historical GeoTIFFs | `wind_historical_tif_dir` | any `.tif` with `_YYYYMMDDHHH_YYYYMMDDHHH_` timestamps in the name |
| Placement masks | `placement_masks_dir` | any `.tif` / `.tiff` |
| Strategic grid | `strgrid_dir` | must follow `strgrid{year}/nodeCodes_strgrid{year}.xlsx` subfolder structure |
| Nexus-E generator template | `gensTemplate` | any `.csv` (semicolon-delimited) |
| Municipality shapefile | `municipalities_shp` | any `.shp` |
| Wind cost data | `[costs].data_dir` | any `.csv` |

---

## 2. Quick Start & Configuration

All pipeline configuration lives in a single file: `modules_playlist/run_pipeline.toml`.
Edit that file, then run from the repo root:

```bash
python run_pipeline.py
```


---

### `[run]` — stage toggles
The time requirements are for running 2 RCPs, 3 years and 4 masks. 

```toml
[run]
windtopo_nc            = false   # Stage 0: TIFs → WindTopo NC (run once before first use)
downscale_wind         = false   # Stage 1: bias correction (~1 h 46 min)
validate_downscaling   = false   # Stage 1.1: optional downscaling diagnostics
compute_wind_power     = false   # Stage 2: power curve → capacity factors (~5 h 52 min)
wind_turbine_placement = false   # Stage 3: greedy turbine placement (~3 h 30 min)
wind_node_nc           = false   # Stage 4: aggregate to node-level NetCDF (~30–45 min)
export_nexuse_files    = false   # Stage 5: export gens.csv + profiles.csv (~12 min)
```

---

### `[processing]` — shared parameters

```toml
[processing]
scenarios    = ["rcp26", "rcp85"]  # RCP scenarios to run
target_years = [2030]              # fallback only — ignored when year_map covers the scenario
ref_year     = 2016                # climate model reference year for bias correction (Stage 1)
turbine_type = "E-92/2350"         # turbine power curve identifier
strgrid      = "strgrid2017"       # Nexus-E node grid version

placement_masks = ["YOUR_MASK"]    # mask stem names for Stages 3–5 (no .tif extension)
single_mask     = false            # true = only first mask

combined_rcp_cf = true             # true = average CF rasters across RCPs before placement

downscaling_method = "quantile_delta_mapping"  # bias correction algorithm (Stage 1)
n_quantiles        = 100           # quantiles for QDM methods (Stage 1)

windtopo_full_year = true          # false = first TIF only (for testing) (Stage 0)
```
Check out section `Stage Details/Stage 1` for more details on the available quantile_delta_mapping.


---

### `[paths]` — data locations

All paths can be adjusted. The five machine-specific entries must be set before first run; all others default to subdirectories inside `data/`.

```toml
[paths]
# --- machine-specific: set these to wherever your files live ---
strgrid_dir           = "/path/to/strgrid"
placement_masks_dir   = "/path/to/EPSG_4326_combined_masks"
gensTemplate          = "/path/to/gensTemplate.csv"
municipalities_shp    = "/path/to/municipality_js.shp"

# --- inputs ---
climate_3h_11km_dir     = "data/1_inputs/climate_wind/wind_speed_3h_11km"
wind_historical_tif_dir = "data/1_inputs/climate_wind/historical_1h_265m_tif"
wind_topo_mask          = "data/1_inputs/climate_wind/historical_1h_265m_tif/CH_OREES_mask_2016_1h_quarterPx_2016010100_2016010105_vel_resX5_wt_100.tif"

# --- intermediates ---
wind_historical_nc_dir           = "data/1_inputs/climate_wind/historical_1h_265m"
wind_speed_1h_11km_dir           = "data/1_inputs/climate_wind/wind_speed_1h_11km"
wind_downscaled_dir              = "data/1_inputs/climate_wind/downscaled_data"
wind_capacity_factor_dir         = "data/1_inputs/climate_wind/capacity_factor_1h_250m"
climate_cf_mean_tif_dir          = "data/2_intermediate_files/wind/climate_cf_mean"
downscaling_validation_dir       = "data/2_intermediate_files/wind/downscaling_validation"
turbine_placement_validation_dir = "data/2_intermediate_files/wind/turbine_placement/validation"
node_nc_validation_dir           = "data/2_intermediate_files/wind/node_nc_validation"

# --- outputs ---
turbine_placement_geojson_dir = "data/3_final_files/wind/turbine_placement/geojson"
node_nc_dir                   = "data/3_final_files/wind/wind_node_nc"
nexuse_csv_dir                = "data/3_final_files/nexuse/wind"
```

---

### `[performance]` — Dask tuning

```toml
[performance]
dask_num_workers        = 4    # Stage 2: Dask workers
dask_threads_per_worker = 9    # Stage 2: threads per worker (total = workers × threads)
dask_threads            = 36   # Stage 4: total Dask threads
available_ram_gb        = 400  # Stage 4: RAM budget for fast year-slice loading
```


---

### `[year_map]` — year alignment

Maps each Nexus-E target year to the actual calendar year in the capacity factor NetCDF. Within the Speed2zero project we only run for the years 2030, 2040 and 2050. However we would like to have the most average year, which were defined through ZenGarden runs. To use the right year for the respective rcp, we need to define the year mapping per rcp.

```toml
[year_map.rcp26]
"2030" = 2030
"2040" = 2039  
"2050" = 2050
```

---

### `[costs]` — cost scenario

```toml
[costs]
data_dir      = "/path/to/wind/cost_data"
cost_scenario = "Reference"   # Low | Reference | High
```

Selects which cost column is used for annualised investment and fixed O&M in `gens.csv`.

---

## 3. Pipeline

```
Stage 0  windtopo_nc_mean          Historical TIFs (6-hourly, ~265 m)
                                         ↓ concatenate + reproject
                                   WindTopo_windspeed_100m_res5x.nc
                                   WindTopo_windspeed_100m_res5x_mean.tif  (QC only)

Stage 1  wind_bias_correction      Climate NetCDF (3-hourly, 11 km)
                                   + WindTopo NC (Stage 0 output)
                                         ↓ QDM bias correction
                                   wind_speed_100m_downscaled_{rcp}_{year}.nc

Stage 2  wind_capacity_factors     Bias-corrected NetCDFs
                                         ↓ turbine power curve (E-92/2350)
                                   wind_power_{rcp}.nc (hourly CF, ~265 m grid)

Stage 3  wind_turbine_placement    Combined mask TIFs + climate CF mean TIFs
                                         ↓ greedy placement (CF threshold + distance)
                                   turbine_placement_{mask}_{rcp}.geojson

Stage 4  wind_node_nc              GeoJSONs + CF NetCDFs
                                         ↓ aggregate by (node, CF bin)
                                   node_dict_{mask}_{rcp}_{nexus_year}.nc

Stage 5  export_nexuse_files       Node NetCDFs
                                         ↓ annualise costs, format for Nexus-E
                                   {mask}_{rcp}_{year}/profiles.csv + gens.csv
```

---

## 4. Data Structure

```
data/
  1_inputs/climate_wind/
    wind_speed_3h_11km/
      wind100m_CNRM-ALADIN63_.._{rcp}.nc        ← raw climate input
    historical_1h_265m_tif/
      CH_OREES_mask_2016_1h_quarterPx_*.tif      ← WindTopo source TIFs (Stage 0 input)
    historical_1h_265m/
      WindTopo_windspeed_100m_res5x.nc           ← Stage 0 output (obs reference)
      WindTopo_windspeed_100m_res5x_mean.tif     ← Stage 0 output (QC only)
    wind_speed_1h_11km/
      wind_simh_1h_{rcp}.nc                      ← Stage 1 intermediate (hourly climate ref year)
      wind_simp_1h_{rcp}.nc                      ← Stage 1 intermediate (hourly climate future years)
    downscaled_data/
      wind_speed_100m_downscaled_{rcp}_{year}.nc ← Stage 1 output
    capacity_factor_1h_250m/
      wind_power_{rcp}.nc                        ← Stage 2 output

  2_intermediate_files/wind/
    downscaling_validation/
      wind_means_diagnostic_{rcp}_{year}.nc      ← validate_downscaling.py (optional)
      wind_coarse_cell_means_{rcp}_{year}.tif    ← validate_downscaling.py (optional)
      wind_speed_100m_downscaled_{rcp}_{year}_annual_mean*.tif
      wind_speed_100m_downscaled_{rcp}_{year}_annual_mean_stats.csv
      wind_speed_100m_downscaled_{rcp}_{year}_annual_mean_distribution.png
    climate_cf_mean/
      {rcp}_mean_cf.tif                          ← Stage 3 (cached)
    turbine_placement/validation/
      validation_all_masks_{date}.xlsx           ← Stage 3 combined summary
    node_nc_validation/
      summary_all_datasets_{date}.xlsx           ← Stage 4 cross-scenario summary

  3_final_files/
    wind/
      turbine_placement/geojson/
        turbine_placement_{mask}_{rcp}.geojson   ← Stage 3 output
      wind_node_nc/
        node_dict_{mask}_{rcp}_{nexus_year}.nc   ← Stage 4 output
    nexuse/wind/
      {mask}_{rcp}_{year}/
        profiles.csv                              ← Stage 5 output
        gens.csv                                  ← Stage 5 output
```

| File | Stage | Description |
|---|---|---|
| `wind100m_CNRM-ALADIN63_.._{rcp}.nc` | input | Raw CNRM-ALADIN63 climate wind speed at 100 m, 3-hourly, ~11 km grid; variable `wind100m` |
| `CH_OREES_mask_2016_1h_quarterPx_*.tif` | input | WindTopo source GeoTIFFs, 6 hourly bands per file, ~265 m resolution; filenames encode start/end timestamps |
| `WindTopo_windspeed_100m_res5x.nc` | 0 → 1 | Full-year historical wind speed concatenated from TIFs; used by Stage 1 as the observational reference for bias correction |
| `WindTopo_windspeed_100m_res5x_mean.tif` | 0 | Temporal mean of the above; written for spatial QC only, not used downstream |
| `wind_simh_1h_{rcp}.nc` | 1 intermediate | Climate model reference year (2016) interpolated to hourly; simh = simulated historic year, used as QDM baseline |
| `wind_simp_1h_{rcp}.nc` | 1 intermediate | Climate model target years interpolated to hourly; simp = simulated projection year, used as QDM future signal |
| `wind_speed_100m_downscaled_{rcp}_{year}.nc` | 1 → 2 | Bias-corrected hourly wind speed at 100 m, one file per RCP × year |
| `wind_power_{rcp}.nc` | 2 → 3,4 | Hourly capacity factors (0–1) for every ~265 m grid cell, all years merged into one file per RCP |
| `{rcp}_mean_cf.tif` | 3 cached | Temporal mean CF raster used for turbine placement; computed once and cached |
| `turbine_placement_{mask}_{rcp}.geojson` | 3 → 4 | Accepted turbine locations with coordinates and mean CF, one file per mask × RCP |
| `wind_means_diagnostic_{rcp}_{year}.nc` | 1.1 optional | Per-pixel temporal means of simulated / bias-corrected / observed wind for QC |
| `wind_coarse_cell_means_{rcp}_{year}.tif` | 1.1 optional | Per-coarse-cell aggregate mean TIF; only written for `coarse_cell_group_scaling` method |
| `..._annual_mean*.tif` | 1.1 optional | Annual mean rasters at ~265 m for visual QC |
| `..._annual_mean_stats.csv` | 1.1 optional | Summary statistics (min, max, mean, std) of the annual mean raster |
| `..._annual_mean_distribution.png` | 1.1 optional | Wind speed distribution histogram |
| `validation_all_masks_{date}.xlsx` | 3 | Cross-mask placement summary: turbine count, total capacity, mean CF per mask |
| `node_dict_{mask}_{rcp}_{nexus_year}.nc` | 4 → 5 | Node-level aggregated profiles; dims `node × bin × time`; vars `N`, `P`, `CF_mean`, `E_ann`, `hourly_profile` |
| `summary_all_datasets_{date}.xlsx` | 4 | Cross-scenario node aggregation summary |
| `profiles.csv` | 5 | Hourly CF profiles scaled to MWh, one column per `(node, bin)`, leap day removed (8760 h) |
| `gens.csv` | 5 | Generator table with installed capacity, annualised costs, and node metadata for Nexus-E |

---

## 5. Stage Details

### Stage 0 — WindTopo pre-processing (`windtopo_nc_mean.py`)

Reads the raw WindTopo GeoTIFF files (6-hourly bands, ~265 m resolution), concatenates them into a single full-year dataset, reprojects to a common CRS, and writes `WindTopo_windspeed_100m_res5x.nc` (variable `historical_wind_speed`) used by Stage 1 as the observational reference. A temporal mean GeoTIFF is also written for spatial QC. Must be run once before first use of Stage 1; auto-skips on subsequent runs if the output NC already exists.

| Step | Function | Notes |
|------|----------|-------|
| A | `_read_one_tif()` | reads each 6-band TIF, reprojects to EPSG:4326, assigns hourly timestamps |
| B | `tifs_to_nc()` | concatenates all TIFs into a single NC along the time dimension |
| C | `nc_mean_to_tif()` | computes temporal mean over all hours and saves as a QC GeoTIFF |

---

### Stage 1 — Bias correction (`wind_bias_correction.py`)

Takes 3-hourly climate model wind speeds at 100 m on a coarse regional grid (~11 km) and corrects them to match the statistical distribution of high-resolution historical observations using **Quantile Delta Mapping (QDM)**. The pipeline proceeds in four steps:

| Step | Function | Notes |
|------|----------|-------|
| A | `get_simulated_wind_data()` | loads the 3-hourly climate NC for reference year and all target years |
| B | `interpolate_to_hourly()` | interpolates to hourly; writes `wind_simh_1h_{rcp}.nc` and `wind_simp_1h_{rcp}.nc`; skipped on re-runs |
| C | *(reads Stage 0 output)* | loads WindTopo NC as the observational reference |
| D | `apply_delta_quantile_mapping()` | applies QDM pixel-by-pixel; one year at a time to limit RAM; writes `wind_speed_100m_downscaled_{rcp}_{year}.nc` |

**Available downscaling methods (`downscaling_method`):**

| Method | Description |
|--------|-------------|
| `delta_method` | Shifts the simulated distribution by the mean offset relative to the reference year |
| `quantile_delta_mapping` | Corrects each quantile of the future distribution while preserving the climate change signal (**default**) |
| `signal_preserving_qdm` | Maps observed values to the simulated quantile distribution; output mean equals simulated mean per pixel; no reference-year dependency |
| `coarse_cell_group_scaling` | Groups all fine-resolution pixels per coarse cell and scales so the aggregate mean matches the climate model mean |

---

### Stage 1.1 Validation — Downscaling diagnostics (`validate_downscaling.py`)

Optional stage that evaluates bias-correction quality. It computes temporal means of the simulated, corrected, and observed wind fields and checks that the correction preserves the climate signal. Outputs written to `downscaling_validation/`: per-pixel mean diagnostics NC, per-coarse-cell mean TIF, annual mean rasters at ~265 m (original and resampled to the WindTopo grid), summary statistics CSV, and a wind speed distribution histogram. Toggle with `validate_downscaling = true`.

| Step | Function | Notes |
|------|----------|-------|
| A | `_save_means_diagnostic()` | saves temporal means of simp / bias-corrected / obs as a NetCDF for per-pixel comparison |
| B | `_save_coarse_cell_means()` | saves per-coarse-cell aggregate mean as GeoTIFF; only written for `coarse_cell_group_scaling` |
| C | `_save_annual_mean_diagnostics()` | writes annual mean TIF, resampled TIF, summary stats CSV, and wind speed histogram |

---

### Stage 2 — Wind power conversion (`wind_capacity_factors.py`)

Reads bias-corrected wind speed NetCDFs and applies a **turbine power curve** to produce hourly capacity factor profiles (0–1) for every grid cell at ~265 m resolution. 

| Function | Purpose |
|----------|---------|
| `compute_smooth_power_curve(turbine_type)` | Fetches manufacturer curve from windpowerlib, normalises to 0–1, smooths with turbulence intensity (σ = 0.1246, Knorr 2016) |
| `compute_wind_power(wind_speed, power_curve)` | Maps wind speed → CF via table lookup, parallelised with Dask `map_blocks` | Default turbine: **E-92/2350** (2.35 MW Enercon).

---

### Stage 3 — Turbine placement (`wind_turbine_placement.py`)

Places turbines on each combined mask TIF using the climate mean capacity factor raster. First computes a temporal mean CF raster from the hourly NetCDF (cached as a GeoTIFF after the first run per RCP). The mean TIF is resampled to the placement mask resolution. Placement uses a greedy algorithm per mask:

1. Candidate pixels = mask value 1, intersected with the WindTopo valid extent.
2. Discard pixels below `placement_cf_threshold` (default 0.12).
3. Sort remaining pixels by CF descending.
4. Accept a turbine only if it is ≥ `placement_distance_threshold_m` (default 500 m) from all already-placed turbines, checked via KDTree.

| Step | Function | Notes |
|------|----------|-------|
| A | `_get_or_prepare_climate_cf_tif()` | computes temporal mean CF from the hourly NC and saves as GeoTIFF; skipped if cached |
| B | `_get_or_prepare_resampled_cf_tif()` | resamples the mean CF TIF to the placement mask resolution |
| C | `_load_windtopo_data_mask()` | loads WindTopo mask TIF to exclude pixels with no observational data |
| D | `_extract_valid_cells()` | applies the land-use mask and CF threshold to produce the candidate pixel set |
| E | `_place_turbines_greedy()` | greedy KDTree placement in EPSG:2056, returns accepted (x, y, CF) tuples |
| F | `_validate_placement()` | spatial-joins turbines to municipalities and Voronoi nodes, computes summary statistics |
| G | `_save_geojson()` | writes accepted turbines to GeoJSON |

---

### Stage 4 — Node aggregation (`wind_node_nc.py`)

Aggregates turbine placements into node-level NetCDF files for each Nexus-E scenario year. Each turbine is matched to the nearest CF grid cell via KDTree and its full hourly profile is extracted. Profiles are pre-loaded year-by-year into RAM (see `available_ram_gb`) for efficiency. Turbines are then grouped by `(node, CF bin)` using bin edges `[0, 0.15, 0.2, 0.25, 0.3, 1]` (cat5–cat1). Within each group, hourly profiles are averaged with turbine-count weights and total installed capacity (MW) is summed. Output NetCDF dims: `node × bin × time`, variables: `N`, `P`, `CF_mean`, `E_ann`, `hourly_profile`.

| Step | Function | Notes |
|------|----------|-------|
| A | `_load_cf_aligned()` | loads the capacity factor NC/Zarr and crops to the Switzerland bounding box |
| B | `_load_turbine_placements()` | loads placement GeoJSON; assigns node IDs via Voronoi polygon lookup if missing |
| C | `_assign_cf_cells()` | KDTree nearest-cell lookup: maps each turbine to a CF grid cell index |
| D | `_assign_cf_bins()` | assigns a CF bin label (cat1–cat5) based on each turbine's annual mean CF |
| E | `_extract_year_profiles()` | extracts 8760-hour profiles per turbine from the pre-loaded year array |
| F | `_aggregate_by_node_cf_bin()` | groups turbines by (node, bin), averages profiles with turbine-count weights, sums capacity |
| G | `_save_node_dict_netcdf_multi_year()` | writes all years into a single NetCDF with dims `node × bin × time` |

---

### Stage 5 — Nexus-E export (`export_nexuse_files.py`)

Converts node-level NetCDF files into the two CSV files Nexus-E requires. `profiles.csv` contains one column per `(node, bin)` pair with non-zero capacity, with hourly CF profiles scaled to MWh and the leap day removed (8784 → 8760 h); column names follow `CH_RES_Wind_Cd1_cat{cat}_{index}`. `gens.csv` contains one row per generator per target year; node codes are looked up from `nodeCodes_{strgrid}.xlsx` and annualised investment and fixed O&M costs are read from the cost data CSVs using WACC and technology lifetime.

| Step | Function | Notes |
|------|----------|-------|
| A | `_read_cost_data()` | loads investment costs, annualisation parameters, and fixed O&M from cost CSVs |
| B | `_calculate_annualized_costs()` | merges cost data with WACC and lifetime parameters to compute annualised investment + FOM |
| C | `build_node_info_lookup()` | builds a node-code lookup dict from `nodeCodes_{strgrid}.xlsx` |
| D | `generate_new_profiles_from_nc()` | generates one profile column per (node, bin) with P > 0, scaled to MWh, leap day removed |
| E | `generate_new_gens_rows()` | generates one generator row per profile with cost data and node metadata |

---

## 6. Data Sources

| Data | Source |
|------|--------|
| Climate wind speed | CNRM-ALADIN63 / CNRM-CERFACS-CNRM-CM5, variable `wind100m`, 3-hourly |
| Historical wind observations | WIND-TOPO — [Dujardin et al. 2021](https://doi.org/10.1016/j.apenergy.2021.117303), [GitHub](https://github.com/duduclx/wind-topo) |
| Turbine power curves | windpowerlib |
| Biodiversity / landscape masks | Speed2Zero project |
| Municipality shapefile | Swiss Federal Office |
| Strategic grid (strgrid) | Nexus-E framework (`nexus-e-framework` repo) |

---

## 7. Analysis & Plots (`run_analysis.py`)

A separate entry point for exploratory analysis and QC visualisations, independent of the main pipeline. Configuration lives in `modules_playlist/run_analysis.toml`. Run from the repo root:

```bash
python run_analysis.py
```

All outputs are written to `data/4_plots/{analysis_name}/`. Toggle analyses in `[run]`:

```toml
[run]
coarse_wind_annual_maps  = false   # TIFs: annual mean/min/max of raw 11 km climate wind per RCP/year
historical_wind_maps     = false   # TIFs: WindTopo annual mean/min/max
downscaled_wind_maps     = false   # TIFs: bias-corrected wind annual mean/min/max per RCP/year
downscaling_bias_check   = false   # PNGs: ECDF, Q-Q, calibration check, CDF comparison
cf_annual_maps           = false   # TIFs: annual mean CF at 265 m per RCP/year
cf_boxplots              = false   # PNGs: CF distribution boxplots per RCP/year
cf_spatial_comparison    = false   # SVG: rcp26 vs rcp85 mean CF side-by-side map
cf_dashboard             = false   # Dash app: interactive CF explorer (blocks; localhost:8053)
turbine_annual_cf        = false   # Excel: per-turbine annual CF and energy across all masks/RCPs
turbine_annual_wind      = false   # Excel + PNGs: per-turbine wind speed timeseries and scatter
```

All paths are read from `run_pipeline.toml` — no path changes needed between pipeline runs and analysis runs.

---

## 8. Important Notes

- **Wind speed must be at 100 m.** No height extrapolation is applied. Use `extrapolate_wind_speed()` from `wind.py` if your input is at a different height.
- **Units:** wind speed in m/s; capacity factor output is 0–1 (normalised, not MW); `profiles.csv` values are in MWh (CF × installed capacity MW).
- **Skipping stages.** Intermediate files are checked for existence before recomputing — set the relevant `[run]` flags to `false` to skip stages whose outputs already exist.
- **`single_mask = true`** picks the first `.tif` in `placement_masks_dir` and propagates it through all stages automatically.
- **Year source override.** If a source year has missing data, override the mapping in `run_pipeline.toml`:
  ```toml
  [year_source_override.rcp26]
  "2050" = 2030   # use 2030 data for nexus year 2050
  ```

---

## Authors

| Contribution | Author |
|---|---|
| `wind_turbine_placement.py`, `wind_node_nc.py`, `export_nexuse_files.py`, `run_pipeline.py` | Jara Spaete, ETH Zurich / Speed2Zero |
| `wind_capacity_factors.py`, `wind_turbine_utils.py` | Yann Yasser Haddad (integrated into this pipeline) |
| `wind_bias_correction.py` | Jasmine Garland, Colorado / Speed2Zero |
