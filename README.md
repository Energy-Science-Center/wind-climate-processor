# s2z_climate_to_nexus

Converts climate model wind speeds into climate-impacted wind generators and hourly profiles for Nexus-E (`gens.csv` and `profiles.csv`, one pair per placement mask and RCP).
The 3-hourly model wind is interpolated to hourly and downscaled from ~11 km to ~265 m with historical WindTopo wind; turbines are then placed inside the placement masks (exclusion criteria) once on the mean of both RCPs, so both scenarios share the same turbine locations.
Everything runs from **one entry point**, `run_pipeline.py`, with one playlist TOML: six stages plus an optional validation stage. A full production run (2 RCPs, 3 climate years per RCP, 4 masks) takes roughly 12 hours; Stages 1 and 4 need over 75 GB of RAM at peak, so run it on a server.
**The input data must be in place and the `[year_map]` set before running; the pipeline also needs free disk space for the intermediate files (the Stage 2 `temp` folder alone holds 16 GB per RCP), see [Setup](#1-setup--prerequisites).**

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
| Climate wind speed NetCDFs | `[paths] climate_3h_11km_dir` | `wind100m_*{climate_model}_*_{rcp}.nc`, exactly one file per model and RCP, e.g. `wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_rcp26.nc` |
| WindTopo historical GeoTIFFs | `[paths] wind_historical_tif_dir` | any `.tif` with `_YYYYMMDDHH_YYYYMMDDHH_` timestamps in the name |
| WindTopo mask (extent of Switzerland) | `[paths] windtopo_mask` | one of the WindTopo GeoTIFFs |
| Placement masks | `[paths] placement_masks_dir` | any `.tif` / `.tiff` in EPSG:4326 |
| Strategic grid | `[paths] strgrid_dir` | `strgrid{year}/nodeCodes_strgrid{year}.xlsx` and `strgrid{year}/strgrid{year}_shp/*.shp` |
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

Set `[year_map]` (below) before the first run: it decides which climate model years are processed.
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
node_aggregation       = true   # Stage 4: node aggregation -> node_profiles_{mask}_{rcp}.nc (~30-45 min)
nexuse_export          = true    # Stage 5: Nexus-E export -> {mask}_{rcp}/profiles.csv + gens.csv (~12 min)
```

---

### `[processing]` — shared parameters

```toml
[processing]
climate_model = "CNRM-ALADIN63"   # regional climate model of this run: CNRM-ALADIN63 | HadREM3-GA7-05; one model per run
rcps         = ["rcp26", "rcp85"]  # RCP scenarios to run: rcp26 | rcp85
turbine_type = "E-92/2350"         # power curve: E-82/2300 | E-92/2350 | E-141/4200 | V90/2000 | V112/3300
strgrid      = "strgrid2017"       # node grid: strgrid2017 | strgrid2040
turbine_capacity_mw      = 2.35   # rated power of one turbine of turbine_type (MW)
placement_cf_threshold   = 0.12   # Stage 3: minimum mean CF of a turbine site
placement_min_distance_m = 500    # Stage 3: minimum distance between two turbines (m)
cf_cap                  = 0.30    # Stages 0 and 2: upper limit of the mean CF of a pixel (0-1)

# placement_masks = ["CH3Div_pa_target_adjusted__WindStrict_Szenario3"]   # optional: only these masks
single_mask     = false            # true = only the first mask (alphabetical) in all stages

windtopo_full_year = true          # false = first TIF only (~6 h), for a quick spatial check
recompute_cached_files = false     # true: recompute files that stages reuse when they exist

reference_years    = [2016, 2035]  # pooled_percentile_qdm: model reference years, taken from each RCP's own file
n_percentiles      = 99            # pooled_percentile_qdm: percentile levels between 1 % and 99 %
```

`turbine_capacity_mw` must equal the nominal power of `turbine_type` (2.35 MW for the E-92/2350); the run stops otherwise. `cf_cap` must be above the compression threshold of 0.25 (`CF_COMPRESSION_THRESHOLD` in `climate_to_nexus/constants.py`); the run stops otherwise. The hub height of 100 m (`HUB_HEIGHT_M`) is also set there.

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
dem_dir                 = "data/1_inputs/dem/copernicus_glo30"   # Copernicus GLO-30 tiles, downloaded by hand

# --- intermediates ---
wind_historical_nc_dir           = "data/1_inputs/climate_wind/historical_1h_265m"
elevation_tif                    = "data/1_inputs/climate_wind/historical_1h_265m/WindTopo_elevation_100m_res5x.tif"
cf_cap_scale_tif                 = "data/1_inputs/climate_wind/historical_1h_265m/WindTopo_cf_cap_scale_res5x.tif"
downscaling_validation_dir       = "data/2_intermediate_files/wind/downscaling_validation"
wind_downscaled_dir              = "data/1_inputs/climate_wind/downscaled_data/pooled-percentile-qdm"
wind_capacity_factor_dir         = "data/1_inputs/climate_wind/capacity_factor_1h_265m/pooled-percentile-qdm/2026-10-31"
capacity_factor_mean_tif_dir     = "data/2_intermediate_files/wind/climate_cf_mean/pooled-percentile-qdm/2026-10-31"
turbine_placement_validation_dir = "data/2_intermediate_files/wind/turbine_placement/validation/2026-10-31"
node_nc_validation_dir           = "data/2_intermediate_files/wind/node_nc_validation/2026-10-31"

# --- outputs ---
turbine_placement_geojson_dir = "data/3_final_files/wind/turbine_placement/geojson/2026-10-31"
node_nc_dir                   = "data/3_final_files/wind/wind_node_nc/2026-10-31"
nexuse_csv_dir                = "data/3_final_files/nexuse/wind_data/2026-10-31"
```

Every output below the climate files gets a subfolder with the `climate_model` (`wind_downscaled_dir/CNRM-ALADIN63/...`), and Stages 4 and 5 add the `strgrid` below it (`node_nc_dir/CNRM-ALADIN63/strgrid2040/...`), so runs of different climate models or grids never overwrite each other. `reference_years` and `[year_map.*]` belong to the climate model: use one playlist per model.

---

### `[performance]` — Dask tuning

```toml
[performance]
dask_threads            = 36   # threads of the Dask computations in Stages 2 and 4
```

---

### `[year_map]` — year alignment

Maps each Nexus-E year to the climate model year used for it, per RCP; every RCP in `rcps` needs a table. This is an input of the pipeline: Stages 1 to 4 process exactly the years listed here. The climate years are the "average years" for European costs from ZenGarden runs; the same years are used for all sectors (hydro, solar, cooling, Switzerland and Europe), so all of them share one weather year. They are not chosen from the wind data.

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
                                         ↓ hourly interpolation, downscaling to the WindTopo grid,
                                           bias correction with pooled percentile QDM
                                   wind_speed_100m_downscaled_{rcp}_{climate_year}.nc

Stage 2  capacity_factors          Downscaled NetCDFs
                                         ↓ turbine power curve (E-92/2350)
                                   temp/capacity_factor_{rcp}_{climate_year}.nc (hourly CF, ~265 m grid)

Stage 3  turbine_placement         Placement masks + mean CF TIFs (one per RCP, then averaged over both RCPs)
                                         ↓ greedy placement (CF threshold + distance)
                                   combined/turbine_placement_{mask}.geojson

Stage 4  node_aggregation          GeoJSONs + hourly CF
                                         ↓ aggregate by (node, CF bin)
                                   node_profiles_{mask}_{rcp}.nc

Stage 5  nexuse_export             Node NetCDFs
                                         ↓ annualise costs, format for the Nexus-E database
                                   {mask}_{rcp}/profiles.csv + gens.csv
```

Each stage is one module of the `climate_to_nexus` package; `[run]` uses the same names. CF is the capacity factor: hourly turbine output divided by rated power (0 to 1).

---

## 4. Downscaling Method

Stage 1 does two things per RCP and climate year. **Downscaling** puts the coarse model on the fine grid: every valid WindTopo pixel (~265 m, 71,843 pixels, about 6 % of the 852 x 1,319 WindTopo grid) takes the series of its nearest model cell (~11 km), and its own WindTopo distribution gives it the local pattern (ridges, valleys). **Bias correction** maps the model distribution to the WindTopo distribution with a multiplicative quantile delta mapping (QDM, Cannon et al. 2015) on percentiles:

```
out(t) = simp(t) * R(e(t))                e(t)  = rank of hour t within the target year itself
R(p)   = Q_obs(p) / Q_simh(p)             p     = percentile level, 1 % to 99 %
```

`obs` is the WindTopo year 2016 of the pixel (8,760 h without 29 February), `simh` the model reference of the pixel's cell, `simp` the model target year of that cell; `Q` are percentiles. All three are wind speeds at 100 m in m/s.

- **Pooled reference.** `simh` pools all hours of the range `reference_years` (2016 to 2035; 2017 is missing in the climate files, so 19 years are used) of the same RCP. With a single reference year, rcp85 came out 6 to 15 % higher in annual energy than rcp26 (summed over all turbines of one mask, same installed capacity, per Nexus-E year) although the annual mean wind of the raw model differed by only -1 to +4 % (11 km domain, same climate years): the RCP runs are not synchronised, so one reference year is a random weather year that differs between the two files.
- **Percentiles with constant tails.** `n_percentiles = 99` levels from 1 % to 99 % (each covers about 1 % of the hours, 88 of 8,760 h); the correction of the 1 % and 99 % level holds beyond them. `R` is limited to 10 to guard against near-zero model percentiles.
- **Level and sequence.** The corrected wind has the WindTopo level: over the valid pixels the WindTopo 2016 annual mean is 2.90 m/s, the model about 4.2 m/s on the same pixels (annual mean over the valid pixels, before the correction). The hourly sequence and the windy or calm character of the target year come from the model, interpolated from 3-hourly to hourly with a cubic spline (negative values set to 0); no variability below 3 h is added, and all pixels of one cell share the same rank sequence.
- **Target years.** The target years come from `[year_map]` and are not chosen from the wind data (see above). A calm model year stays calm.

The reasoning behind this choice is in [docs/downscaling_decision.md](docs/downscaling_decision.md). Alternatives tried before are in `experiments/downscaling_methods.py` (delta method, cmethods QDM, signal-preserving QDM, coarse-cell scaling); `experiments/compare_downscaling_region.py` compares them on a test region (`[test_region]`).

---

## 5. Turbine Placement

Turbines are placed once per placement mask on the mean capacity factor of both RCPs, so every scenario has the same turbine locations and the profiles of the RCPs are directly comparable. The mean CF is the capacity factor averaged over all hours of all climate years of the RCP (0 to 1), then averaged over the RCPs.

1. Candidate cells: mask value 1 and inside the WindTopo extent.
2. Cells with a mean CF below `placement_cf_threshold` (0.12, mean over all hours) are discarded.
3. The remaining cells are sorted by CF, highest first.
4. A turbine is accepted if it is at least `placement_min_distance_m` (500 m, distance in EPSG:2056) from every turbine already placed.

Stage 4 then groups the turbines per node into five CF bins of their mean CF in each RCP (a value on an edge belongs to the lower bin):

| Bin | `cat1` | `cat2` | `cat3` | `cat4` | `cat5` |
|---|---|---|---|---|---|
| mean CF | above 0.30 | 0.25 to 0.30 | 0.20 to 0.25 | 0.15 to 0.20 | 0 to 0.15 |

The bin of a turbine can differ between the RCPs (a windier year moves it up), the installed capacity per node stays the same.

---

## 6. Data Structure

```
data/
  1_inputs/climate_wind/
    wind_speed_3h_11km/
      wind100m_{model}_.._{rcp}.nc                ← raw climate input, one file per model and RCP
    historical_1h_265m_tif/
      CH_OREES_mask_2016_1h_quarterPx_*.tif        ← WindTopo source TIFs (Stage 0 input)
    historical_1h_265m/
      WindTopo_windspeed_100m_res5x.nc             ← Stage 0 output (observations)
      WindTopo_windspeed_100m_res5x_mean.tif       ← Stage 0 output (QC only)
    historical_1h_265m/{model}/
      wind_simp_1h_{rcp}.nc                        ← Stage 1 intermediate (hourly climate years)
    downscaled_data/{method}/{model}/
      wind_speed_100m_downscaled_{rcp}_{climate_year}.nc   ← Stage 1 output
    capacity_factor_1h_265m/{method}/{model}/temp/
      capacity_factor_{rcp}_{climate_year}.nc      ← Stage 2 output (can be deleted after a run)

  2_intermediate_files/wind/
    downscaling_validation/{model}/
      wind_means_diagnostic_{rcp}_{climate_year}.nc        ← Stage 1.1 (optional)
      wind_speed_100m_downscaled_{rcp}_{climate_year}_annual_mean*.tif
      wind_speed_100m_downscaled_{rcp}_{climate_year}_annual_mean_stats.csv
      wind_speed_100m_downscaled_{rcp}_{climate_year}_annual_mean_distribution.png
    climate_cf_mean/{method}/{model}/
      capacity_factor_mean_{rcp}.tif               ← Stage 3 (cached)
      capacity_factor_mean_{rcp}_mask_grid.tif     ← Stage 3 (cached)
      capacity_factor_mean_combined_mask_grid.tif  ← Stage 3 (cached)
    turbine_placement/validation/{date}/{model}/combined/
      validation_all_masks_{date}.xlsx             ← Stage 3 summary
    node_nc_validation/{model}/{strgrid}/
      summary_all_datasets_{date}.xlsx             ← Stage 4 summary

  3_final_files/
    wind/
      turbine_placement/geojson/{date}/{model}/combined/
        turbine_placement_{mask}.geojson           ← Stage 3 output
      wind_node_nc/{date}/{model}/{strgrid}/
        node_profiles_{mask}_{rcp}.nc              ← Stage 4 output
        node_profiles_{mask}_{rcp}.csv             ← Stage 4 output (same data as CSV)
    nexuse/wind_data/{date}/{model}/{strgrid}/
      {mask}_{rcp}/
        profiles.csv                               ← Stage 5 output
        gens.csv                                   ← Stage 5 output
```

| File | Stage | Description |
|---|---|---|
| `wind100m_{model}_.._{rcp}.nc` | input | Raw climate wind speed of one model at 100 m, 3-hourly, ~11 km grid; variable `wind100m` |
| `CH_OREES_mask_2016_1h_quarterPx_*.tif` | input | WindTopo source GeoTIFFs, 6 hourly bands per file, ~265 m resolution; filenames encode start/end timestamps |
| `WindTopo_windspeed_100m_res5x.nc` | 0 → 1 | Full-year historical wind speed (`wind_speed_100m`, m/s) concatenated from the TIFs; the observational reference of Stage 1 |
| `WindTopo_windspeed_100m_res5x_mean.tif` | 0 | Temporal mean of the above; written for spatial QC only, not used downstream |
| `WindTopo_elevation_100m_res5x.tif` | 0 → 2 | Mean elevation (m) of the 30 m DEM cells per WindTopo pixel; the hub altitude of Stage 2 is this elevation + 100 m |
| `WindTopo_cf_cap_scale_res5x.tif` | 0 → 2 | Band 1: `cf_cap_scale` (0–1, multiplies the hourly CF in Stage 2); band 2: mean CF of the density-corrected WindTopo 2016 series before the compression |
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

The strgrid inputs sit in `strgrid_dir` as `strgrid{year}/nodeCodes_strgrid{year}.xlsx` and `strgrid{year}/strgrid{year}_shp/*.shp` (the Voronoi polygons of the nodes). In `gens.csv` the end year of a generator follows the Nexus-E pathway rule: Nexus-E year 2030 ends in 2039, 2040 in 2049, 2050 in 2100.

Files that a stage reuses when they exist (the WindTopo NetCDF, the capacity factor files and the mean CF TIFs) record the settings they were made with and are reused only if these match; otherwise the run stops. Set `recompute_cached_files = true` to recompute them. The `cf_cap_scale` TIF is recomputed by Stage 0 when its recorded cap, threshold, hub height or turbine type differ from the settings.

---

## 7. Stage Details

### Stage 0 — WindTopo pre-processing (`climate_to_nexus/observations.py`)

Reads the raw WindTopo GeoTIFF files (6-hourly bands, ~265 m resolution), concatenates them into a single full-year dataset, reprojects to EPSG:4326, and writes `WindTopo_windspeed_100m_res5x.nc`, the observational reference of Stage 1. A temporal mean GeoTIFF is also written for spatial QC. Must be run once before first use of Stage 1; skipped on later runs if the NetCDF exists. Stage 0 also writes the elevation raster and `cf_cap_scale` of the WindTopo pixels, which Stage 2 reads.

| Step | Function | Notes |
|------|----------|-------|
| A | `_read_one_tif()` | reads each 6-band TIF, reprojects to EPSG:4326, assigns hourly timestamps |
| B | `tifs_to_nc()` | concatenates all TIFs into a single NC along the time dimension |
| C | `nc_mean_to_tif()` | computes temporal mean over all hours and saves as a QC GeoTIFF |
| D | `write_elevation_raster()` | mean elevation (m) of the 30 m Copernicus DEM cells per WindTopo pixel from the tiles in `dem_dir`; skipped if the file exists |
| E | `write_cf_cap_scale()` | per pixel, mean CF of the density-corrected hourly WindTopo series (row blocks, the NetCDF is never loaded whole), compressed with threshold 0.25 and cap `cf_cap`; `cf_cap_scale` = compressed / original mean CF (0 to 1). Band 2 holds the mean CF before the compression. Recomputed when the tags of the file (cap, threshold, hub height, turbine type) differ from the settings |

---

### Stage 1 — Downscaling and bias correction (`climate_to_nexus/downscaling.py`)

Interpolates the 3-hourly model wind (~11 km) to hourly, downscales it to the WindTopo grid (~265 m) and corrects it to the WindTopo distribution with pooled percentile QDM; the method is explained in [Downscaling Method](#4-downscaling-method). Writes one file per RCP and climate year.

| Step | Function | Notes |
|------|----------|-------|
| A | `get_simulated_wind_data()` | loads the 3-hourly climate data of the climate years; raises if a year is missing in the file |
| B | `interpolate_to_hourly()` | cubic spline to hourly; negative overshoots are set to 0; writes `wind_simp_1h_{rcp}.nc` |
| C | `build_pooled_simh()` | hourly model reference pooled over `reference_years` (years missing in the file, e.g. 2017, are skipped) |
| D | `get_pixel_cell_mapping()` | valid WindTopo pixels and the nearest model cell of each (KDTree on lat/lon), once per RCP |
| E | `apply_pooled_percentile_qdm()` | correction per pixel with `n_percentiles` levels and constant tails; one climate year at a time to limit RAM |
| F | `write_downscaled_year()` | writes the corrected wind on the full WindTopo grid (NaN outside the valid pixels) |

---

### Stage 1.1 — Downscaling validation (`climate_to_nexus/downscaling_validation.py`)

Optional stage that evaluates the bias correction. It computes temporal means of the simulated, corrected and observed wind fields and writes them, together with annual mean rasters at ~265 m, summary statistics and a wind speed histogram, to `downscaling_validation_dir`. Toggle with `downscaling_validation = true`.

| Step | Function | Notes |
|------|----------|-------|
| A | `_save_means_diagnostic()` | temporal means of simp / bias-corrected / obs as a NetCDF for per-pixel comparison |
| B | `_save_annual_mean_diagnostics()` | annual mean TIF, resampled TIF, summary stats CSV and wind speed histogram |

---

### Stage 2 — Capacity factors (`climate_to_nexus/capacity_factors.py`)

Reads the bias-corrected wind speed NetCDFs and applies a **turbine power curve** to produce hourly capacity factor profiles (0–1) for every grid cell at ~265 m resolution. The power curve of each pixel is corrected to the air density at its hub altitude (DEM elevation + 100 m, standard atmosphere), and the hourly CF is multiplied by the `cf_cap_scale` of the pixel. One file per RCP and climate year goes to `wind_capacity_factor_dir/temp/`; Stages 3 and 4 read the years together.

| Function | Purpose |
|----------|---------|
| `compute_smooth_power_curve(turbine_type)` | reads the stored manufacturer curve, normalises to 0–1, smooths with turbulence intensity (σ = 0.1246, Knorr 2016) |
| `write_capacity_factor_year(...)` | converts one downscaled file to a capacity factor file; skipped if it exists with the same settings (turbine type, cap, threshold, hub height) |
| `compute_wind_power_at_altitude(wind_speed, altitude_m, cf_cap_scale, power_curve, ...)` | maps wind speed to CF by table lookup with Dask `map_blocks`, with the windpowerlib density-corrected curve of each 25 m altitude class; 0 below cut-in and above cut-out; multiplies by `cf_cap_scale` |
| `read_capacity_factors(config, rcp)` | opens the climate years of one RCP together; raises if a year is missing or the files are for another turbine type |

---

### Stage 3 — Turbine placement (`climate_to_nexus/turbine_placement.py`)

Places the turbines per mask as described in [Turbine Placement](#5-turbine-placement). The mean CF TIF of each RCP is computed from the hourly CF (cached), resampled to the mask resolution and averaged over the RCPs; the placement runs on that average.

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

## 8. Data Sources

| Data | Source |
|------|--------|
| Climate wind speed | CNRM-ALADIN63 / CNRM-CERFACS-CNRM-CM5 and HadREM3-GA7-05 / MOHC-HadGEM2-ES, variable `wind100m`, 3-hourly |
| Historical wind observations | WIND-TOPO — [Dujardin et al. 2021](https://doi.org/10.1016/j.apenergy.2021.117303), [GitHub](https://github.com/duduclx/wind-topo) |
| Elevation | Copernicus DEM GLO-30 (30 m), tiles from the public AWS bucket `copernicus-dem-30m`, stored in `data/1_inputs/dem/copernicus_glo30/` |
| Turbine power curves | OpenEnergy database turbine library via windpowerlib 0.2.2, copied on 2026-10-23 |
| Biodiversity / landscape masks | Speed2Zero project |
| Municipality shapefile | Swiss Federal Office |
| Strategic grid (strgrid) | Nexus-E framework (`nexus-e-framework` repo) |
| Cost data | Nexus-E framework (`update_inv_costs/cost_data`) |

---

## 9. Important Notes

- **Wind speed must be at 100 m.** No height extrapolation is applied. `extrapolate_wind_speed()` in `climate_to_nexus/power_curves.py` can be used if your input is at a different height.
- **Units:** wind speed in m/s; capacity factors are 0–1 (normalised, not MW); `profiles.csv` values are in MWh (CF × installed capacity in MW).
- **Skipping stages.** Set the `[run]` flags of stages whose outputs already exist to `false`. Within a stage, cached files are reused only if they were made with the same settings (see [Data Structure](#6-data-structure)).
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
| `downscaling.py`, `turbine_placement.py`, `node_aggregation.py`, `nexuse_export.py`, `run_pipeline.py` | Jara Späte, Power Systems Laboratory, ETH Zurich / Speed2Zero |
| `capacity_factors.py`, `power_curves.py` | Yann Yasser Haddad (integrated into this pipeline) |

Power Systems Laboratory, ETH Zurich, project Speed2Zero.
