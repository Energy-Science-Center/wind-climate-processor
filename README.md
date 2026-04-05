# s2z_climate_to_nexus

Converts coarse-grid climate model wind speeds into Nexus-E-ready `gens.csv` and `profiles.csv` files.
The full pipeline runs in five sequential stages, all driven by a **single entry point**: `run_pipeline.py`.

---

## 1. Quick Start

Enable the stages you want to run in `modules_playlist/run_pipeline.toml`:

```toml
[run]
downscale_wind         = true    # Stage 1: QDM bias correction
compute_wind_power     = true    # Stage 2: power curve → capacity factors
wind_turbine_placement = false   # Stage 3: place turbines on masks
wind_node_nc           = false   # Stage 4: aggregate to node-level NetCDF
export_nexuse_files    = false   # Stage 5: export gens.csv + profiles.csv
```

Set the shared processing parameters:

```toml
[processing]
scenarios    = ["rcp26"]          # RCP scenarios — e.g. ["rcp26", "rcp85"]
target_years = [2030, 2040, 2050] # future years for Stage 1 downscaling
strgrid      = "strgrid2017"      # options: strgrid2017 | strgrid2040
placement_masks = ["CH3Div_pa_current_adjusted__Wind_Szenario3"]
```

Then run from the repo root:

```bash
python run_pipeline.py
```

Stages 3–5 depend on the outputs of the preceding stage. If an earlier stage fails, dependent stages are skipped automatically.

---

## 2. Pipeline

```
Stage 1  wind_bias_correction      Climate NetCDF (3-hourly, 11 km)
                                   + Historical GeoTIFFs (6-hourly, ~5 km)
                                         ↓ QDM bias correction
                                   wind_speed_100m_downscaled_{rcp}.nc

Stage 2  wind_capacity_factors     Bias-corrected NetCDFs
                                         ↓ turbine power curve (E-92/2350)
                                   wind_power_{rcp}.nc (hourly CF, ~250 m grid)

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

## 3. Stage Details

### Stage 1 — Bias correction (`wind_bias_correction.py`)

Config: `modules_playlist/climate_wind_downscaling.toml`

Takes 3-hourly climate model wind speeds at 100 m on a coarse regional grid (~11 km) and corrects
them to match the statistical distribution of high-resolution historical observations
using **Quantile Delta Mapping (QDM)**.

**Pipeline steps:**

| Step | Function | Output file |
|------|----------|-------------|
| A | `get_simulated_wind_data()` | (in memory) |
| B | `interpolate_to_hourly()` | `wind_simh_1h_{rcp}.nc`, `wind_simp_1h_{rcp}.nc` |
| C | `extract_historical_wind_data()` | `WindTopo_windspeed_100m_res5x.nc` |
| D | `apply_delta_quantile_mapping()` | `wind_speed_100m_downscaled_{rcp}.nc` ← final output |

Steps B and C write intermediate NetCDFs and are skipped on re-runs if files already exist.

**Key config parameters:**

```toml
[processing]
rcp          = "rcp85"    # options: rcp26 | rcp85
ref_year     = 2016       # climate model year used as historical baseline
target_years = [2030]     # future years to bias-correct
n_quantiles  = 100        # number of quantiles for QDM
```

**Inputs:**

| Input | Description |
|-------|-------------|
| `data/1_inputs/climate_wind/wind_speed_3h_11km/wind100m_CNRM-ALADIN63_.._{rcp}.nc` | Climate model wind at 100 m, variable `wind100m`, 3-hourly |
| `data/1_inputs/historical/historical/WindTopo_windspeed_100m_res5x/*.tif` | Historical wind GeoTIFFs, 6-band (6 hourly values per file) |

---

### Stage 2 — Wind power conversion (`wind_capacity_factors.py`)

Config: `modules_playlist/compute_wind_power.toml`

Reads bias-corrected wind speed NetCDFs and applies a **turbine power curve** to produce
hourly capacity factor profiles (0–1) for every grid cell at ~250 m resolution.

**Key library: `wind.py` (from `cordex2energy`)**

| Function | Purpose |
|----------|---------|
| `compute_smooth_power_curve(turbine_type)` | Fetches manufacturer curve from windpowerlib, normalises to 0–1, smooths with turbulence intensity (σ = 0.1246, Knorr 2016) |
| `compute_wind_power(wind_speed, power_curve)` | Table lookup: maps wind speed → CF, Dask `map_blocks` for parallelism |

Default turbine: **E-92/2350** (2.35 MW Enercon).

**Output:** `data/1_inputs/climate_wind/capacity_factor_1h_250m/wind_power_{rcp}.nc`

---

### Stage 3 — Turbine placement (`wind_turbine_placement.py`)

Config: `modules_playlist/wind_turbine_placement.toml`

Places turbines on each combined mask TIF using the climate mean capacity factor raster. One run per mask × RCP combination.

**Placement algorithm:**
1. Candidate pixels = mask value 1, intersected with WindTopo extent
2. Discard pixels below `placement_cf_threshold` (default 0.12)
3. Sort remaining pixels by CF descending
4. Greedy acceptance: turbine placed only if ≥ `placement_distance_threshold_m` (default 500 m) from all already-placed turbines (KDTree)

**Output per mask × RCP:**

- `data/3_final_files/wind/turbine_placement/geojson/turbine_placement_{mask}_{rcp}.geojson` — one point per turbine with `cf_value`, `municipality`, `mask`
- `data/2_intermediate_files/wind/turbine_placement/validation/` — per-mask Excel summary (N, CF mean/min/max, P_MW, E_GWh per municipality)
- `data/2_intermediate_files/wind/climate_cf_mean/{rcp}_mean_cf.tif` — mean CF raster (computed once, reused on subsequent runs)

---

### Stage 4 — Node aggregation (`wind_node_nc.py`)

Config: `modules_playlist/wind_node_nc.toml`

Aggregates turbine placements from Stage 3 into node-level NetCDF files for each Nexus-E scenario year.

**Profile assignment.** For each turbine, the script matches it to a CF time series from the climate capacity factor NC at the nearest grid cell (KDTree). Profiles are extracted in bulk per unique cell for efficiency.

**Aggregation.** Turbines are grouped by `(node, CF bin)`. CF bin edges:

```
[0, 0.15, 0.2, 0.25, 0.3, 1]  →  cat5 | cat4 | cat3 | cat2 | cat1
```

Within each group, hourly profiles are averaged with turbine-count weights and total capacity (MW) is summed.

**Year mapping** — maps each Nexus-E target year to the available year in the CF NetCDF:

```toml
[year_map.rcp26]
"2030" = 2030
"2040" = 2039
"2050" = 2050
```

**Performance knobs** (for the PSL server):

```toml
[performance]
available_ram_gb = 400   # load full year slices into RAM for fast numpy indexing
dask_threads     = 36    # 2× Xeon Gold 6154, 36 physical cores
```

**Output:** `data/3_final_files/wind/wind_node_nc/node_dict_{mask}_{rcp}_{nexus_year}.nc`

NetCDF schema (dims: `node × bin × time`): `N`, `P`, `CF_mean`, `E_ann`, `hourly_profile`.

Set `create_summary = true` to generate a cross-scenario Excel and stacked bar plots in `data/2_intermediate_files/wind/node_nc_validation/`.

---

### Stage 5 — Nexus-E export (`export_nexuse_files.py`)

Config: `modules_playlist/wind_node_nc_to_nexus_csv.toml`

Converts all node-level NetCDF files from Stage 4 into the two CSV files Nexus-E needs.

**profiles.csv** — one column per `(node, bin)` with non-zero capacity, scaled to MWh. Profile names follow `CH_RES_Wind_Cd1_cat{cat}_{index}`. Leap day removed (8784 → 8760 h).

**gens.csv** — one row per generator per target year. Metadata from `gensTemplate.csv`. Node codes looked up from `nodeCodes_{strgrid}.xlsx`. Annualised investment and fixed O&M costs read from cost data CSVs using WACC and lifetime per technology.

**Key config parameters:**

```toml
[processing]
strgrid = "strgrid2040"

[costs]
cost_scenario = "Reference"   # Low | Reference | High
```

**Output per NC file:** `data/3_final_files/nexuse/wind/{nc_stem}/profiles.csv` + `gens.csv`

---

## 4. Output Structure

```
data/
  1_inputs/climate_wind/
    wind_speed_3h_11km/
      wind100m_CNRM-ALADIN63_.._{rcp}.nc        ← raw climate input
    historical_high_temporal_spatial_resolution/
      wind_simh_1h_{rcp}.nc                     ← Stage 1 intermediate
      wind_simp_1h_{rcp}.nc                     ← Stage 1 intermediate
      WindTopo_windspeed_100m_res5x.nc           ← Stage 1 intermediate
    downscaled_data/
      wind_speed_100m_downscaled_{rcp}.nc        ← Stage 1 output
    capacity_factor_1h_250m/
      wind_power_{rcp}.nc                        ← Stage 2 output

  2_intermediate_files/wind/
    climate_cf_mean/
      {rcp}_mean_cf.tif                          ← Stage 3 (cached)
    turbine_placement/validation/
      validation_{mask}_{rcp}.xlsx
    node_nc_validation/
      validation_matching_{mask}_{rcp}_{year}.xlsx
      summary_all_datasets_{timestamp}.xlsx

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

---

## 5. Configuration Files

| File | Controls |
|------|---------|
| `modules_playlist/run_pipeline.toml` | Which stages run, shared `[processing]` and `[paths]` overrides |
| `modules_playlist/climate_wind_downscaling.toml` | Stage 1 paths, RCP, ref year, target years, n_quantiles |
| `modules_playlist/compute_wind_power.toml` | Stage 2 paths, turbine type |
| `modules_playlist/wind_turbine_placement.toml` | Stage 3 paths, CF threshold, distance threshold, pixel shift |
| `modules_playlist/wind_node_nc.toml` | Stage 4 paths, year_map, RAM/thread budget, strgrid |
| `modules_playlist/wind_node_nc_to_nexus_csv.toml` | Stage 5 paths, strgrid, cost scenario |

Parameters set in `run_pipeline.toml` under `[processing]` and `[paths]` are deep-merged on top of each module's own TOML — use this to avoid repeating `scenarios`, `strgrid`, and path overrides across files.

---

## 6. Important Notes

- **Wind speed must be at 100 m.** No height extrapolation is applied. Use `extrapolate_wind_speed()` from `wind.py` if your input is at a different height.
- **Units:** wind speed in m/s; capacity factor output is 0–1 (normalised, not MW); `profiles.csv` values are in MWh (CF × installed capacity MW).
- **Skipping stages.** Intermediate files are checked for existence before recomputing — set the relevant `[run]` flags to `false` to skip stages whose outputs already exist.
- **`single_mask = true`** in `run_pipeline.toml` picks the first `.tif` in `placement_masks_dir` and propagates it through all stages automatically.
- **Year source override.** If a zarr/NC year has missing data, override the mapping in `run_pipeline.toml`:
  ```toml
  [year_source_override.rcp26]
  "2050" = 2030   # use 2030 data for nexus year 2050
  ```

---

## 7. Data Sources

| Data | Source |
|------|--------|
| Climate wind speed | CNRM-ALADIN63 / CNRM-CERFACS-CNRM-CM5, variable `wind100m`, 3-hourly |
| Historical wind observations | WIND-TOPO — [Dujardin et al. 2021](https://doi.org/10.1016/j.apenergy.2021.117303), [GitHub](https://github.com/duduclx/wind-topo) |
| Turbine power curves | windpowerlib |
| Biodiversity / landscape masks | Speed2Zero project |
| Municipality shapefile | Swiss Federal Office |
| Strategic grid (strgrid) | Nexus-E framework (`nexus-e-framework` repo) |

---

## Author

Jara Spaete, ETH Zurich / Speed2Zero
