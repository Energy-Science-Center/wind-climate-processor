# Refactoring plan: `s2z_climate_to_nexus`

Status (2026-10-27): branch `refactor/code-guidelines`, not pushed, `main` untouched. Phases 1 to 8 are done; Phase 9 is yours.

| Phase | State |
|---|---|
| 1 Safety net | done: small dataset (lon 7.95-8.20, lat 47.40-47.60), reference outputs `data/small/reference/c6c4b04`, comparison tool, 103 tests |
| 2 Dead code | done (D22 list kept) |
| 3 Config, constants, names | done: `climate_to_nexus` package, `PipelineConfig`, `constants.py`, glossary names, new playlist keys, file and variable names (D1-D7) |
| 4 Failures fail | done: pipeline stops at the first failed stage (exit 1); stages raise instead of skipping |
| 5 Stage restructure | mostly done: D14, D16b, D17, D20, D21, D23, D27, D9, R2, R5, R6, S2.4, S3.2, S4.2, S4.6. R8 done for the stages (Stage 1 main, Stage 1.1 shared PixelCellMapping, Stage 2 main, Stage 4 _process_rcp and NetCDF build, Stage 5 main), R12 done. Open: more dataclasses for grouped values |
| 6 Database format | done: the export writes the database format (D10), the end years come from `NEXUS_END_YEARS` (D11b), no change in nexus-e-framework (D11c and D12b dropped) |
| 7 run_analysis | `run_analysis.py`, its playlist and its README section were deleted (D30); the wind atlas script stays |
| 8 README | facts updated; detail sections to be agreed (write-readme skill) |
| 9 Full run | for you |

Verification of the last small run (commit 21f1be2) against the reference, relative tolerance 1e-9: capacity factors, placements, node profiles, profiles.csv and gens.csv identical. Differences only where intended: clipped negative wind speeds (D27; 164 and 210 of 1,473,024 hourly model values, no effect on CF because these hours are below cut-in), removed files (merged CF, hourly reference year), renamed files and variables, cache attributes, nexus-e bin labels.
Based on `CODE_REVIEW.md` (point IDs such as `S4.2` refer to it), plus two points added since:

- **Export writes the final database format directly**, instead of writing the historic names and
  renaming them with a copy of `upload_res_data/column_map.py`.
- **Stage 2 per-year CF files** replace the merged file and live in a folder marked as temporary
  (D14).

## Ground rules

1. **Never run on the full data.** Every trial run uses the small cropped dataset (Phase 1) or
   synthetic arrays in unit tests. The full run (Phase 9) is done by you, not by Claude.
2. **Tests before changes.** First record what the current code produces on the small dataset
   ("reference outputs"). After every step the new code must give the same numbers, unless a decision
   below changes them on purpose. Such changes get their own commit, with before and after values
   (unit, area, what a % refers to).
3. **One step, one commit.** Each fix is shown to you (diff and commit message) before it is
   committed.
4. **No output is overwritten.** Small-run outputs go to their own folder; production outputs from
   `2026-09-23` stay untouched.
5. **One branch** for the whole refactoring (D29), `refactor/code-guidelines`.

---

## 1. Phases

| Phase | What | Changes results? |
|---|---|---|
| 0 | Settle the open decisions (section 3) | no |
| 1 | Safety net: small dataset, reference outputs, pytest setup, first unit tests | no |
| 2 | Delete dead code (R7), keeping everything listed under D22 | no |
| 3 | One config dataclass, one constants module, names from the glossary (D1), package layout (D3), TOML keys (D6) | no (only names) |
| 4 | Make failures fail (D19) | only when data was missing |
| 5 | Restructure stage by stage, in pipeline order: split long functions, remove duplicated processes, cache checks (D20), Stage 2 per-year files (D14), only combined placement (D23), Stage 4 node assignment (D24) | only where decided (D27) |
| 6 | Export writes the database format directly, with column names and cost data from `nexus-e-framework` (D10 to D15) | names and format only |
| 7 | `run_analysis.py` and side scripts (keep all, D22) | analysis outputs only |
| 8 | README; every function gets a correct docstring (D26) | no |
| 9 | Full run on the server, by you | final check |

### Phase 1: safety net, and how loading stays small

Building the small dataset must not load the big files. The builder therefore:

- opens every input lazily (`xr.open_dataset(..., chunks=...)` or `rioxarray` windowed reads),
- selects the region with index slices **before** any `.load()`, so only the chunks that overlap the
  region are read from disk,
- writes each cropped input once to `data/small/1_inputs/...` with the region and source file in the
  attributes.

The small dataset is itself the cache: it is built once and reused by every later test run. If the
source files or the region change, it is rebuilt explicitly. Only the true external inputs are
cropped: the climate NetCDFs (11 km), the WindTopo NetCDF, the WindTopo mask and the placement masks.
Everything after that (downscaled wind, CF, placement, node files, export) is produced by running the
pipeline on the small inputs. The biggest read is the WindTopo NetCDF region. I estimate this at well
under 1 GB in memory, but I will check the chunk layout of the file first and report the expected
size before running anything. If you prefer, you run the builder yourself.

Then:

- `modules_playlist/run_pipeline_small.toml` points to the small inputs and writes to `data/small/`.
- The **current** code runs once on the small data; its outputs are stored as reference outputs
  (outside git, in a folder named after the commit).
- A comparison script checks, per stage, the new outputs against the reference outputs.
- `tests/` with pytest and the unit tests from `CODE_REVIEW.md` section 7, written against the
  current behaviour.

---

## 2. Decided

| ID | Decision |
|---|---|
| D1 | Glossary as below, with `cf_bin` (not `cf_class`) |
| D2 | `obs`, `simh`, `simp` only inside the downscaling module, defined once; elsewhere `observed`, `model_reference`, `model_target` |
| D3 | Package `climate_to_nexus/` with one module per stage (names below) |
| D4 | Output file names renamed as below; `wind_nexus_*.csv` is kept (renamed, not deleted) |
| D5 | Data folders stay as they are now |
| D6 | TOML keys in snake_case named after the effect; the `strgird{year}` folders are renamed to `strgrid{year}` |
| D7 | Guideline prefixes, plus domain verbs (`downscale_`, `place_turbines`, `aggregate_by_node`) |
| D8 | Generator name `CH_RES_Wind_Cd1_cat{n}_{node_id}` stays, defined once as a constant with a comment |
| D9 | Labels `cat1` (CF >= 0.30) to `cat5` (CF < 0.15) stay; edges and labels defined once; one cut rule (lower edge included) |
| D10 | `historic-upload-format` is dropped |
| D11 | The export writes exactly what the database needs (database names, Pmin, ASCII text, `_Cd1` already in the name); the uploader only reads it. Pathway years: see open point D11b |
| D12 | Column names stay in this repository's copy of `column_map.py` (changed from the import, see D12b) |
| D13 | Extra columns (`SUM`, `MAX`, `MIN`, `AVG`, `Std Dev`, separator columns) stay |
| D14 | No merged CF file. Stages 3 and 4 open the per-year files together. The per-year files are written to a folder named `temp`, and the README says it can be deleted after a run; the user deletes it, the code does not |
| D15 | Cost data is read from the folder set in the TOML key `costs.data_dir` |
| D16 | Turbine capacity is one TOML key, read by every stage |
| D17 | Power curves are stored as CSV in the repository and read from there (no download) |
| D18 | `year_map` only in `run_pipeline.toml` (rcp26: 2030, 2039, 2052; rcp85: 2032, 2039, 2051); the analysis script was deleted (D30) |
| D19 | Missing data is an error: missing years, turbines without node, missing cost data, NaN profiles (see D27b), gens without profiles, a mask without turbines |
| D20 | Keep "skip if the file exists", store the deciding settings as attributes and raise on a mismatch; one `overwrite` setting |
| D21 | Only `pooled_percentile_qdm` in the pipeline; the other four methods and `test_downscaling_region.py` move to `experiments/` |
| D22 | Nothing from the D22 list is deleted now (wind atlas, dashboard, `wind_nexus_*.csv`, side scripts, data files, QGIS project); revisit at the end |
| D23 | Only combined placement; the per-RCP placement mode is removed |
| D25 | Stays a standalone repository with its own entry point |
| D26 | Docstring format stays mixed, but every function gets a docstring that matches the code |
| D29 | One branch for everything |
| D30 | `run_analysis.py`, `modules_playlist/run_analysis.toml` and README section 7 are deleted (2026-10-27, user decision: the review is finished, A.5, A.6, A.8 stay open); `wind_capacity_factor_atlas.py` stays. The key `analysis_output_dir` was removed |
| D11b | The export writes the end years with the nexus-e pathway rule (2030 to 2039, 2040 to 2049, 2050 to 2100), kept as `NEXUS_END_YEARS` in `constants.py` |
| D12b | DROPPED (2026-10-27): the export keeps its own copy of `column_map.py`; no `nexus-e-framework` install, no changes in that repository. The `strgird` to `strgrid` rename was done by the user in `H:epos
exus-e-framework` |
| D24 | Stage 4 keeps writing the node column into the GeoJSON. A turbine without node still raises at aggregation (D19) |
| D27c | The analyses use the same power curve as the pipeline |
| D16b | The run raises if the TOML turbine capacity differs from the rated power of the chosen curve |
| Phase 2 | "Nothing is deleted" covers only the D22 list; the unused code inside the modules (R7) is deleted |
| D27b | A NaN profile is an error (D19). Checked: none occurred in the 2026-09-23 production run (no "ALL-NaN" and no "not assigned to any node" warning in `logs/2026-09-23_downscaling.log`). Stage 4 will log turbines in and turbines grouped |
| D11c | DROPPED (2026-10-27): no changes in `nexus-e-framework`. The export file format was checked against the uploader's file steps (`prepare_data_profiles`, `select_wind_categories`, `prepare_pathway_data`) with a throwaway script, outside git; the database inserts were not run |
| Bins | CF bins stay per RCP in combined placement (intended: a windier or calmer climate year moves turbines between bins). Not changed |
| Overlap | Names and constants follow `nexus-e-framework/WIND_REVIEW_PLAN.md` where the concepts are the same |

### D1. Glossary

| Concept | Names in use today | Name |
|---|---|---|
| Year in the Nexus-E model (2030, 2040, 2050) | `nexus_year`, `nominal_year`, `ny`, `nexus_yr`, `year`, `start_year` | `nexus_year` |
| Climate model year used for a Nexus year | `source_year`, `zarr_yr`, `actual_year`, `sy`, `src_year`, `target_years` | `climate_year` |
| Climate model years used as QDM reference | `ref_year`, `simh_years` | `reference_years` |
| Year of the WindTopo observations (2016) | `2016`, `YEAR`, `EXTRA_YEAR` | `observation_year` |
| Climate scenario | `rcp`, `climate_scenario`, `scenario`, `scenarios` | `rcp` / `rcps` |
| Placement mask | `mask_name`, `placement_name`, `dataset_name`, `base_name`, `mask` | `mask_name` |
| Grid node | `node_id`, `node`, `NodeId`, `node_{strgrid}` | `node_id` (database names only at the export) |
| Capacity factor bin | `bin`, `cf_bin`, `cat`, `cf_range`, `category` | `cf_bin` |
| Wind speed variable in NetCDFs | `wind100m`, `historical_wind_speed`, `wind_obs` | `wind_speed_100m` |
| Capacity factor variable in NetCDFs | the turbine name, e.g. `E-92_2350` | `capacity_factor` (turbine as attribute) |
| Turbine | `turbine_type`, `turbine`, `var_name` | `turbine_type` |
| Grid version | `strgrid`, `strgird` | `strgrid` |

### D3. Modules

`observations.py` (Stage 0), `downscaling.py` (1), `downscaling_validation.py` (1.1),
`capacity_factors.py` (2), `turbine_placement.py` (3), `node_aggregation.py` (4),
`nexuse_export.py` (5), plus `config.py`, `constants.py`, `power_curves.py`. Entry point stays
`python run_pipeline.py`.

### D4. Output file names

| Today | New |
|---|---|
| `wind_speed_100m_downscaled_{rcp}_{year}.nc` | unchanged |
| `wind_power_{rcp}_{year}.nc` (per year) and `wind_power_{rcp}.nc` (merged) | `temp/capacity_factor_{rcp}_{climate_year}.nc`, no merged file (D14) |
| `climate_cf_mean_{rcp}.tif`, `..._resampled.tif`, `..._combined_resampled.tif` | `capacity_factor_mean_{rcp}.tif`, `capacity_factor_mean_{rcp}_mask_grid.tif`, `capacity_factor_mean_combined_mask_grid.tif` |
| `node_dict_combined_{mask}_{rcp}.nc` | `node_profiles_{mask}_{rcp}.nc` |
| `wind_nexus_combined_{mask}_{rcp}.csv` | `node_profiles_{mask}_{rcp}.csv` (kept, D22) |

---
