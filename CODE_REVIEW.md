# Review: `s2z_climate_to_nexus` (whole repository)

Reviewed against `H:\repos\code-guidelines\code_review_guidelines.md`.
Branch `main`, commit `1068b3a` plus the uncommitted change in `modules_playlist/run_pipeline.toml`
(`strgrid2017`, `wind_node_nc = true`). 14 Python files, about 7,360 lines. The code was read, not
run. Three facts were checked on disk: the strgrid folder names, the cost CSVs in the local
`nexus-e-framework` checkout, and the time axis of the rcp26 climate file (calendar and steps per
year only, no data loaded).

Severity follows the guidelines: **worth flagging** (correctness, silent data loss, values that can
drift), **medium** (design, duplication, naming, type hints), **nit** (style, wording). Where a
point has no effect today, this is said.

This is not a merge request, so there are no ready-to-paste review comments. Each point has an ID
(for example `S4.2` = Stage 4, point 2) so it can become an issue.

## Contents

1. Overall
2. What is good
3. Suggested order of work
4. Points that apply to the whole repository (R1 to R12)
5. Points per file, in pipeline order
6. README against the code
7. Tests

---

## 1. Overall

The pipeline does real, careful work. The heavy steps are memory-aware and the core numerics
(power-curve lookup, pooled percentile QDM, cell deduplication in Stage 4) are vectorised. The
README is long and helpful. Stage 5 already uses the pattern the guidelines want: it collects
failures per file and raises at the end.

The main problems, in order of importance:

- **A failed run can look like a successful one.** `run_pipeline.py` catches every exception, logs
  it and exits with code 0. Inside the stages, many "warn and continue" branches drop a year, a
  turbine group or a generator row without stopping the run. Together they form a chain: a year
  that fails in Stage 1 is skipped in Stage 2, dropped in Stage 4 and missing in `gens.csv`, and
  every step reports success (R1).
- **Values that must agree are written in several places.** The turbine capacity (2.35 MW) is
  hard-coded in three modules and not tied to `turbine_type`. There are two different `year_map`
  tables, two copies of the bounding-box code that Stage 4 relies on, and file name patterns in up
  to ten places (R2).
- **Settings are hidden in the code.** Many keys are read with a default but are not in the TOML,
  the README names some of them differently, and several modules refer to TOML files that no longer
  exist (R3).
- **Caches are reused without checking that they still match the settings.** Changing the turbine
  type, the reference year or the RCP list can silently reuse results computed with the old value
  (R10).
- **There are no tests**, and the code is not yet split so that the computation can be tested on its
  own (section 7).
- **A lot of dead code and duplicated processes**, mainly in Stage 1 (an old, broken observation
  path), Stage 4 (two near-identical RCP functions) and `run_analysis.py`.

Two things currently stop or distort a run:

- Stage 5 will fail with a `KeyError`. The cost data in the configured folder still has the old
  column name (S5.1).
- `run_analysis.toml` maps the Nexus years to different source years than `run_pipeline.toml`
  (A.1).

## 2. What is good

- **One entry point and one TOML** for the pipeline, with stage toggles and a dependency check
  between stages.
- **Outputs are kept apart** by method and date subfolders in the TOML, and Stage 4/5 add a strgrid
  subfolder so runs on different grids never overwrite each other.
- **Many checks fail loudly:** missing strgrid files, missing templates, missing cost rows, profile
  length not 8760, ambiguous Pmin columns, no TIFs found in Stage 0, missing masks in Stage 3.
- **Stage 5 collects per-file failures and raises at the end** (`export_nexuse_files.py:709-713`).
  This is the pattern to copy into the other stages.
- **Memory-aware processing:** one year per file in Stage 1 and 2, only valid pixels are stacked,
  pooled QDM runs in blocks, Stage 4 extracts each grid cell once and shares it between turbines.
- **Vectorised core numerics:** `compute_wind_power` is a table lookup over Dask blocks;
  `apply_pooled_percentile_qdm` computes per coarse cell and only `Q_obs` per pixel.
- **Distances for turbine spacing are in metres** (projected to EPSG:2056 before the KDTree,
  `wind_turbine_placement.py:564-568`).
- **The pooled QDM docstring** states the formula and the reference (Cannon et al. 2015).
- **Units are written into the Stage 4 NetCDF attributes** (`wind_node_nc.py:816-823`).
- **The README** documents stages, run times, RAM needs, data layout and units.

## 3. Suggested order of work

The list is long. This order gives the most safety for the least work:

1. **Make failures fail** (R1, S1.1, S2.1, S4.1, S4.3, S5.3, S5.4). Small changes, largest effect:
   after this, a run that finishes is a run that is complete.
2. **Fix what breaks or distorts the current run:** cost data column (S5.1), `year_map` in
   `run_analysis.toml` (A.1), diagnostics folder (A.2).
3. **Turbine capacity from one place** (R2, first bullet).
4. **Write tests for the pure functions** listed in section 7, before refactoring anything.
5. **Delete dead code** (R7). Cheap, and it shrinks what the later steps have to touch.
6. **One config dataclass and one constants module** (R2, R3, R4).
7. **Remove duplicated processes and split long functions** (R8, R9, S4.5).
8. **Update the README** (section 6).

---

## 4. Points that apply to the whole repository

### Worth flagging

**R1. A failed run reports success; many stages warn and continue** (section 2, top priority 2).

- `run_pipeline.py:80-90` catches every exception in a stage, logs it and returns `False`. The
  script then logs `PIPELINE FINISHED WITH ERRORS` but ends normally, with exit code 0. A scheduler,
  a shell script or a person who only looks at the exit code sees success.
- Inside the stages, missing data is often logged and skipped. The run still finishes:

  | Where | What is dropped |
  |---|---|
  | `wind_bias_correction.py:489-491`, `538-540`, `965-971` | a whole downscaled year (exception caught, `None` returned, "failed" printed) |
  | `wind_capacity_factors.py:105-107` | a whole CF year when its input is missing |
  | `wind_node_nc.py:297-302`, `423-424` | a Nexus year whose source year is not in the CF file (silent in combined mode) |
  | `wind_node_nc.py:250-259`, `395-401` | a whole RCP when the placement folder or GeoJSONs are missing |
  | `wind_node_nc.py:701-702` | turbines without node or without CF bin |
  | `wind_turbine_placement.py:524-531` | a mask with no valid cells or no turbines |
  | `export_nexuse_files.py:359-362` | a (node, bin) group with capacity but an all-NaN or all-zero profile |
  | `export_nexuse_files.py:432-437` | a gens row, while its profile is still written |
  | `export_nexuse_files.py:193-200`, `202`, `253-264` | missing cost parameters, replaced by defaults |

- Fix: stop the pipeline at the first failed stage and end with `sys.exit(1)`. Since every later
  stage depends on the earlier ones, continuing gives no benefit. In the stages, replace "log and
  skip" with `raise`. Where a skip is a real modelling choice, raise on it anyway, or log how much
  was dropped in MW and MWh so it can be checked (see the per-file points).

**R2. Values defined in several places that can drift** (section 4, top priority 6).

- **Turbine capacity 2.35 MW** is hard-coded in `wind_turbine_placement.py:581` and `:624`,
  `wind_node_nc.py:185` and `run_analysis.py:38`. It is not in the TOML. The power curve, however,
  follows `processing.turbine_type`. If someone sets `turbine_type = "V112/3300"`, the CF profiles
  are for a 3.3 MW turbine but `P` in `gens.csv` still counts 2.35 MW per turbine. The capacity
  should come from the turbine type (windpowerlib has `nominal_power`) or from one TOML key that all
  stages read.
- **CF bin edges and labels** are defined in `wind_node_nc.py:174-178` and again in
  `wind_turbine_placement.py:103-106`. The two modules even cut differently: `right=True` in Stage 3
  (`:661`), `right=False` in Stage 4 (`:607`), so a value of exactly 0.15 lands in different bins.
  `run_analysis.py:864` and `:971` use a third set (starting at 0.12). Stage 5 parses the labels
  back from strings (`export_nexuse_files.py:372`).
- **`year_map`** exists in `run_pipeline.toml` and `run_analysis.toml` with different values (see
  A.1). The `wind_node_nc.py` docstring (`:17-19`) lists a third version.
- **The Switzerland bounding box** is computed by two copies of `_get_windtopo_bounds`
  (`wind_turbine_placement.py:236-258`, `wind_node_nc.py:508-518`). Stage 4 depends on both copies
  giving exactly the same grid (see S4.2).
- **`_resolve_strgrid_paths`** is copied in `wind_node_nc.py:89-147` and
  `export_nexuse_files.py:114-172`; the copies differ only in the output keys.
- **File name patterns:** the climate NetCDF name appears in `wind_bias_correction.py:55`, `:603`,
  `run_analysis.py:195`, `:460`, `:464`, `:1266` and `test_downscaling_region.py:57`. The WindTopo
  NetCDF name `WindTopo_windspeed_100m_res5x.nc` appears in about ten places. `wind_power_{rcp}.nc`
  and `climate_cf_mean_{rcp}.tif` are each built in three modules.
- **Small helpers copied into every module:** `_deep_merge` (7 copies), the `tomllib`/`tomli`
  fallback (9), the 29 February filter (`_drop_feb29` and 5 inline versions), the special-character
  sanitising (`export_nexuse_files.py:51-75` and `column_map.py:134-154`, which behave differently:
  only `column_map` removes the remaining non-ASCII characters).
- Fix: one `constants.py` for fixed values and file name patterns (as functions, for example
  `get_cf_file_name(rcp)`), one helpers module for the shared functions, and the user-facing values
  in the TOML.

### Medium

**R3. Settings are hidden in the code** (section 4).

- Every stage reads its settings with `.get(key, default)`, so each default lives in the module
  that reads it. Some defaults disagree with the README or the TOML. For example,
  `downscaling_method` defaults to `"delta_method"` in the code (`wind_bias_correction.py:738`), to
  `quantile_delta_mapping` in the README (`README.md:79`), and is `pooled_percentile_qdm` in the
  TOML. Default paths in `wind_bias_correction.py:740-744` point to folders that do not exist.
- Keys the code reads that are not in the TOML or the README: `CF_threshold`,
  `distance_threshold_m`, `turbine_capacity_MW`, `temporal_mean_chunk_size`, `single_year`,
  `use_windtopo_data_mask` (read from `[paths]`), `wind_atlas_cf_tif`, `cf_bins`, `winter`,
  `end_years`, `costs.technology`, `costs.size`, `costs.ic_lookup`, `module.log_level`.
- A TOML key the code never reads: `paths.wind_speed_1h_11km_dir`.
- Modules refer to TOML files that no longer exist (`export_nexuse_files.py:21`, `:595`;
  `wind_node_nc.py:36`; `wind_turbine_placement.py:33`; `windtopo_nc_mean.py:20`;
  `wind_bias_correction.py:724`). In `export_nexuse_files.py:93-97` a missing file silently gives
  `{}`.
- Settings are validated late or not at all. An unknown `downscaling_method` fails only after the
  observations are loaded (`wind_bias_correction.py:937`). A typo in `output_format` silently
  writes the historic format (`export_nexuse_files.py:573`, `:579`).
- Fix: load the TOML once in `run_pipeline.py` into a frozen config dataclass (section 3.4) with
  typed fields and no hidden defaults. Validate it at the start (enum for the downscaling method,
  required paths exist) and pass it to every stage. `output_format` has exactly two values, so per
  section 4 it becomes a boolean such as `write_db_format`.

**R4. All stages share and change one mutable config dict** (section 2).

`run_pipeline.py` passes the same `overrides` dict to every stage. `_deep_merge` copies the nested
dicts by reference, so when `_resolve_strgrid_paths` appends the strgrid folder to
`config["paths"]["node_nc_dir"]`, it changes the dict that the next stage receives. The comment in
`wind_node_nc.py:142-143` knows this and makes the function idempotent. It works today, but the
result of a stage depends on which stages ran before it. Fix: give each stage its own copy, or (with
R3) a frozen config whose derived paths are properties.

**R5. Global state is changed at import or inside stages** (section 2).

- `logging.basicConfig` runs at import time in seven modules. Only the first call has an effect, so
  the log format depends on import order (`-` in some modules, `—` in others).
- `dask.config.set` changes the global Dask configuration (`wind_node_nc.py:193`, `:1010`;
  `wind_capacity_factors.py:55-57`; `run_analysis.py:400`). Use `with dask.config.set(...):`.
- `wind_capacity_factors.py:47-50` writes `OMP_NUM_THREADS` and similar variables into the process
  environment. NumPy is already imported at that point, so this probably has no effect on NumPy,
  but it stays set for every later stage.
- Stage 4 writes into the Stage 3 output files (S4.4).

**R6. `print()` instead of `logging`, and non-ASCII log messages** (section 7).

`wind_bias_correction.py` has about 50 `print` calls, `wind_capacity_factors.py` only prints, and
the two side scripts print. Log messages across the repository use `→`, `—`, `≥`, `×`, `Δ`, `°` and
`…`; the guideline asks for ASCII only.

**R7. Dead code** (section 3.3, top priority 8). Unreachable or unused code makes the files longer
and hides what actually runs:

- `wind_bias_correction.py`: the whole "Step C" path (`get_point_mapping_simulated_to_observed_new`,
  `extract_historical_wind_speed_one_file`, `extract_historical_wind_data`,
  `check_mapping_accuracy`, lines 114-390; see S1.2), `validate_data_alignment` (`:393-445`),
  `REF_HEIGTH_100`, `REF_HEIGTH_150`, `TARGET_HEIGHT_10` (`:27-29`), the commented-out prints
  (`:176-186`), the unused `ratio` computation (`:180-182`), the standalone `rcp` fallback (`:734`).
- `wind_node_nc.py`: `_save_validation_report` (`:876-924`, never called), `winter_months` (`:183`),
  the debug flag `DIAGNOSE_MISSING_PROFILES` (`:61-63`), the no-year branches in
  `_create_summary_all_datasets` (`:963-974`), the zarr fallback (`:491-493`, Stage 2 writes only
  `.nc`).
- `wind_turbine_placement.py`: `_save_validation` (`:643-649`), the unreachable fallbacks at
  `:355-357` and `:517-519`, the zarr fallback (`:296-298`).
- `wind_turbine_utils.py`: `EUROPE_TURBINES`, `EUROPE_HUB_HEIGHTS`, `CH_HUB_HEIGHTS`,
  `CUSTOM_HUB_HEIGHTS`, `compute_power_law_exponent`, `extrapolate_wind_speed`.
- `export_nexuse_files.py`: the legacy single-year branches (`:348-351`, `:525-527`, `:655-659`), the
  `years` parameter and the pass-through of `year_config` in `extract_template_values`
  (`:280-303`), the default `years=DEFAULT_COST_YEARS` (`:220`, never used).
- `run_pipeline.py`: `_deep_merge` (`:64-71`, defined but not called).
- `run_analysis.py`: the duplicated line pair `:468-471`, the leap-year branch at `:153` (see A.9),
  old file name fallbacks (`:335`, `:675`, `:914`, `:963`).
- Everywhere: the `tomli` fallback (the README requires Python 3.11, which has `tomllib`).
- Possibly unused outputs: `wind_nexus_*.csv` from Stage 4 (S4.8).

**R8. Long functions that do everything** (section 3.1, top priority 3). Each stage has one function
that reads config, builds paths, loads, computes, writes and logs:
`wind_bias_correction.main` (`:716-971`, about 255 lines), `export_nexuse_files.main` (`:594-714`),
`NodeDictClimate._process_rcp` (`:224-363`), `run_analysis.downscaling_bias_check` (`:372-708`, about
340 lines), `run_analysis.turbine_annual_wind` (`:1251-1530`). Fix: split each into read, compute
and write steps, with the compute step taking arrays and returning a dataclass. This is also what
makes the tests in section 7 possible.

**R9. Duplicated processes** (section 3.2, top priority 7).

- `wind_node_nc.py`: `_process_rcp` and `_process_rcp_combined_placement` are about 95 % identical
  and have already diverged (S4.5).
- `validate_downscaling.py:255-312` repeats the Stage 1 pixel-to-cell remap (V.1).
- `run_analysis.py` repeats the Stage 4 KDTree and year-loading helpers (`:122-160`).

**R10. Caches are reused whenever a file exists** (section 2, reproducibility).

| Cache | Reused although |
|---|---|
| Stage 0 `WindTopo_windspeed_100m_res5x.nc` (`windtopo_nc_mean.py:186`) | the TIF folder changed |
| Stage 1 `wind_simh_1h_{rcp}.nc` (`wind_bias_correction.py:765-778`) | `ref_year` changed (only target years are checked) |
| Stage 2 `wind_power_{rcp}_{year}.nc` (`wind_capacity_factors.py:99`) | `turbine_type` changed (not in the file name; see S2.2) |
| Stage 2 merged file (`:170-172`) | per-year files of other years or turbines sit in the folder (all are merged) |
| Stage 3 `climate_cf_mean_{rcp}.tif` (`wind_turbine_placement.py:390`) | `single_year` or `wind_atlas_cf_tif` changed |
| Stage 3 `climate_cf_mean_combined_resampled.tif` (`:151`) | `scenarios` changed (the name does not say which RCPs were averaged) |
| Stage 4 `node_{strgrid}` column in the GeoJSON (`wind_node_nc.py:541`) | the Voronoi shapefile changed |

The method and date subfolders in the TOML protect against most of this, but only if they are
changed by hand every time. Fix: put the deciding setting into the file name (for example the
turbine type), or store it as a NetCDF attribute and raise when it does not match.

**R11. Naming** (section 5).

- Generic names: `df`, `ds`, `da`, `data`, `result`, `row`, `rows`, `m`, `out`, `arr`, `vals`.
- One concept, several names: the year in the climate file is `source_year`, `zarr_yr`,
  `actual_year`, `sy`, `year`; the Nexus year is `nexus_year`, `nominal_year`, `ny`, `year`; the
  scenario is `rcp`, `climate_scenario`, `scenario`.
- Prefixes: functions that read files are called `_load_*`, `load_config`, `_load_toml` (should be
  `read_`); `_process_single_nc`, `process()` use `process_`; `generate_new_*`, `extract_*`; noun
  names for functions: `out_dir`, `_metrics`, `_style`, `main` in each stage.
- Log messages say "zarr" for NetCDF data (`wind_node_nc.py:284`, `:663`, `:678`).
- Module docstrings name other modules: `export_nexuse_files_climate`, `wind_node_nc_climate`,
  `wind_turbine_placement_climate`.
- `test_downscaling_region.py` is not a test (T.1).
- Domain terms are not defined in this repository: `simh`, `simp` (the README defines them, the code
  does not), `strgrid`, `Cd1` in the generator names, and several references to `s2z_BIO2NexusE`
  (section 10.2: terms defined only in another repository must be defined here or avoided).

**R12. Type hints** (section 6). Most functions have no or partial hints. Several use bare `dict`,
`tuple`, `list` (`-> tuple` in `export_nexuse_files.py:179`, `:284`, `:324`) or the old
`typing.Dict/List/Tuple`. Missing hints on untouched code are not a blocking point, but every
function that is changed for the points above should get full hints. Values that travel together
want a dataclass: Stage 4's `{"N": ..., "P": ..., "CF_mean": ..., "E_ann": ..., "hourly_profile": ...}`
dict, Stage 5's `year_config[year]` dict, Stage 3's `(gdf, df_summary)` tuple of optionals.

### Nits

- Repository content: four files under `data/` are tracked although `data/` is in `.gitignore`, and
  no code reads them, among them a 125 MB TIF and a `__MACOSX/._...tif` file. A QGIS project sits
  in the root. `docs/` is untracked, but `test_downscaling_region.py:354` points to a file in it
  (section 10.1: docs referenced in code must exist).
- `requirements.txt` misses `dash` (used by `run_analysis.cf_dashboard`).

---

## 5. Points per file

### `run_pipeline.py` (entry point)

Good: one entry point, stage toggles, a prerequisite check, full traceback in the log.

**Worth flagging**

- **P.1 Exit code 0 after a failed stage** (R1). `:80-90`, `:168-174`. Fix: stop at the first
  failed stage and `sys.exit(1)`.

**Medium**

- **P.2 Missing prerequisites.** `_STEP_DEPS` (`:99-104`) covers four stages. `validate_downscaling`
  is not tied to `downscale_wind`, and `wind_turbine_placement` is not tied to
  `compute_wind_power`. If Stage 2 fails, Stage 3 still runs on whatever CF files are on disk, which
  may be old ones.
- **P.3 Seven copies of the same `if` block** (`:124-166`). A list of `(name, function,
  prerequisite)` and one loop would replace them and make P.2 visible.
- **P.4 `_resolve_single_mask` warns and continues** when the mask folder or TIFs are missing
  (`:49-57`); Stage 3 then fails with a less clear message. `not masks_dir` is never true for a
  `Path`. Raise instead.

**Nits**

- The module docstring lists only three stages and says overrides are "applied on top of each
  module's own TOML" (`:2-6`); the modules have no TOML any more.
- Imports inside `if __name__ == "__main__":` (`:108-114`); `fn` has no type; `_STEP_DEPS: dict`.

### `windtopo_nc_mean.py` (Stage 0)

Good: raises when no TIFs are found or a file name cannot be parsed; skips with a clear log line.

**Medium**

- **S0.1 The time axis is not checked.** A missing or duplicate TIF gives a gap or repeated hours
  in the observation file, and Stage 1 uses it as is. Fix: after the concat, check that the time
  axis is unique, hourly and covers the full year (8,784 hours for 2016). No effect if the folder
  is complete.
- **S0.2 Each TIF is reprojected on its own** (`:77`). The grids only match if every TIF has the
  same extent; otherwise `xr.concat` pads with NaN. A check that all `lat`/`lon` are identical would
  catch it.

**Nits**

- The docstring describes the module as a check for a spatial shift (`:5-8`) and names a TOML key
  `[processing].full_year` and a TOML file that do not exist (`:10`, `:20`).
- Paths are resolved against the module folder (`:179`), all other modules against the working
  directory.
- `windtopo_full_year = false` and the `_test` output are a debug feature (section 3.3); Stage 1
  never reads the `_test` file.
- `load_config`/`config_path` and `module.log_level` are never set by the pipeline.

### `wind_bias_correction.py` (Stage 1)

Good: one year at a time with explicit freeing of the 37 GB arrays; the remap is computed once for
valid pixels only; `apply_pooled_percentile_qdm` is vectorised per block and uses `nanquantile`.

**Worth flagging**

- **S1.1 A failed year is skipped and the stage reports success.** `apply_delta_mapping`
  (`:489-491`) and `apply_delta_quantile_mapping` (`:538-540`) catch every exception, print it and
  return `None`; `main` prints "Bias correction failed" (`:965-966`) and continues. Even
  "No years corrected successfully" (`:971`) ends normally. Stage 2 then skips the missing year
  (S2.1) and Stage 4 drops the Nexus year (S4.3). Fix: remove the `try/except` and the `None`
  returns, and let the error stop the run.

**Medium**

- **S1.2 Step C is dead and broken.** If the WindTopo NetCDF is missing, `main` builds it with
  `extract_historical_wind_data` (`:798-802`). That function stops at the first bad file but then
  concatenates and saves the partial result (`:249-257`; the comment says the opposite). It also
  writes the variable `wind_obs` (`:270-271`), while `main` reads `historical_wind_speed` (`:841`),
  so the file could not be used anyway. `check_mapping_accuracy` calls `plt.show()` (`:390`).
  Stage 0 replaced all of this. Fix: delete lines 114-445 and raise a clear "run Stage 0 first"
  error if the file is missing.
- **S1.3 Interpolation can give negative wind speeds.** `interpolate_to_hourly` uses a cubic spline
  with `fill_value="extrapolate"` (`:89-96`). A cubic spline overshoots around calm periods, and
  nothing clips the result at 0. The CF lookup maps negative speeds to 0, so the effect on CF is
  small, but wind speed means in the validation and analyses include the negative values. Not
  measured. Fix: `np.clip(..., 0, None)` or a monotone interpolation (PCHIP).
- **S1.4 A missing year gives an unclear error.** `get_simulated_wind_data` selects with
  `time=bool_mask, method="nearest"` (`:59`, `:62`). The climate file has no 2017; a reference or
  target year that is not in the file gives an empty selection and an unclear failure later.
  Raise a clear error. The docstring says "for the year 2018" (`:52`).
- **S1.5 `main` is about 255 lines** (`:716-971`): config, cache checks, loading, remap,
  method dispatch, writing and diagnostics (R8). Possible split: `read_observations`,
  `get_pixel_cell_mapping` (shared with `validate_downscaling.py`, returned as a dataclass),
  `downscale_year(method, ...)`, `write_downscaled_year`.
- **S1.6 Output folder differs from the README and TOML.** `wind_simh_1h_{rcp}.nc` and
  `wind_simp_1h_{rcp}.nc` are written to `wind_historical_nc_dir` (`:762-763`). The README
  (`:207-208`) and the TOML key `wind_speed_1h_11km_dir` say `wind_speed_1h_11km/`. The cache check
  does not notice a changed `ref_year` (R10).
- **S1.7 Five methods side by side.** After the decision for `pooled_percentile_qdm`, are
  `delta_method`, `quantile_delta_mapping`, `signal_preserving_qdm` and
  `coarse_cell_group_scaling` still needed in the production stage? If they are kept only for the
  comparison in `test_downscaling_region.py`, they could move there. If they stay:
  `apply_signal_preserving_qdm` and `apply_coarse_cell_group_scaling` loop over every pixel in
  Python (`:574-585`, `:705-711`), and `apply_signal_preserving_qdm` uses `np.quantile`, so a pixel
  with one NaN hour becomes all NaN.

**Nits**

- Wrong comments: `kind="*"  # Additive correction for solar irradiance` (`:524`; multiplicative,
  and wind); the log "Grids differ in resolution" is written without a check (`:829`); "skips the
  93% with no data" is a number from one dataset (`:853`).
- Numbers without names: `margin = 0.5` (`:832`), `max_scaling_factor=10.0`, `block_size=5000`
  (`:616`), the NetCDF encoding written twice (`:759`, `:901`).
- No module docstring, no type hints, about 50 `print` calls (R6), `matplotlib.pyplot` imported at
  module level only for the dead Step C.

### `validate_downscaling.py` (Stage 1.1)

Good: `Agg` backend, logging, every output described in the module docstring.

**Medium**

- **V.1 Copy of the Stage 1 remap** (`:255-312`, including its own `_drop_feb29` at `:259` and
  `_remap_to_valid` at `:305`). If Stage 1 changes how pixels are matched to coarse cells, the
  validation compares different pixels without noticing. Fix: one shared function returning a
  `PixelCellMapping` dataclass.
- **V.2 Output folder not per method.** `downscaling_validation_dir` in the TOML has no method
  subfolder, so validating a second method overwrites the first. `run_analysis.py` looks for these
  files in a different folder (A.2).
- **V.3 Missing years are skipped with a warning** (`:288-290`) and the stage ends with
  "Validation complete". At least log which years were validated.

**Nits**

- Function definitions inside loops (`:259`, `:305`); `wind_simp_1h` is reopened for every year
  (`:299`); `import rioxarray` inside a function (`:135`).
- The docstring states what should hold for `signal_preserving_qdm` but not for the method now in
  use.

### `wind_capacity_factors.py` (Stage 2)

Good: one year per file and skip-if-done; only valid pixels are computed.

**Worth flagging**

- **S2.1 A missing input year is skipped** (`:105-107`). The stage finishes, Stage 4 drops the
  Nexus year with a warning (or silently in combined mode), and `gens.csv` has one year fewer.
  Fix: raise when a year from `year_map` has no input file.
- **S2.2 The cache ignores the turbine type.** The per-year file `wind_power_{rcp}_{year}.nc`
  (`:96-101`) is reused when `turbine_type` changes. Stages 3 and 4 then read
  `list(ds.data_vars)[0]` (`wind_node_nc.py:494`), whatever turbine it holds. Fix: put the turbine
  in the file name, or compare the variable name with `turbine_type` and raise.

**Medium**

- **S2.3 The turbine library is downloaded on every run.** `compute_smooth_power_curve` calls
  `windpowerlib.data.store_turbine_data_from_oedb()`, which downloads the library from the
  OpenEnergy database and overwrites the CSV files inside the installed windpowerlib package. This
  happens for all five `CH_TURBINES` (`:62-64`) although only one is used. Results can change when
  the remote data changes, and the run needs internet. Fix: compute only `turbine_type`, and read
  the curve from a pinned file in the repository.
- **S2.4 The Dask thread setting probably has no effect.** `threads_per_worker` (`:56`) is a setting
  of a distributed `LocalCluster`, and the repository creates no `Client`. The local threaded
  scheduler uses `num_workers`, so Stage 2 probably runs on 4 threads, not the 36 that the log
  (`:58`) and the README claim. Check the CPU use during a run. The settings are global (R5).
- **S2.5 Merge pass:** it merges every `wind_power_{rcp}_*.nc` in the folder (`:164-165`), including
  years no longer in `year_map`, and decides by file modification time (`:171-172`).

**Nits**

- No module docstring, all output via `print`, nested function `_target_years_for`, a variable
  `var_name` that holds the turbine name.
- The valid-pixel mask comes from the first time step only (`:114`); no effect as long as Stage 1
  writes NaN only for invalid pixels.

### `wind_turbine_utils.py`

Good: `compute_wind_power` is a vectorised table lookup that keeps NaN.

**Worth flagging**

- **U.1 The lookup step is defined twice.** `cubic_spline_interpol` builds the curve on a 0.01 m/s
  grid (`:41`), and `compute_wind_power` turns a wind speed into a row index with `step`, which
  Stage 2 passes as `0.01` (`wind_capacity_factors.py:140`). If one changes, every CF is read from
  the wrong row without an error. No effect today. Fix: return the step with the curve (a small
  dataclass `PowerCurve(wind_speed_step, values)`), or look up by value with `np.interp`.

**Medium**

- **U.2 Unknown turbine type:** `df_turbine.loc[...].iloc[0]` (`:155`) raises a bare `IndexError`.
  Raise a clear error that lists the available types.
- **U.3 Dead code:** see R7. `get_turbine_data` (`:52-118`) is used only by the side script.

**Nits**

- The `cubic_spline_interpol` docstring says 0.1 m/s, the code uses 0.01 (`:27`, `:41`).
- The parameter `turbine_type` of `compute_wind_power` holds the variable name.

### `wind_turbine_placement.py` (Stage 3)

Good: placement distances in metres; clear errors for a missing mask folder; the combined-RCP mode
is explained in its docstring.

**Worth flagging**

- **S3.1 Turbine capacity 2.35 MW hard-coded** (`:581`, `:624`), see R2.

**Medium**

- **S3.2 Greedy placement rebuilds the KDTree after every turbine** (`:480`). The cost grows with
  the square of the number of turbines; the README gives 3.5 hours for this stage. Fix: a grid of
  cell size `min_distance` (check only the neighbouring cells), or one KDTree on all candidates with
  `query_ball_point` and a "blocked" array.
- **S3.3 A mask with no turbines produces no GeoJSON** (`:524-531`). Stages 4 and 5 then have no
  output for that mask, and nothing fails. Decide whether this is an error; if not, write an empty
  result and say so in the summary.
- **S3.4 The constructor reads config before there is any** (`:95-106`); `self.config = {}`, so the
  bin settings always use the defaults, and `main` fills the config afterwards (`:692`). Pass the
  config to the constructor. The same pattern is in Stage 4.
- **S3.5 Hidden keys:** `CF_threshold`, `distance_threshold_m`, `temporal_mean_chunk_size`,
  `single_year`, `wind_atlas_cf_tif` (R3). `use_windtopo_data_mask` is read from `[paths]`
  (`:214`), while the docstring says `masks.`. The README calls the first two
  `placement_cf_threshold` and `placement_distance_threshold_m`.

**Nits**

- `_load_wind_raster` says "reproject to Swiss projected CRS" but the default is EPSG:4326
  (`:423-424`).
- The chunked mean (`:321-330`) weights each chunk by its length, not by its count of valid values;
  this equals `nanmean` only if the NaN pattern does not change over time.
- `sjoin(predicate="within")` (`:606-611`): turbines exactly on a municipality border get no
  municipality and drop out of the validation summary.
- Bin edges cut with `right=True` here and `right=False` in Stage 4 (R2).
- The module docstring mentions masks from `s2z_BIO2NexusE` and a per-mask validation Excel that is
  no longer written (`:18`, `:30`).

### `wind_node_nc.py` (Stage 4)

Good: each grid cell is extracted once and shared; profile length is checked; the output NetCDF has
units and descriptions; turbines with all-NaN profiles are logged in detail.

**Worth flagging**

- **S4.1 Turbines and capacity can disappear silently.**
  - Turbines without a node are skipped (`:701-702`). The warning is only written when the node
    column is first created (`:552-554`); on every later run the column comes from the GeoJSON and
    nothing is logged.
  - Turbines whose mean CF is NaN or outside `[0, 1)` get no bin from `pd.cut` and are skipped
    silently (`:701`). This can happen when a turbine on the placement grid is matched to a NaN
    cell at the edge of the CF grid.
  - If one turbine in a (node, bin) group has an all-NaN profile, `np.mean` (`:709`) makes the whole
    group profile NaN, and Stage 5 drops the group (`export_nexuse_files.py:361-362`), including the
    capacity of all valid turbines in it. Stage 4 only warns.
  - Fix: count turbines and capacity before and after aggregation and raise when they differ (or
    log the dropped capacity in MW per node). Decide explicitly whether NaN profiles are an error.
- **S4.2 Cell indices from one grid are used on another.** The KDTree is built on the grid of
  `climate_cf_mean_{rcp}.tif` (`:230-245`), and the resulting flat indices are used to read the CF
  NetCDF array `year_np` (`:633-640`). This is only correct if the TIF grid equals the cropped
  NetCDF grid, in shape and in row order. Today both come from the same crop code, so this is
  probably fine. But the crop code exists twice (R2). If `wind_atlas_cf_tif` was used in Stage 3,
  the TIF has a different grid, and profiles are read from wrong cells or the index is out of range.
  Fix: build the KDTree on the NetCDF coordinates and read the mean CF from the TIF by coordinate,
  or at least check `da_mean.shape == year_np.shape[1:]` and that the coordinates match.
- **S4.3 A Nexus year can be dropped.** Years whose source year is not in the CF file are removed
  with a warning (`:289-302`), and silently in combined mode (`:423-424`). Raise instead.
- **S4.4 Stage 4 writes into its input.** `_load_turbine_placements` writes the node column back
  into the Stage 3 GeoJSON (`:556`). The cached column is keyed only by the strgrid name, so a
  changed Voronoi shapefile is not noticed. The left `sjoin` can also duplicate a turbine if two
  polygons overlap, and nothing checks for that. Fix: write the node assignment to Stage 4's own
  output folder and check that the turbine count is unchanged after the join.

**Medium**

- **S4.5 `_process_rcp` and `_process_rcp_combined_placement` are about 95 % identical**
  (`:224-363`, `:365-475`). They differ in the input folder and the output prefix, and they have
  already drifted apart: only the first logs skipped years, the error messages differ. One function
  with `placement_folder` and `output_prefix` parameters would do.
- **S4.6 The RAM switch does nothing.** Both branches load the whole year into memory
  (`da_year.values` and `da_year.compute().values`, `:313-321`), so `available_ram_gb` has no effect.
  Remove the setting or implement a chunked path. The same applies to `run_analysis.py:146-151`.
- **S4.7 Settings read in the constructor before the config exists** (`:170-198`); `main`
  re-applies some of them afterwards (`:1003-1013`). `cf_bins` and `winter` can never be set.
- **S4.8 Possibly unused outputs:** `_save_nexus_csv` writes `wind_nexus_*.csv` (`:836-870`),
  8,760 columns per row. No stage reads it and the README does not list it. Is it still used? If
  not, delete it. `_save_validation_report` is never called, but the module docstring promises a
  per-year validation Excel (`:31`).
- **S4.9 `_create_summary_all_datasets` uses `.sel` per node, year and bin** (`:962-984`). This is
  slow for many nodes; `ds[["N", "P", "CF_mean", "E_ann"]].to_dataframe()` does it in one step. It
  also summarises every `node_dict_*.nc` in the folder, including files from earlier runs.

**Nits**

- Docstrings that do not match the code: the year map (`:17-19`), the config file name (`:14`,
  `:17`, `:36`, and the error message at `:274`), the class docstring says dims
  `(node, time, bin)` (`:163`) while the output has `(node, year, time, bin)`.
- "zarr" in log messages for NetCDF data.
- The per-group dict wants a dataclass `NodeBinAggregate` (R12); `N` is stored as float.

### `export_nexuse_files.py` (Stage 5)

Good: per-file errors are collected and raised at the end; profile length is checked; missing
templates and missing cost rows raise; gens and profiles are numbered after a common sort, so
`idProfile` matches.

**Worth flagging**

- **S5.1 The current configuration fails.** The code reads `percentage_per_investmentCost`
  (`:233`, `:257`, renamed in commit `625fa04`). `costs.data_dir` points to the local
  `nexus-e-framework` checkout, which is on branch `wind_processing` and still has the old column
  `percentage_per_annualizedCosts`. `origin/master` already has the new name. Stage 5 therefore
  stops with a `KeyError`. It fails loudly, so nothing is lost. Fix: update that checkout, or better,
  do not depend on a working copy of another repository's branch: state in the README which commit
  of the cost data is expected, or copy the four CSVs into a versioned input folder.
- **S5.2 Defaults hide missing cost data** (section 2):
  - missing WACC or lifetime: 5 % and 30 years, with a warning (`:193-200`);
  - missing CHF to EUR rate: 1.1 (`:202`);
  - missing FOM row: 0 EUR/MW/yr (`:253-254`, `:263-264`);
  - the `Unit` column is only checked for "CHF", not for "per kW", although the code multiplies by
    1,000 to get EUR/MW (`:247-248`);
  - when several rows match, the first is taken (`:246`). `investment_costs.csv` already contains
    the 2020 WindOn rows twice.
  - Fix: raise in each case.
- **S5.3 Profiles without generators.** `generate_new_gens_rows` skips a row with a warning when the
  node is not in the node-code table or the year has no year pair (`:432-437`), but the profile is
  still written. `profiles.csv` and `gens.csv` are then no longer 1:1. Fix: raise, or check before
  writing that both files contain the same names.
- **S5.4 Capacity dropped or NaN written.** A (node, bin) group with capacity but an all-NaN or
  all-zero profile is skipped (`:359-362`). A profile that is only partly NaN is written with empty
  cells, and `SUM`, `AVG` use `nansum`/`nanmean`, which hides the gap. Fix: raise on any NaN in a
  profile with `P > 0`.
- **S5.5 Errors while reading the years are swallowed** (`:653-662`). A file that cannot be opened is
  skipped there; its years may then be missing from `year_config`, and `_process_single_nc` skips
  them with a warning (`:533-535`).

**Medium**

- **S5.6 Column names in four places:** the `gen_row` dict (`:442-461`), `exclude_cols`
  (`:290-296`), the `year_config` keys (`:266-271`) and `column_map.GENS_RENAME`. The rows are built
  with the historic names and then renamed to the database names. Could the export write the
  database names directly (and drop `historic-upload-format` if no one needs it)? That removes the
  renaming step, most of `column_map.py` and one copy of the names.
- **S5.7 Structure:** `main` (`:594-714`) does path resolution, file filtering, template and cost
  loading, year collection and the loop. `_process_single_nc` generates, sorts, renumbers, formats
  and writes. `extract_template_values` returns a tuple that includes two of its unchanged inputs
  (`:303`). Each NetCDF is opened twice (`:655`, `:519`).
- **S5.8 Sanitising is done twice in db-format** (`:572-574`) and by two different functions (R2).
- **S5.9 Hidden rule for the end year:** `end_year = start_year + 9` (`:86`, `:487`), overridable by
  an `[end_years]` section that is not documented.
- **S5.10 Performance:** 8,760 dict entries per profile row (`:386`), `.sel` per node and bin
  (`:356-357`), `iterrows` (`:185`, `:428`). Acceptable at about 12 minutes; worth it only if this
  is touched anyway.

**Nits**

- The module docstring names another module (`:2`), another repository (`:9`), a dim order
  `node × time × bin` that does not match (`:13`) and a missing config file (`:21`).
- "Saved gens" is logged even when no gens file was written (`:587`).
- `\n` inside log messages (`:515`, `:692`).
- The generator name `CH_RES_Wind_Cd1_cat{n}_{node}` (`:373`): what is `Cd1`? Define it or make the
  pattern a constant.
- The strgrid folder is spelled `strgird{year}` in the code (`:138-139`). This matches the folders
  on disk, but the README says `strgrid{year}` (`README.md:29`).

### `column_map.py`

Good: typed constants, no mutation of inputs, `_resolve_pmin` raises on missing and on ambiguous
columns.

**Medium**

- **CM.1 Copy of a module in another repository** (`:4-5`). The upload code in
  `nexus-e-framework` is the source of truth for the database names; this copy can drift. At least
  note the commit it was copied from, and check it against the original (a test that compares the
  two dicts, if the other repository is available). See also S5.6.

**Nits**

- `_strip_special_chars` silently removes every character that is still non-ASCII after
  decomposition (`:147`), for example `œ` or `–`.
- The `apply_db_format_gens` docstring lists seven steps and says "drop empty columns" (`:205-213`).
  Only non-uploaded empty columns are dropped, and the `name` drop is not mentioned. Section 10.2
  asks for at most five lines.
- The separator columns `""` and `"cols right not uploaded ->"` (`:234-235`) are literals; if
  `nexus-e-framework` expects them, they are shared names (section 4).

### `run_analysis.py` (analyses and plots)

> **Deleted on 2026-10-27 (REFACTOR_PLAN.md D30).** The points below describe the deleted file and stay as a record.

Good: one config-driven entry for all analyses; paths come from the pipeline TOML; logging
throughout.

**Worth flagging**

- **A.1 A second `year_map` with different values.** `run_analysis.toml` says the map "Must match
  [year_map] in run_pipeline.toml", but it does not:

  | Nexus year | pipeline rcp26 | analysis rcp26 | pipeline rcp85 | analysis rcp85 |
  |---|---|---|---|---|
  | 2030 | 2030 | 2030 | 2032 | 2030 |
  | 2040 | 2039 | 2039 | 2039 | 2042 |
  | 2050 | 2052 | 2050 | 2051 | 2048 |

  The analyses therefore describe source years that the pipeline did not use (or skip them as
  missing). Fix: read `year_map` from `run_pipeline.toml` only.
- **A.2 The signal-preservation plot is never drawn.** `downscaling_bias_check` looks for
  `wind_means_diagnostic_*.nc` in `wind_downscaled_dir` (`:596`), but `validate_downscaling.py`
  writes them to `downscaling_validation_dir`. The plot is skipped without a message (`:597-599`,
  `:607`).

**Medium**

- **A.3 Settings hidden in the `paths` dict** (`_performance`, `_node_id_col`, `:1547-1548`, read at
  `:395`, `:1144`, `:1263`). Pass them as arguments or in a config dataclass.
- **A.4 A different power curve than the pipeline.** The analyses read the raw CSV curve (`:37`,
  `:163-168`) without smoothing, and above the last wind speed they use the last value instead of 0
  (`:1314`, `:1434`, `:1474`). The pipeline uses the smoothed windpowerlib curve with cut-out. The
  CF values in the analyses are therefore not comparable with the pipeline CF. `TURBINE_MW` is
  another copy of 2.35 MW (`:38`).
- **A.5 Hard-coded scenarios and years:** `"rcp26"`/`"rcp85"` (`:458-465`, `:591`, `:669`, `:913`,
  `:962`, `:1328`), 2016 (`:205`, `:273`, `:416`, `:1269`), `[2030, 2040, 2050]` (`:420`), CF classes
  (`:864`, `:971`).
- **A.6 Long functions:** `downscaling_bias_check` (about 340 lines), `turbine_annual_wind` (about
  280), `cf_dashboard` (about 180, with nested callbacks) (R8).
- **A.7 Outputs always go to `data/4_plots/{name}`** (`:65-68`), not configurable and without a
  method or date subfolder, so every run overwrites the previous one.
- **A.8 Percentages relative to rcp85.** `diff_cf_mean`, `E_ann_diff` and `diff_*` divide by the
  rcp85 value (`:1227-1236`, `:1331-1334`, `:1515`). This is a valid choice, but it is unusual (the
  reference is usually the first scenario), and the output does not say which value is the base.

**Nits**

- **A.9** The leap-year test `arr.shape[0] == steps_per_year + 24 * 8` (`:153`) is never true: a leap
  day adds 24 hourly or 8 three-hourly steps, not 192. No effect today, because the climate file
  has 2,920 three-hourly steps in leap years as well (checked for 2016, 2032, 2048, 2052) and the
  CF files have 29 February removed. Remove the branch or fix it.
- The `downscaling_bias_check` docstring describes "plot1" to "plot4" of a removed script
  (`:377-383`); only parts of them exist.
- `cf_dashboard` needs `dash`, which is not in `requirements.txt`.
- Imports inside every function, `import numpy as np` twice (`:93`); sheet names `Sheet1`/`Sheet2`.

### `test_downscaling_region.py` (method comparison)

Good: runs on a small region in memory, writes only small files, reuses the production functions
instead of copying them, and writes a README that explains every output.

**Medium**

- **T.1 Not a test.** It has no assertions; it is an experiment that compares downscaling variants.
  Because its name starts with `test_`, pytest will import it. Section 9: manual test scripts do not
  belong in the codebase. Since the method decision is made, could it move to an `experiments/`
  folder (or be deleted after its results are in `docs/`)? It also imports the private
  `_drop_feb29` from another module.
- **T.2 Hard-coded values:** the reference year 2016 (`:164`, `:170`, `:490-492`) although `ref_year`
  is a setting (`:432`); `"rcp26"`/`"rcp85"` (`:535-536`); colours and labels.
- **T.3 Reasoning inside the code:** about 80 lines of README text with method discussion
  (`:337-418`). Section 10.2: longer reasoning belongs in the docs, where
  `docs/downscaling_qdm_discussion.md` already covers it.

### `wind_capacity_factor_atlas.py` (side script)

Good: vectorised Weibull integration in chunks, clear docstring with the formula.

**Medium**

- **W.1 Rows of two GDB layers are assumed to be in the same order.** `extrapolate_weibull_A` takes
  `WEI_A` from two heights by position (`:264-266`). If the layers are not in the same order, the
  polygons are mixed without an error. Join on an ID column.
- **W.2 One column name, two units.** Here `power_kW` "contains values in Watts" (`:21`, `:88`);
  `export_power_curve.py` writes kW into a column with the same name (`:37`). The CF is normalised,
  so it is not affected, but the rated power in the log (`:112`) is only right for Watts.
- **W.3 Settings as module constants** (`:44-79`) and output to `data/` directly. The docstring says
  "No dependencies on the rest of this repository", but its TIF is an input option of Stage 3
  (`wind_atlas_cf_tif`).

**Nits**

- `sys.exit(1)` inside a helper (`:127-128`): raise instead. `0.143` fallback without a name
  (`:147`). `np.trapz` is deprecated in NumPy 2 (`:178`); use `np.trapezoid`. `print` throughout.

### `modules/test_files/export_power_curve.py` (side script)

**Medium**

- **E.1** `sys.path.insert` (`:17`) is not allowed (section 7); run it as
  `python -m modules.test_files.export_power_curve` from the root, or move it to the root. It lives
  in a folder called `test_files` but is not a test. The power-curve CSVs it writes are used by
  `wind_capacity_factor_atlas.py` and `run_analysis.py`, so they are inputs, not test files.

**Nits**

- `print`, hard-coded turbine, unit conflict with W.2.

---

## 6. README against the code

Section 10.1: the README must match the code. Mismatches found:

| README | Code |
|---|---|
| Method table lists four methods, default `quantile_delta_mapping` (`:79`, `:290-297`) | five methods incl. `pooled_percentile_qdm` (used in the TOML); code default `delta_method` |
| `[processing]` example (`:66-83`) | also `simh_years`, `n_percentiles`, `output_format`, `[test_region]` |
| `wind_simh_1h`/`wind_simp_1h` in `wind_speed_1h_11km/` (`:207-208`) | written to `historical_1h_265m/` (S1.6) |
| `{rcp}_mean_cf.tif` (`:222`, `:250`) | `climate_cf_mean_{rcp}.tif`, `..._resampled.tif`, `climate_cf_mean_combined_resampled.tif` |
| `turbine_placement_{mask}_{rcp}.geojson` (`:181`, `:231`, `:251`) | `{rcp or combined}/turbine_placement_{mask}.geojson` |
| `node_dict_{mask}_{rcp}_{nexus_year}.nc`, dims `node × bin × time` (`:185`, `:233`, `:258`, `:347`) | one file for all years, `node_dict_{mask}_{rcp}.nc` or `node_dict_combined_...`, dims `(node, year, time, bin)`, in a strgrid subfolder; plus `wind_nexus_*.csv` |
| Stage 5 removes the leap day (`:260`, `:363`, `:370`) | Stage 4 removes it; Stage 5 only checks the length |
| `placement_cf_threshold`, `placement_distance_threshold_m` (`:329-331`) | `CF_threshold`, `distance_threshold_m`, neither in the TOML |
| `extrapolate_wind_speed()` from `wind.py` (`:418`) | in `wind_turbine_utils.py`, unused |
| `strgrid{year}/` folder (`:29`) | `strgird{year}/` (also on disk) |
| `[year_map]` example `"2050" = 2050` (`:143-146`) | TOML: 2052 |
| Stage 2 threads "workers × threads" (`:128-129`) | probably 4 threads only (S2.4) |
| `validation_all_masks_{date}.xlsx` directly in the validation folder (`:224`) | in an `{rcp}` or `combined` subfolder |

---

## 7. Tests

There are no tests (section 9: an MR without tests is not ready). The fastest way to start is with
the functions that already compute without file I/O. Each of these can be tested with tiny
synthetic arrays and hand-computed expected values:

| Function | What a test should show |
|---|---|
| `wind_bias_correction.apply_pooled_percentile_qdm` | `obs == simh` gives `out == simp`; a constant ratio `obs = 2 * simh` gives `out = 2 * simp`; the ratio is held constant beyond 1 % and 99 %; `max_scaling_factor` is applied |
| `wind_bias_correction.interpolate_to_hourly` | known 3-hourly values are kept; 8,760 or 8,784 outputs; no negative values (S1.3) |
| `wind_bias_correction._drop_feb29` | leap and non-leap years |
| `wind_turbine_utils.compute_wind_power` | below cut-in 0, above cut-out 0, NaN stays NaN, a speed between two table rows |
| `NodeDictClimate._assign_cf_bins` | values on the bin edges, NaN, CF = 1 |
| `NodeDictClimate._aggregate_by_node_cf_bin` | `P = N * capacity`, mean profile, E_ann in GWh, what happens to NaN profiles (S4.1) |
| `export_nexuse_files._calculate_annualized_costs` | the annuity factor for 5 % and 30 years (0.0651), CHF to EUR |
| `export_nexuse_files._build_year_config` | FOM from percentage and from absolute value; missing data raises (S5.2) |
| `export_nexuse_files.generate_new_profiles_from_nc` and `generate_new_gens_rows` | names, P scaling, the 1:1 match of `idProfile` and `Profile Number` (S5.3) |
| `column_map._resolve_pmin`, `apply_db_format_gens` | each branch of the Pmin rule, the column order |
| `WindTurbinePlacement._place_turbines_greedy` | spacing is respected, the highest CF wins, empty input |
| `export_nexuse_files._parse_year_from_nc_name`, `_build_year_pairs` | normal names, a mask name with digits |

The guideline rules for these tests: pytest, `tests/test_<module>.py`, one `class Test<Component>`
per component, `# Arrange` / `# Act` / `# Assert`, `parametrize` for cases, expected values hard-coded
(never computed with the production code), and every test checked to fail when the code is broken
on purpose.

Several functions are hard to test today because they read files and settings inside (R8).
Splitting them is easier once the tests above protect the numerics.
