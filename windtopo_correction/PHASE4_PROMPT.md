Implement Phase 4 of the WindTopo density correction and cap in this repository.

Read first, in this order:
1. `WIND_CORRECTION_PLAN.md` (repo root): the plan with the decided design. Phase 4 is the task.
2. `windtopo_correction/grill_me_notes.md`: the user's decisions and the reasons.
3. `windtopo_correction/phase3/density_windpowerlib/summary.md` and `experiments/windtopo_density_windpowerlib.py`: the tested density correction (`site_curve`, `cf_density_corrected`).
4. `climate_to_nexus/observations.py` (Stage 0), `capacity_factors.py` (Stage 2), `power_curves.py`, `config.py`, `constants.py`, `cached_files.py`, and the playlist `modules_playlist/run_pipeline_small.toml`.

Design in one paragraph: wind speeds and Stage 1 stay unchanged. Stage 0 writes an elevation raster and `cf_cap_scale` (one number per pixel, 0 to 1, from the density-corrected WindTopo 2016 hourly CF compressed with threshold 0.25 and cap 0.30). Stage 2 uses a density-corrected power curve per 25 m altitude class (windpowerlib `power_curve_density_correction`, hub altitude = DEM elevation + 100 m) and multiplies the hourly CF by `cf_cap_scale`. Stages 2 to 5 are rerun, Stage 1 is not.

Working rules (from the user):
- Do not write code before the user has said go on a short plan of the step (skill personal-coding-guidelines). Work in the order 4.1, 4.2, 4.3, 4.4, 4.5 and stop at each gate (4.2 and 4.3) and wait.
- Ask one short question at a time. Write short messages. The user cannot read long text.
- Never load the full 3.5 GB WindTopo NetCDF into memory (read in blocks). Never overwrite an existing data file or run; new outputs go into a dated subfolder.
- The WindTopo NetCDF variable is `historical_wind_speed`.
- Every number carries unit, area, averaging and the reference of a percentage. One name per concept: "mean CF", "mean speed", `cf_cap_scale`. Naming is the user's call.
- Docstrings and comments: one declarative sentence, positive statements, no implementation history. Prose follows `H:\repos\writing_guidelines`.
- Never write citations or BibTeX entries; give DOI links only.
- Do not commit unless the user asks. `WIND_CORRECTION_PLAN.md` and `windtopo_correction/` are temporary and are removed before merge to main.
- Report faithfully: failures, skipped steps and unmeasured numbers are stated as such.

First tool calls: read the files above, then summarise step 4.1 in five lines and ask for the go. The DEM tiles (about 7 more) are a manual input and still need to be downloaded to `data/1_inputs/dem/copernicus_glo30/`.
