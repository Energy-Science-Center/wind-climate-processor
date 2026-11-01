# Phase 4: findings and state (2026-11-01)

Temporary file; removed with `windtopo_correction/` before the merge to main. The lasting text is in `docs/downscaling_decision.md` (section 7) and `README.md`.

## What was implemented

- **Stage 0:** elevation raster (mean of the 30 m Copernicus DEM cells per WindTopo pixel) and `cf_cap_scale` (0 to 1) from the density-corrected WindTopo 2016 hourly CF, compressed with threshold 0.25 and cap 0.30. Band 2 of the `cf_cap_scale` TIF holds the mean CF before the compression.
- **Stage 2:** density-corrected power curve per 25 m altitude class (hub altitude = elevation + 100 m), hourly CF multiplied by `cf_cap_scale`. Written in bands of 128 rows (see below).
- **Settings:** `cf_cap` in `[processing]`; `dem_dir`, `elevation_tif`, `cf_cap_scale_tif` in `[paths]`; `CF_COMPRESSION_THRESHOLD` and `HUB_HEIGHT_M` in `constants.py`.
- **Cache check:** Stage 0 recomputes `cf_cap_scale` when the TIF tags differ from the settings; Stage 2 raises if they differ.
- **Tests:** 133 pass.
- **Data changes (header-only renames):** WindTopo NetCDF `historical_wind_speed` to `wind_speed_100m`; the 6 full-grid downscaled files `wind100m` to `wind_speed_100m`. The hourly model files `wind_simh_1h_*` and `wind_simp_1h_*` still use `wind100m` (Stage 1 is not rerun).

## Numbers

Full grid, 71,843 valid pixels of 265 m, E-92/2350, mean CF = annual mean of the hourly CF of a pixel:

| | before | after |
|---|---|---|
| Stage 0, WindTopo 2016: max mean CF | 0.447 (density corrected) | 0.299 (after the cap) |
| pixels with `cf_cap_scale` below 1 | | 1,713 (2.4 %), minimum 0.669 |
| Stage 2, rcp26 2030: max mean CF | 0.480 | 0.299 |
| Stage 2, rcp26 2030: mean CF over all pixels (equal weights) | 0.081 | 0.073 (-9.7 % of before) |
| Stage 2, rcp26 2030: full-load hours | 713 h | 644 h |
| rank correlation of the hourly CF before vs after (400 sampled pixels) | | median 0.998, minimum 0.958 |

Small box (870 pixels, 285 to 945 m): mean CF -5.5 % (rcp26 2030) and -5.8 % (rcp85 2032). The comparison with the 11 km model CF is weak (correlation over 543 cells 0.18 before, 0.15 after); the 11 km model has no ridges and no density at pixel altitude, so it checks the climate signal only.

Stage 0 against the earlier density experiment (Jura box): max absolute difference 0.0017, median +0.57 %. The look-up table explains -0.13 %; the remaining +0.7 % is presumably 29 February (not tested).

## Why Stage 2 was slow, and the fix

First implementation: 68.7 minutes for one full-grid year. Measurements on 2026-11-01:

- One dense block (128 rows, 2,920 hours): compute 80 s; write 46 s to C: and 49 s to H: (3.9 GB uncompressed, 551 MB compressed). The disk is not the cause.
- Writing a lazy Dask result cost 6.5 s per row; writing a result computed in memory first cost 1.1 s per row. The lazy graph evaluated during the write was the cause.
- Only valid pixels (6.4 % of the grid) are computed; NaN pixels are never run through the power curve. The NaN fill and its compression are cheap.

Fix (commit `bfafdab`): bands of 128 rows, per 2,920-hour chunk, computed in memory and written into a NetCDF created up front, with `.partial` renamed at the end. The output equals the lazy version (max difference 0.0 on a full-grid band). Estimate: about 30 minutes per file; not yet measured end to end.

Not done (a one-off run does not justify it): overlapping write and compute with a writer thread (about 35 % less time), larger blocks, parallel compression. The read and the compressed write are single-threaded; the machine has 479 GB RAM and 36 logical cores.

## Run state

- Inputs of all stages checked before the start (files exist, `cf_cap_scale` tags equal the settings, the 7 dated output folders do not exist).
- The user started the full rerun of Stages 2 to 5 (`modules_playlist/run_pipeline.toml`, strgrid2017 only) on 2026-11-01. Stages 0, 1 and 1.1 are off.
- Optional: the test file `2026-10-31_test/.../capacity_factor_rcp26_2030.nc` (old code, same values) can be copied into the real folder to skip that year.

## To do after the run

1. Run `python -m experiments.windtopo_cf_cap_scale_validation --config modules_playlist/run_pipeline.toml --out windtopo_correction/phase4/validation_full`.
2. Add the Stage 3 and 4 comparison to that script (placed turbine count, mean CF of placed turbines, CF-bin shares per node), against `data/3_final_files/.../2026-09-23`.
3. Put the 4.4 numbers into `docs/downscaling_decision.md` and `README.md`.
4. Before the merge: remove `WIND_CORRECTION_PLAN.md` and `windtopo_correction/`. Nothing is pushed yet.

## Open points

- Low WindTopo speeds in the Alps relative to the Wind Atlas (ratio 0.27 to 0.62) are not investigated.
- The standard atmosphere has no temperature variation, so cold days are denser than assumed.
- A check of all inputs at the start of `run_pipeline.py` (for all enabled stages) was offered and not built.
