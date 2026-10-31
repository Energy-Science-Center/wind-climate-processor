# Plan: density correction and cap of the WindTopo capacity factors

Temporary plan file. Remove it before merging to main (like REFACTOR_PLAN.md). Findings: `windtopo_correction/phase3/summary.md`. Decisions: `windtopo_correction/grill_me_notes.md`.

## Status

- Phases 1 to 3 (analysis) and the density comparison are done. Nothing in the pipeline is changed yet.
- Decisions of the user (2026-10-31):
  - WindTopo speeds and Stage 1 stay unchanged. Only Stage 2 (capacity factors) changes in the code. Stages 2 to 5 are rerun.
  - Density correction: windpowerlib `power_curve_density_correction` (Svenningsen, speed-dependent exponent, reference density 1.225 kg/m3), standard-atmosphere density at the hub altitude (DEM elevation + 100 m hub height).
  - Cap: asymptotic compression of the mean CF, threshold 0.25, cap 0.30, applied after the density correction.
  - `cf_cap_scale`: one number per pixel (0 to 1) that multiplies the hourly CF. It is computed once from the density-corrected WindTopo 2016 hourly series and applied to every downscaled model year. It is not recomputed per climate year.
  - Turbine type: E-92/2350 only.

## Why

- WindTopo is tuned to 10 m and extrapolated to 100 m. In the Jura box the mean CF is too high on high ground (WindTopo / Wind Atlas mean speed 0.93 below 1100 m, 1.37 above 1500 m). No dependence on the distance to a crest was found at a given elevation.
- The pipeline has no air density correction. It lowers the median mean CF by about 5 % (< 800 m) to 20 % (> 2000 m).
- Density alone leaves 254 of 3901 pixels of the Jura box above mean CF 0.30, so the cap is still needed. The cap values come from the wind-topo contact (`data/wind_combined.py`: thr 0.25, cap 0.30).

## Rules

- Never read the full 3.5 GB WindTopo NetCDF into memory. Tests run on a box or on the 11 km grid.
- Never overwrite an existing data file or run. New outputs go into a dated subfolder per method.
- Every number carries unit, area, averaging and the reference of any %. One name per concept: "mean CF" (annual mean of the hourly CF of one pixel, E-92/2350), "mean speed" (annual mean of wind_speed_100m, m/s), "cf_cap_scale".
- Stop at every gate and wait for the user.

## Phase 4: implementation

### 4.1 Settings and paths

1. Cap (0.30) in `[processing]` of the three playlist TOMLs (`run_pipeline.toml`, `run_pipeline_HadREM3-GA7-05.toml`, `run_pipeline_small.toml`). Threshold (0.25) and hub height (100 m) in `climate_to_nexus/constants.py`.
2. `config.py` raises an error if the cap is not above the threshold.
3. Paths of the DEM folder, the elevation raster and the `cf_cap_scale` TIF in `[paths]` of the three TOMLs.
4. The DEM tiles are a manual input in `data/1_inputs/dem/copernicus_glo30/`: about 7 more tiles to download first (public AWS bucket, as for the five existing tiles).

### 4.2 Stage 0 (`climate_to_nexus/observations.py`)

1. Elevation raster (m, mean of the 30 m cells per WindTopo pixel) written once next to the mean TIF.
2. `cf_cap_scale` TIF (dimensionless, WindTopo grid): per pixel, mean CF of the density-corrected hourly WindTopo series, then `compress(mean CF) / mean CF` (1 up to 0.25). The NetCDF is read in blocks; the mean TIF is not used for it, because the CF is not linear in speed.
3. Tags of the TIF: cap, threshold, hub height, turbine type. Stage 0 recomputes the file when the cap in the TOML differs from the tag, and skips it otherwise (`recompute_cached_files` forces it).
4. Time one small block before the full run. Gate 4.2: map of `cf_cap_scale`, maximum mean CF before and after, share of pixels with `cf_cap_scale` below 1, elevation range (m).

### 4.3 Stage 2 (`climate_to_nexus/capacity_factors.py`, `power_curves.py`)

1. Density-corrected power curve per altitude class (25 m steps) from `power_curve_density_correction`; the lookup of `get_capacity_factor` uses the class curve of each pixel.
2. The hourly CF of each pixel is multiplied by its `cf_cap_scale`.
3. Settings written to the CF file attributes through `get_cache_attributes`, so old cached CF files are not reused.
4. Unit tests in `tests/climate_to_nexus/`: identity at sea-level density with `cf_cap_scale` = 1, lower CF at altitude, CF between 0 and 1, NaN pixels stay NaN, attributes written, error for a cap not above the threshold.
5. Run of the small playlist, compared with `experiments/windtopo_density_windpowerlib.py`. Gate 4.3: show the comparison and the test results.

### 4.4 Rerun and validation

1. Rerun Stages 2 to 5 for rcp26 and rcp85 into a dated subfolder. Stage 1 is not rerun. Run in the background and report only the final summary.
2. Validate:
   - maximum mean CF below 0.30 on WindTopo 2016; per climate year the maximum can exceed 0.30 slightly because `cf_cap_scale` is fixed (report it);
   - rank correlation of the hourly CF before and after per pixel close to 1;
   - 11 km cell means of the corrected mean CF against the CF from the 11 km model speeds (the Wind Atlas is not used for validation);
   - national mean CF and full-load hours before vs after;
   - placed turbine count and mean CF of the placed turbines (Stage 3; the density correction can remove sites near the 0.12 threshold); CF-bin shares per node (Stage 4).

### 4.5 Docs

A short section in `docs/downscaling_decision.md` and a README line (reasons: 10 m tuning, missing density correction). Cite the contact by name only if the user says so.

## Open points

- The low WindTopo speeds in the Alps relative to the Wind Atlas (speed ratio 0.27 to 0.62) are not investigated.
- The standard atmosphere has no temperature variation. Cold days have denser air than the standard value.
