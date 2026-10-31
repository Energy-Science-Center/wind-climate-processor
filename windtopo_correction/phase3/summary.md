# Phase 3: candidate corrections on the test box

Area: phase 2 test box (lat 46.466 to 46.723 degN, lon 6.127 to 6.469 degE, 3901 pixels of about 265 m); groups as in phase 2. Mean CF = annual mean of the hourly CF of one pixel (E-92/2350), WindTopo 2016, 8760 h. Compression: identity up to the threshold, then thr + (cap - thr) * (1 - exp(-(x - thr) / (cap - thr))).

## Candidates

- S1: per-pixel scale of the hourly series so that the mean CF equals compress(mean CF), thr 0.25, cap 0.3 (-). Scales 1107 pixels with mean CF above 0.25; scale range 0.691 to 1.000.
- S2: per-hour compression of the speed with thr 4.78 m/s and cap 5.41 m/s. These are the median-hour speeds (p50 of the 2016 series) of pixels with mean CF 0.25 and 0.3, from a linear fit over the 2056 box pixels with mean CF in [0.20, 0.35] (R2 0.89).
- S3: per-pixel scale so that the mean speed equals compress(mean speed) with thr 5.61 m/s and cap 6.29 m/s, from the same fit against the mean speed (R2 0.96).

## Table A: WindTopo level (2016, no downscaling)

| candidate | group | n_pixels | max mean CF before | max mean CF after | pixels above 0.30 after | mean CF change (group mean) | max |change| where before <= 0.25 | full-load hours median before (h) | full-load hours median after (h) | share of pixels changed |
|---|---|---|---|---|---|---|---|---|---|---|
| S1 | core | 158 | 0.478 | 0.299 | 0 | -0.081 | nan | 3235.592 | 2587.753 | 1.000 |
| S1 | ring 1 (<= 1 km) | 784 | 0.351 | 0.293 | 0 | -0.012 | 0.000 | 2321.339 | 2303.476 | 0.585 |
| S1 | ring 2 (1-3 km) | 1292 | 0.356 | 0.294 | 0 | -0.002 | 0.000 | 1754.251 | 1754.251 | 0.195 |
| S1 | ring 3 (3-10 km) | 1620 | 0.329 | 0.290 | 0 | -0.001 | 0.000 | 1695.776 | 1695.776 | 0.140 |
| S2 | core | 158 | 0.478 | 0.095 | 0 | -0.292 | nan | 3235.592 | 729.816 | 1.000 |
| S2 | ring 1 (<= 1 km) | 784 | 0.351 | 0.083 | 0 | -0.185 | 0.182 | 2321.339 | 629.396 | 1.000 |
| S2 | ring 2 (1-3 km) | 1292 | 0.356 | 0.081 | 0 | -0.133 | 0.185 | 1754.251 | 542.324 | 1.000 |
| S2 | ring 3 (3-10 km) | 1620 | 0.329 | 0.078 | 0 | -0.126 | 0.185 | 1695.776 | 517.750 | 1.000 |
| S3 | core | 158 | 0.478 | 0.312 | 54 | -0.078 | nan | 3235.592 | 2608.261 | 1.000 |
| S3 | ring 1 (<= 1 km) | 784 | 0.351 | 0.305 | 9 | -0.011 | 0.001 | 2321.339 | 2298.303 | 0.608 |
| S3 | ring 2 (1-3 km) | 1292 | 0.356 | 0.305 | 3 | -0.001 | 0.001 | 1754.251 | 1754.251 | 0.197 |
| S3 | ring 3 (3-10 km) | 1620 | 0.329 | 0.301 | 1 | -0.001 | 0.000 | 1695.776 | 1695.776 | 0.149 |

Rank correlation of mean CF before and after (Spearman, all box pixels): S1 1.0000, S2 0.9785, S3 0.9998.

## Table B: after Stage 1 (rcp26, pooled percentile QDM, reference years 2016-2035, Nexus years 2030, 2040, 2050)

Downscaled mean CF per pixel and target year (-), statistics over the pixels of the group.

| candidate | group | max mean CF over years | max mean CF 2030 | max mean CF 2040 | max mean CF 2050 | median mean CF (3 years) | change vs original (group mean) | pixel-years above 0.30 |
|---|---|---|---|---|---|---|---|---|
| original | core | 0.488 | 0.480 | 0.488 | 0.464 | 0.367 | 0.000 | 474 |
| original | ring 1 (<= 1 km) | 0.358 | 0.349 | 0.358 | 0.341 | 0.263 | 0.000 | 627 |
| original | ring 2 (1-3 km) | 0.364 | 0.354 | 0.364 | 0.346 | 0.198 | 0.000 | 100 |
| original | ring 3 (3-10 km) | 0.337 | 0.321 | 0.337 | 0.320 | 0.191 | 0.000 | 43 |
| S1 | core | 0.312 | 0.297 | 0.312 | 0.293 | 0.292 | -0.081 | 97 |
| S1 | ring 1 (<= 1 km) | 0.305 | 0.291 | 0.305 | 0.287 | 0.261 | -0.012 | 32 |
| S1 | ring 2 (1-3 km) | 0.303 | 0.292 | 0.303 | 0.286 | 0.198 | -0.002 | 4 |
| S1 | ring 3 (3-10 km) | 0.298 | 0.286 | 0.298 | 0.286 | 0.191 | -0.001 | 0 |
| S2 | core | 0.101 | 0.093 | 0.101 | 0.088 | 0.082 | -0.292 | 0 |
| S2 | ring 1 (<= 1 km) | 0.088 | 0.081 | 0.088 | 0.079 | 0.071 | -0.184 | 0 |
| S2 | ring 2 (1-3 km) | 0.086 | 0.080 | 0.086 | 0.077 | 0.061 | -0.132 | 0 |
| S2 | ring 3 (3-10 km) | 0.080 | 0.075 | 0.080 | 0.076 | 0.058 | -0.125 | 0 |
| S3 | core | 0.325 | 0.308 | 0.325 | 0.303 | 0.296 | -0.077 | 166 |
| S3 | ring 1 (<= 1 km) | 0.315 | 0.302 | 0.315 | 0.299 | 0.260 | -0.011 | 54 |
| S3 | ring 2 (1-3 km) | 0.313 | 0.303 | 0.313 | 0.297 | 0.198 | -0.001 | 15 |
| S3 | ring 3 (3-10 km) | 0.309 | 0.292 | 0.309 | 0.286 | 0.191 | -0.001 | 3 |

Figures: `fig1_mean_cf_before_after.png`, `fig2_duration_curves.png`, `fig3_after_stage1.png`. Per-pixel scales: `per_pixel_scales.csv`.
## Assessment (Gate 3)

Criteria from the plan: max mean CF below 0.30, change exactly 0 where mean CF <= 0.25, rank correlation 1, no kink.

| Criterion | S1 (mean CF) | S2 (hourly speed, m/s) | S3 (mean speed, m/s) |
|---|---|---|---|
| Max mean CF after, WindTopo level, all groups | 0.299 (met) | 0.095 (met, but see next row) | 0.312 (not met; 67 pixels above 0.30) |
| Change where mean CF <= 0.25 | 0.000 (met) | up to 0.185 (not met) | up to 0.001 (not met) |
| Rank correlation of mean CF, box | 1.0000 (met) | 0.9785 (not met) | 0.9998 (not met) |
| Max mean CF after Stage 1, rcp26, 3 Nexus years | 0.312 (core, 2040); 97 of 474 core pixel-years above 0.30 | 0.101 | 0.325 (core, 2040) |

- S1 is the only candidate that meets the criteria at the WindTopo level. Its scale is 1 for pixels with mean CF <= 0.25 and 0.691 at the lowest. It changes 100 % of the core, 58.5 % of ring 1, 19.5 % of ring 2 and 14.0 % of ring 3 (shares of all pixels of each group).
- S2 as specified here fails. The thresholds (4.78 and 5.41 m/s, median-hour speeds of pixels with mean CF 0.25 and 0.30) lie far below the speeds that matter for CF, so it flattens every pixel to about 5.4 m/s and removes about 70 to 77 % of the full-load hours (median) in every group. A usable S2 needs thresholds near the speeds that give hourly CF 0.25 and 0.30 on the power curve, which acts on all pixels with hours above that speed and so cannot be the identity at mean CF <= 0.25. It is not recommended.
- S3 leaves 67 pixels above 0.30 because mean speed and mean CF are not one-to-one (R2 0.96).
- The duration curves of S1 and S3 coincide. Both lower the whole core distribution by about 1.3 to 4 m/s (hours 1 to 3000) and ring 1 by less than 0.5 m/s.
- After Stage 1 the S1 cap is exceeded slightly in the core (max 0.312 against 0.299 before downscaling) because the target-year model signal adds on top of the corrected WindTopo level. Group medians after Stage 1 are unchanged against the uncorrected run in rings 2 and 3 (change -0.002 and -0.001 in group mean).

**Recommendation at Gate 3: S1. Superseded by the findings after Gate 3 below.** It is the identity at mean CF <= 0.25, keeps the pixel ranking exactly, and brings the WindTopo level below 0.30. It survives Stage 1 with a small overshoot (max 0.312, 97 core pixel-years above 0.30). If the cap must also hold after downscaling, the correction would have to be applied after Stage 1 (a Stage 2 step) or with a lower cap in the source; this is your decision.

Not done (needs your decision): Phase 4 (correction function, constants, playlist change, tests, docs, rerun of Stages 1 to 5, validation on the full outputs).


## Findings after Gate 3

Tables and figures are in `atlas_check.md`, `dem_check.md`, `speed_check.md`, `density_check.md`, `density_s1.md`, `ridge/` and `density_regions/` in this folder. Scripts are in `experiments/`.

### Corrections of earlier statements
- The phase 2 "core" is defined by WindTopo mean speed (at least 6.90 m/s, the top 0.5 % of the 71843 valid pixels of Switzerland), not by terrain. Selecting the highest values selects positive errors, so ratios of the core to a reference are biased upwards. The "core excess at equal elevation" in `dem_check.md` rests on few reference pixels (81 % of core pixels have fewer than 20 reference pixels within 50 m elevation) and is not reliable. The Wind Atlas value of 0.85 in that comparison is not supported.
- The TPI class "ridge" (3 km radius, TPI above 50 m) marks 35 % of the pixels of the test box and is not a crest detector.

### Ridge detection
A multi-scale Hessian detector on the Copernicus 30 m DEM (scales 100, 200, 400 m; curvature of at least 5 m of elevation after scale normalisation; at least 20 m above the 1 km mean; at least 400 cells before thinning) finds the main crest lines of the test box (`ridge/map1_elevation_crest.png`). The thresholds are tuning choices and are not validated. In the test box (lat 46.466 to 46.723 degN, lon 6.127 to 6.469 degE, 3901 pixels of about 265 m), the median WindTopo / Wind Atlas mean speed ratio within 1300 to 1500 m elevation is 1.24, 1.21, 1.25, 1.32 and 1.19 at distances of up to 150 m, 150 to 500 m, 0.5 to 1 km, 1 to 2 km and above 2 km from a detected crest. No dependence on the distance to the crest at a given elevation is visible. This does not exclude a ridge effect.

### Wind Atlas comparison (mean speed at 100 m, m/s, `v_mean_100m.tif`)
- Switzerland, 71843 pixels: the median WindTopo mean speed is 0.60 to 0.71 of the Wind Atlas in the Wind Atlas bins from 2 to 6 m/s and about 0.4 where the Wind Atlas exceeds 6 m/s (882 pixels).
- Test box (Jura): the ratio rises with elevation, from 0.93 below 1100 m to 1.37 above 1500 m.
- Four further boxes of about 25 km (Jura north, Valais, Gotthard, Graubunden): the rise appears in Jura north (0.68 below 800 m, 1.06 at 1200 to 1600 m). In the Alpine boxes WindTopo is far below the Wind Atlas at all elevations (ratios 0.27 to 0.62). The elevation trend is therefore specific to the Jura boxes. An elevation-dependent correction fitted to the Wind Atlas would be wrong in the Alps.
- The reason for the low WindTopo speeds in the Alps relative to the Wind Atlas was not investigated.

### Air density
- The CF calculation of the pipeline (`get_capacity_factor`) has no air density correction. The air density of the stored power curve is not documented in the repository; 1.225 kg/m3 is assumed.
- Correction D: hourly speed times (rho / rho0)^(1/3), rho from the standard atmosphere at the pixel elevation (DEM), rho0 = 1.225 kg/m3. Temperature is not used; a 5 K difference changes the CF by roughly 1.5 to 2 % (estimate, not computed).
- Change of the median mean CF with D, by box (median elevation): Jura north (832 m) -4.8 %, Jura test box (1202 m) -6.5 %, Valais (1929 m) -16.1 %, Gotthard (1930 m) -17.1 %, Graubunden (1739 m) -15.7 %. Percentages refer to the median mean CF of the same box without D. The large relative changes in the Alps occur at median mean CF of 0.02 to 0.03.
- Pixels above mean CF 0.30 without / with D: Jura test box 423 / 295, Jura north 55 / 37, Valais 6 / 3, Gotthard 6 / 3, Graubunden 0 / 0.
- No measured production data is available, so the correction is checked for size only, not for correctness.

### D followed by S1 (test box, `density_s1.md`)
- D alone leaves 168 pixels at 1300 to 1500 m and 93 pixels above 1500 m with mean CF above 0.30 (maximum 0.454).
- D followed by S1 (thr 0.25, cap 0.30 on the mean CF of D): no pixel above 0.30 at the WindTopo level; maximum 0.299. S1 on top of D changes 793 pixels (20.3 % of the box) against 1107 without D.
- After Stage 1 (rcp26, Nexus years 2030, 2040, 2050): maximum mean CF 0.312 in the core (71 of 474 core pixel-years above 0.30) and 0.301 in ring 1 (3 of 2352); none in rings 2 and 3.

### Current assessment
- S1 treats the symptom (high mean CF). The cause of the excess is not established, and a ridge-specific effect is neither shown nor excluded.
- D is a physical, elevation-based correction that applies to all pixels. It lowers mean CF by 5 to 17 % but does not meet the 0.30 cap alone.
- A chain D then S1 is explainable and meets the cap at the WindTopo level. S1 would then be an explicit, documented cap.

### Open points
- Source and reference air density of the stored power curves (to confirm 1.225 kg/m3).
- Whether the cap of 0.30 is a requirement from the wind-topo contact.
- Where D belongs in the pipeline: in the corrected source speeds (speeds become density-equivalent) or in the CF calculation (touches Stages 1 and 2).
- DEM for the whole WindTopo grid (about 7 more tiles) if D is applied.
- Low WindTopo speeds in the Alps relative to the Wind Atlas.
