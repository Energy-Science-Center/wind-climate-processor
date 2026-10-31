# Validation of the capacity factors with density correction and cf_cap_scale: CNRM-ALADIN63

Run: data\small\output\2026-10-31_density\capacity_factor_1h_265m\CNRM-ALADIN63\temp. Turbine E-92/2350, cap 0.3. Before = uncorrected power curve on the same downscaled speeds; after = Stage 2 files. Mean CF (-) = annual mean of the hourly CF of one pixel. Means over pixels use equal weights over the valid WindTopo pixels of the grid. Full-load hours (h) = mean CF x hours of the year. Percentages refer to the value before. Rank correlation: Spearman over the hours of a sample of 10 pixels per block of 16 rows (pixels with mean CF above 0.02 before).

## Per RCP and climate year

| rcp | year | pixels | max mean CF before (-) | max mean CF after (-) | pixels above 0.3 | mean CF before (-) | mean CF after (-) | full-load h before | full-load h after | change of mean CF (%) | median pixel change (%) | rank corr. median | rank corr. min | rank corr. n |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| rcp26 | 2030 | 870 | 0.297 | 0.280 | 0 | 0.100 | 0.095 | 877.001 | 829.185 | -5.452 | -5.549 | 0.999 | 0.998 | 57 |
| rcp85 | 2032 | 870 | 0.275 | 0.257 | 0 | 0.084 | 0.080 | 741.731 | 698.384 | -5.844 | -5.905 | 1.000 | 0.998 | 53 |

## Mean CF per 11 km cell against the CF of the 3-hourly 11 km model speeds

Cells with model CF above 0.02. Cell value = mean of the pixel means inside the cell; ratios are medians over cells; corr. = Pearson correlation over cells. The 11 km model has no ridges and no density at pixel altitude, so it checks the climate signal only.

| rcp | year | cells | before_over_model | after_over_model | corr_before | corr_after |
|---|---|---|---|---|---|---|
| rcp26 | 2030 | 7 | 0.879 | 0.838 | -0.300 | -0.304 |
| rcp85 | 2032 | 7 | 0.958 | 0.911 | -0.295 | -0.285 |