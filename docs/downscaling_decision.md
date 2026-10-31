# Downscaling decision: reference years and wind level

This record explains why Stage 1 uses pooled percentile quantile delta mapping (QDM) and what that choice implies for the results. It is based on the analysis of 2026-09-23 and a test run on a sub-region; the method itself is described in the README (Downscaling Method).

## 1. Definitions

All wind speeds are at 100 m height, in m/s. The capacity factor (CF) is the hourly output of an E-92/2350 turbine divided by its rated power, computed with the smoothed power curve of Stage 2, and is dimensionless (0 to 1). Unless stated otherwise, a CF is the mean over all hours of one year (8,760 h) and over the pixels of the stated area. A change in % is `A / B - 1` with B named in the text, and "points" are differences between two percentages.

| Term | Meaning |
|---|---|
| `obs` | WindTopo 2016, hourly, ~265 m, one year |
| `simh` | model reference: hourly wind of one model cell over the reference years |
| `simp` | model target: hourly wind of one model cell in one climate year |
| 11 km domain | the 966 cells (21 x 46) of the climate file, 45.85 to 47.85 N and 5.95 to 10.45 E |
| Valid pixels | the 71,843 WindTopo pixels with data, about 6 % of the 852 x 1,319 WindTopo grid, lying in 543 of the 966 cells |
| Test region | 46.45 to 47.0 N and 6.0 to 7.3 E, with 13,972 valid pixels (19 % of all valid pixels) in 63 cells |

## 2. Problem

The climate input is the CNRM-ALADIN63 simulation driven by CNRM-CM5, 3-hourly on the 11 km grid, for 2016 to 2052. It was bias-adjusted by C3S at the 11 km scale, so Stage 1 does not correct a model error in the usual sense. It maps the 11 km series to the WindTopo distribution of each ~265 m pixel, which adds the local pattern of ridges and valleys and, in addition, resolves the disagreement between the two reference datasets.

The first version took the model year 2016 of each RCP file as `simh`. This produced a difference between the RCPs that the model does not contain. In the run of April 2026 (mask `land3_current`, same installed capacity of 7,879.55 MW in both RCPs), the annual energy of all placed turbines was 6.1 % to 14.5 % higher in rcp85 than in rcp26, depending on the Nexus-E year, although the annual mean wind of the raw 11 km model differed by only +2.5 %, -1.2 % and +3.6 % (rcp85 compared with rcp26, same model years, mean over the 11 km domain). The CMIP5 scenario runs branch from the historical run in 2006, so the model year 2016 is a different and unsynchronised weather year in each file. In the rcp85 file it is calmer (mean wind 4.173 m/s, against 4.304 m/s in rcp26, 11 km domain, all 3-hourly steps of 2016). Because QDM divides by the reference distribution, every rcp85 target year was therefore scaled up by about 3 % more than its rcp26 counterpart, which becomes 6 % to 15 % in energy since wind power grows with the cube of the wind speed. The model weather of "2016" has no relation to the real weather of 2016, because the model is driven by a free-running global model; one reference year is one random draw.

## 3. Wind level

On the valid pixels, the WindTopo 2016 annual mean wind is 2.90 m/s, while the ALADIN model, taken from its nearest cell, gives 4.15 to 4.40 m/s for the target years used in April 2026, so about 44 % more. The two references disagree, and the choice between them affects the CF far more than any difference between the RCPs. QDM keeps the WindTopo level, whereas a scaling that follows the coarse model (coarse-cell scaling, tried and rejected) imposes the ALADIN level. The pipeline keeps the WindTopo level. The Swiss wind atlas (`wind_capacity_factor_atlas.py`) can serve as an independent check.

## 4. Options

The aim was to reduce the influence of a single reference year without large test runs. Four options were considered, all of which can be computed per 11 km cell and then applied per pixel.

1. **Multi-year reference.** Pooling 20 to 30 years is standard in bias adjustment (CH2018 uses 30 years, Cannon et al. 2015 and Lange 2019 use long periods), whereas a single calibration year is unusual. Pooling over both RCPs was considered first, but the two scenarios are only the same climate while their forcing has barely diverged, which does not hold for a window reaching 2050. The reference is therefore pooled per RCP.
2. **Multi-year window for the target.** The ranks and the delta of QDM could come from a window around the target year. The first option already keeps the target year as it is, so this adds complexity for a small gain and was not pursued.
3. **Spatial transfer function.** WindTopo aggregated to each cell could serve as the coarse reference, which separates downscaling from bias correction most cleanly. The level then follows ALADIN, not WindTopo, so this option depends on the level question of section 3 and was not chosen.
4. **Percentiles with constant tails.** Percentile levels replace the 100 value bins of equal width (in m/s) used by the first implementation (cmethods). Each of the 99 levels then covers the same share of hours (about 88 of 8,760 h), and beyond the 1 % and 99 % levels the correction stays constant, as in CH2018. This requires an own implementation, which is faster than the per-pixel cmethods call because ranks and deltas are computed once per cell and only the WindTopo percentiles per pixel.

The CH2018 report (Feigenwinter et al. 2018, MeteoSwiss Technical Report 270) treats daily 10 m wind at stations, so its recommendations (long calibration, percentiles, constant tails) transfer in principle, not in every detail. It also notes that quantile mapping keeps the model sequence and adds no local processes such as valley winds or Foehn, which holds for Stage 1 as well.

## 5. Decision

The pipeline keeps the WindTopo level and combines options 1 and 4 (`pooled_percentile_qdm`). The reference is pooled over the model years 2016 to 2035 of each RCP's own file; with 2017 missing in both files this gives 19 years, or 166,440 hourly values per cell. The target years come from `[year_map]` and are the European cost years, not wind-based choices, so the downscaled wind has to represent that specific year and not a climatological average.

## 6. Test run on the test region

The test run used the E-92/2350 power curve, the final `year_map` and 13,972 pixels, and takes about 8 minutes. Every method works per pixel or per cell, so the values equal those of a full run for these pixels. "Raw 11 km" is the wind of the nearest model cell passed through the same power curve without downscaling; its level is not comparable with WindTopo, only its changes are.

A single reference year is a noisy baseline. In the raw 11 km CF of the test region, the year 2016 is +2.6 % (rcp26) and -2.2 % (rcp85) away from the mean of the annual values 2016 to 2035 (CF 0.153 in rcp26 and 0.141 in rcp85, 19 years), and the year-to-year variability is 10.6 % (rcp26) and 12.2 % (rcp85) as one standard deviation divided by the mean. The mean of 19 years has an uncertainty of about 11 % / sqrt(19), roughly 2.5 %.

The table shows the CF of rcp85 compared with rcp26 for each Nexus-E year (`CF(rcp85) / CF(rcp26) - 1`, in %; the model years are 2030/2032, 2039/2039 and 2052/2051). The target column compares each year with the mean of 2016 to 2035 of its own run, which is the difference a separate pooled reference per RCP aims at.

| Nexus-E year | Target | Percentile QDM, reference 2016 | Percentile QDM, pooled reference per RCP |
|---|---|---|---|
| 2030 | -4.6 | +0.9 | -3.5 |
| 2040 | -1.6 | +2.2 | -1.9 |
| 2050 | -5.6 | +0.6 | -3.9 |

The pooled reference follows the target within 0.3 to 1.7 points, whereas the single reference year deviates by 5 to 6 points, which is the 2016 noise above. Percentiles and value bins differ by at most 0.2 points, so the percentile version is kept for methodological reasons (CH2018 setup, constant tails) and not because it changes the result. The new rcp85 years are calm years in their own run (raw CF -7.1 % in 2032 and -9.3 % in 2051 compared with the rcp85 mean of 2016 to 2035), hence rcp85 ends up below rcp26.

Compared with WindTopo 2016 (CF 0.146 in the test region, 1,278 full-load hours), the mean CF of all variants lies between -7 % and +3 %. The pooled reference raises rcp26 by about 2 % and lowers rcp85 by about 2 % to 2.5 % compared with the single reference year. The hourly sequence of the target year is kept: the Pearson correlation of the region-mean hourly wind between the downscaled and the raw model is 0.998 to 0.999, and monthly profiles and duration curves of the three variants are almost identical, so the method changes the level by a few percent and not the shape.

## 7. Density correction and cap of the capacity factors

The pipeline calculates the capacity factor from the wind speed at 100 m with a power curve for the sea-level air density, and WindTopo is tuned to the wind at 10 m and extrapolated to 100 m. Both choices raise the capacity factor of high ground. In the Jura box of the phase 2 analysis, the mean speed of WindTopo divided by the mean speed of the Swiss Wind Atlas (both at 100 m) is 0.93 below 1,100 m and 1.37 above 1,500 m, and no dependence on the distance to a crest remained at a given elevation. The missing density correction lowers the mean CF of the E-92/2350 (annual mean of the hourly CF of one pixel, WindTopo 2016, five boxes with 10,662 pixels) by a median of 4.9 % below 800 m and 20.0 % above 2,000 m, relative to the value without correction. After this correction 254 of the 3,901 pixels of the Jura box still have a mean CF above 0.30, so a cap is needed in addition.

The correction leaves the wind speeds and Stage 1 unchanged and acts on the capacity factors only:

- **Density correction:** Stage 2 uses the windpowerlib density correction of the power curve (`power_curve_density_correction`, reference density 1.225 kg/m3) at the standard-atmosphere density of the hub altitude, which is the DEM elevation plus the hub height of 100 m. The curve is tabulated per altitude class of 25 m. The standard atmosphere has no temperature variation, so cold days are denser than assumed.
- **Cap:** Stage 0 computes `cf_cap_scale` once per pixel (0 to 1) from the density-corrected hourly WindTopo series of 2016. The mean CF of a pixel stays unchanged up to the threshold of 0.25 and approaches the cap `cf_cap` of 0.30 asymptotically above it; `cf_cap_scale` is the ratio of the compressed to the original mean CF. Stage 2 multiplies the hourly CF of every downscaled year by it. The hourly sequence is kept, and peaks and low hours scale by the same ratio. Because `cf_cap_scale` is fixed, the mean CF of a single climate year can exceed 0.30 slightly when that year is windier than 2016.
- **Why WindTopo 2016:** Stage 1 maps the model speeds onto the WindTopo 2016 distribution, so the downscaled speeds carry the same excess on ridges as WindTopo.

On the full grid (71,843 valid pixels of 265 m, E-92/2350, WindTopo 2016) the largest mean CF is 0.447 after the density correction and 0.299 after the cap. 560 pixels are above 0.30 before the cap, and `cf_cap_scale` is below 1 at 1,713 pixels (2.4 % of the valid pixels, minimum 0.669). Elevation of the valid pixels ranges from 193 m to 2,713 m (median 1,222 m). The low WindTopo speeds in the Alps relative to the Wind Atlas (speed ratio 0.27 to 0.62) are not investigated.

## 8. Open points

- The reason for rejecting coarse-cell scaling is not yet recorded here.
- The diagnostics in `downscaling_validation_dir` still come from coarse-cell scaling and have to be recomputed with Stage 1.1 after the full run.
- Sources named above are cited from memory of the analysis and are not yet verified: Cannon et al. 2015 (QDM), Lange 2019 (ISIMIP3BASD) and Feigenwinter et al. 2018 (MeteoSwiss Technical Report 270).
