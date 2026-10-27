# Wind downscaling: QDM reference-year issue and options

Notes from the analysis on 2026-09-23 (Stage 1, `wind_bias_correction.py`). They record what was found, the reasoning behind it, and what was decided.

- **Sections 2–4:** numbers computed on the 11 km climate input and on existing validation files.
- **Section 6:** numbers from a 250 m test run on a sub-region (`test_downscaling_region.py`).

---

## 0. How to read the numbers

All numbers in this file use the definitions below. Each table states which area and which quantity it refers to.

### Quantities

| Symbol / term | Meaning | Unit |
|---|---|---|
| Wind, *u* | Wind speed at 100 m height | m/s |
| Mean wind | Time mean over all time steps of one year (3-hourly for the raw 11 km file, hourly otherwise), then averaged over the stated area | m/s |
| u³ | Wind speed cubed. Wind power is proportional to u³, so mean u³ is a rough proxy for available energy without a turbine power curve | m³/s³ |
| CF | Capacity factor: turbine output divided by rated power, computed hourly with the smoothed E-92/2350 power curve of Stage 2 (`compute_smooth_power_curve`), then averaged over the year and the stated area | − (0 to 1) |
| Full-load hours | CF × 8760 h | h/a |
| E_ann | Annual energy of all placed turbines of a mask, summed over nodes (Stage 4 output) | TWh/a |
| P90, 90th percentile | Value exceeded in 10 % of the time steps | m/s |
| Percentile level τ | Probability level of a distribution, e.g. τ = 0.99 is the 99th percentile | − |

### Areas

| Name | Definition |
|---|---|
| 11 km domain | All 21 × 46 = 966 cells of the climate file (lat 45.85–47.85, lon 5.95–10.45), including cells outside Switzerland |
| Valid pixels | The 71,843 WindTopo pixels (~250 m) that contain data. That is 6 % of the WindTopo grid (852 × 1,319); the rest is NaN. The valid pixels lie in 543 of the 966 coarse cells: median 101, maximum 932 pixels per cell. Geometrically a cell could hold about 1,900 pixels ((11 km / 250 m)²). |
| Test region | Jura W + Plateau W, lat 46.45–47.0, lon 6.0–7.3: 13,972 valid pixels in 63 coarse cells |
| Region mean | Mean over all pixels of the stated area, each pixel weighted equally |

### How changes are expressed

| Notation | Meaning |
|---|---|
| "A vs B: +x %" | (A / B − 1) × 100 |
| "points" | Difference between two percentages (percentage points), e.g. +1.0 % vs −3.5 % is 4.5 points |
| "rcp85 vs rcp26" | The rcp85 value divided by the rcp26 value for the **same Nexus year**. The model years behind it can differ (see `year_map`) |
| Factor, e.g. ×0.958 | Multiplicative change: 0.958 means 4.2 % less |
| 1σ year-to-year variability | Standard deviation of the annual values divided by their mean (coefficient of variation) |

---

## 1. Setup as currently implemented

| Item | Value |
|---|---|
| Climate input | CORDEX EUR-11 CNRM-ALADIN63 driven by CNRM-CM5 r1i1p1, variable `wind100m` (m/s), 3-hourly, ~11 km grid, years 2016–2052 (2017 missing in both RCP files) |
| Pre-processing of the input | Already bias-adjusted by C3S: `EmpiricalQuantileMapping(group=time.dayofyear, window=91, kind='*')`, i.e. multiplicative, one correction per day of year with a ±45-day window, reference period 1991–2020 (from the file attributes) |
| Observational reference (`obs`) | WindTopo 2016: 100 m, hourly (8,784 h; 8,760 h after removing Feb 29), ~250 m, one year only |
| Simulated historical (`simh`) | ALADIN model year 2016, taken from **the same RCP file** that is being corrected, interpolated from 3-hourly to hourly with a cubic spline |
| Simulated projection (`simp`) | One ALADIN target year (from `year_map`), same interpolation |
| Method | `cmethods.adjust(method="quantile_delta_mapping", kind="*", n_quantiles=100)`, pixel by pixel; each 250 m pixel takes the values of its nearest 11 km cell |

What cmethods QDM does (python-cmethods 2.3.2, `distribution.py`), per pixel and per target year:

```
epsilon(t) = F_simp(simp(t))                              # rank (0–1) of hour t within the target year itself
out(t)     = F_obs^-1(epsilon) * simp(t) / F_simh^-1(epsilon)
```

- `F_x` is the cumulative distribution of series x. It turns a wind speed into a rank between 0 and 1.
- `F_x^-1` is its inverse. It turns a rank back into a wind speed of series x.
- `out(t)` is therefore the WindTopo wind speed at the same rank, scaled by how much the target year differs from the reference year at that rank.

- **Bins, not quantiles:** `n_quantiles = 100` sets **100 equal-width bins in m/s** between 0 and the pixel's maximum wind speed. At a maximum of about 30 m/s the bins are about 0.3 m/s wide. These are not 100 probability quantiles, so the bins at high wind speeds contain only a few hours of the single year.
- **Time axis:** the output time axis is the `simp` time axis. The hourly sequence is therefore always that of the specific target year of the climate model, which is the intended behaviour (see 4.2).
- **Within a cell:** all pixels of one 11 km cell share the same rank sequence `epsilon(t)`. The result has no variability below 3 h, and no variability within a cell beyond the different WindTopo distributions of the pixels.

### Target years (`year_map`)

The target years are **not** chosen from wind data. They are the "average years" for European costs from the ZenGarden runs. The same years are used for hydro, solar, cooling and the European model, so the downscaled wind must represent **that specific year**, not a climatological average.

Model year used for each Nexus year:

| Nexus year | rcp26 (old → new) | rcp85 (old → new) |
|---|---|---|
| 2030 | 2030 → 2030 | 2030 → **2032** |
| 2040 | 2039 → 2039 | 2042 → **2039** |
| 2050 | 2050 → **2052** | 2048 → **2051** |

The rerun therefore affects rcp26 as well (2052 is new).

---

## 2. Finding: the RCP8.5 vs RCP2.6 difference is a reference-year artefact

Observed in `node_nc_validation/strgrid2017/comparison_rcp26_rcp85_v2.xlsx`.

This is the April 2026 run:
- **Method:** old QDM, with the **old** target years.
- **Mask:** `land3_current`, strgrid2017.
- **Capacity:** the same installed capacity (7,879.55 MW) in both scenarios.

| Nexus year | Model years (rcp26 / rcp85) | E_ann rcp26 (TWh/a) | E_ann rcp85 (TWh/a) | rcp85 vs rcp26 |
|---|---|---|---|---|
| 2030 | 2030 / 2030 | 12.01 | 13.69 | +12.3 % |
| 2040 | 2039 / 2042 | 12.02 | 12.80 | +6.1 % |
| 2050 | 2050 / 2048 | 12.18 | 14.25 | +14.5 % |

For the same model years, the raw 11 km **annual mean wind** differs much less between the scenarios (rcp85 vs rcp26): +2.5 %, −1.2 % and +3.6 %. These numbers come from `wind_speed_3h_11km/annual_means/annual_mean_summary.xlsx`, where the 11 km means were resampled onto the WindTopo grid. Because energy scales roughly with u³, +2.5 % in wind would explain only about +7 % in energy, and the 2040 value would even be negative.

**Cause.** The CMIP5 RCP runs branch from the historical run in 2006. Model year 2016 is therefore a different, unsynchronised weather year in each RCP file.

Statistics of model year 2016, over the whole 11 km domain and all 3-hourly time steps of the year:

| Model year 2016 | rcp26 | rcp85 | rcp85 vs rcp26 |
|---|---|---|---|
| Mean wind (m/s) | 4.304 | 4.173 | −3.0 % |
| P90 wind (m/s) | 8.21 | 7.82 | −4.7 % |
| Mean u³ (m³/s³) | 230.5 | 203.8 | −11.6 % |

**Why this inflates rcp85.** QDM divides by the reference distribution `F_simh^-1`. The rcp85 reference year is calmer, so every rcp85 target year is multiplied by about 4.304 / 4.173 = 1.031 more than its rcp26 counterpart: about +3 % in wind speed, which becomes 6–15 % in energy.

**Check.** The QDM scaling of the mean is approximately `mean(simp) / mean(simh)`. Dividing the rcp85 value of this ratio by the rcp26 value gives +5.8 % (Nexus 2030), +2.8 % (2040) and +7.1 % (2050), using domain means of the old model years. The ordering matches the energy differences in the table above. The difference is therefore sampling noise of one model year, not a climate change signal.

Note: the ALADIN weather in "2016" has no relation to the real weather of 2016, because the model is driven by a free-running GCM. Using the same year for obs and model therefore brings no benefit; one model year is simply one random draw.

### Expected effect with the new years

The table shows an estimated **energy factor** for each target year: the factor by which the downscaled mean u³ changes relative to WindTopo 2016.

- 1.000 means the same energy as WindTopo 2016; 0.958 means 4.2 % less.
- How it was computed: the per-quantile QDM scaling `(Q_simp(τ) / Q_simh(τ))³` over 49 levels (τ = 0.02 … 0.98) and all 966 cells of the 11 km domain, weighted by `Q_simh(τ)³`.
- It is a rough u³ proxy over the whole 11 km domain, without a power curve. Turbines saturate at rated power, and the domain differs from the test region, so these factors are not directly comparable with the CF changes in section 6. Read them as an indication of direction and ranking only.

| Scenario, model year | Current (`simh` = own 2016) | `simh` = 2016–2035, both RCPs mixed (first proposal; not chosen, see section 5) |
|---|---|---|
| rcp26 2030 | 0.958 | 1.068 |
| rcp26 2039 | 0.926 | 1.033 |
| rcp26 2052 | 0.976 | 1.088 |
| rcp85 2032 | 0.868 | 0.857 |
| rcp85 2039 | 0.948 | 0.936 |
| rcp85 2051 | 0.943 | 0.931 |

The new rcp85 years are calm years for wind in this model. For example, 2032 has a domain mean of 4.03 m/s, compared with 4.18 m/s for the average of all rcp85 annual means 2016–2052. That is expected, because the years were chosen for European costs and not for wind. With either method, rcp85 is expected to come out below rcp26 after the rerun.

Annual mean wind over the whole 11 km domain for the relevant model years (the full table covers 2016–2052 for both RCPs):

| Model year | rcp26 mean wind (m/s) | rcp85 mean wind (m/s) |
|---|---|---|
| 2016 (reference) | 4.304 | 4.173 |
| 2030 | 4.254 | 4.363 |
| 2032 | 4.277 | 4.027 |
| 2039 | 4.245 | 4.059 |
| 2051 | 4.245 | 4.116 |
| 2052 | 4.280 | 3.971 |

---

## 3. Other findings

### 3.1 Wind level: WindTopo vs ALADIN

The files `wind_means_diagnostic_*.nc` in `downscaling_validation/` (16 April 2026) were produced with `coarse_cell_group_scaling`. That method was later discarded in favour of QDM, and the validation was not rerun. The files still show the level difference on identical pixels.

Values are annual mean wind at 100 m, averaged over the 71,843 valid pixels. For ALADIN, each pixel takes the value of its nearest 11 km cell.

| Quantity | Mean wind (m/s) |
|---|---|
| WindTopo 2016 (`mean_obs`) | 2.90 |
| ALADIN, old target years (`mean_simp`; range over the 6 scenario-years) | 4.15–4.40 |

On the same pixels, ALADIN (bias-adjusted by C3S at 11 km) is about 44 % windier than WindTopo: about 4.2 vs 2.90 m/s.

- QDM keeps the WindTopo level; `coarse_cell_group_scaling` imposes the ALADIN level.
- This choice has a far larger effect on the capacity factors than any RCP difference.
- The two references (the C3S reference dataset and WindTopo) disagree, and one of them has to be chosen. The Swiss wind atlas (`wind_capacity_factor_atlas.py`, `2_intermediate_files/wind/wind-atlas/cf_mean`) could serve as an independent check.

### 3.2 Why a second quantile mapping is still needed

The C3S adjustment and our QDM do different things:

- **C3S:** bias correction at the **same** scale. It corrects the 11 km model towards an 11 km observational reference.
- **Our step:** **downscaling** from 11 km / 3 h to 250 m / 1 h. It adds the spatial pattern of WindTopo (ridges, valleys, channelling) that the 11 km model cannot resolve.

The second step is therefore necessary. The consequence is that the "bias" our QDM corrects is mainly a scale mismatch plus the disagreement between the two references, and not a model error.

### 3.3 MeteoSwiss Technical Report 270 (Feigenwinter et al. 2018, CH2018 QM)

`data/MeteoSchweiz_Fachbericht_270_final.pdf`. The page numbers are those of the PDF.

- **Method:** empirical QM, additive. The correction function is defined at the 99 percentiles (1st–99th) and linearly interpolated between them. There is a separate function per day of year, each calibrated on a moving 91-day window. Values beyond the 1st/99th percentile get the correction of the 1st/99th percentile (p. 11). The 99-percentile / 91-day setup is described as a way to avoid overfitting (p. 22).
- **Calibration:** 30 years (1981–2010). Stations need data in at least 25 of these 30 years (p. 12, 14). The tails "can be subject to large uncertainties that partly arise from sampling issues" even with 30 years (p. 36).
- **Downscaling caveats:**
  - "QM as such is a bias correction method but can implicitly include a downscaling component" (p. 11).
  - QM misrepresents small-scale variability on short time scales, because model values are translated to finer scales "without any randomization" (p. 37).
  - QM keeps the model's temporal sequence (p. 36).
  - QM does not add changes in local processes such as valley winds or Föhn (p. 37–38).
- **Limits of transfer to our case:** the report only treats **daily** data, and wind only as daily mean **near-surface** (10 m, `sfcWind`) wind at stations. It says nothing about sub-daily (hourly) data or hub-height (100 m) wind. Its recommendations therefore apply to us in principle (long calibration, percentiles, constant tails) but not in every detail.

Sample size for comparison: CH2018 has 30 years × 91 days = about 2,700 daily values per correction function. Our single reference year has 8,760 hourly values, but consecutive hours are strongly correlated, so they carry far less independent information than 8,760 separate days would.

---

## 4. Options discussed

The main goal is to reduce the influence of the single reference year on the profiles without large test runs. All options can be computed per 11 km cell first, which is cheap, and then applied per pixel. Their predicted effect can be estimated on the 11 km data beforehand, as in section 2.

### 4.1 Multi-year model reference (`simh`)

Build `F_simh` from several model years, for example 2016–2035, instead of the single year 2016. As first proposed, the years were pooled over **both** RCPs. Before about 2035 the two scenarios are statistically the same climate, because their forcing has barely diverged. **Decision:** pool per RCP instead, see section 5.

**Is it common?** Yes. Calibrating on 20–30 years is standard practice in bias adjustment and statistical downscaling:

- CH2018 used 30 years (report above).
- Cannon et al. (2015) define QDM on a historical period and a projection period of many years.
- ISIMIP3BASD (Lange 2019) calibrates on 30 years.

A single calibration year is unusual.

**Artefacts carried over, and how to limit them:**

- **Trend inside the window:** the pooled period contains a small forcing trend. For 100 m wind the annual domain means of this model show no clear trend: they vary between about 3.6 and 4.6 m/s from year to year (annual domain means 2016–2052 of both RCPs; section 2 shows a subset), which is much larger than any drift. A shorter window (for example 2016–2030) reduces the risk further.
- **Single obs year:** WindTopo is still a single real year. If real 2016 was windier or calmer than normal, that offset remains in the level. It is the same for every scenario and year, however, so it does not distort the differences between RCPs and years. The current setup has this problem *plus* the model-side noise, and the option removes only the model-side part.
- **Pooling across RCPs:** this is valid only as long as the RCPs do not differ in forcing. That holds for the early period and would not hold for a window reaching 2050.

**Effect on the specific target year:** `simp` remains the single target year. The ratio `simp/simh` then measures how the specific year deviates from the model's present-day climate (the pooled years) rather than from one random year. A windy or calm target year stays windy or calm, and its hourly sequence is unchanged.

### 4.2 Multi-year window for `simp` (probably not needed)

QDM combines two parts:

1. **Rank** (`epsilon`, 0–1): where an hourly value sits within a distribution.
2. **Delta** (`F_simp^-1 / F_simh^-1` at that rank, a factor): how the distribution has shifted at that rank.

At the moment both parts come from the target year alone. The variant would build the future distribution from a window of, for example, ±10 years around the target year and rank the target year's hours within that window. The target year's own sequence and its windiness are still kept (a calm year has low ranks), and the delta becomes less noisy.

The target year must be represented as it is, and that already holds with 4.1 alone. Given that, 4.2 adds complexity for a small gain. It is not pursued unless 4.1 proves insufficient.

### 4.3 Spatial-only transfer function

Use WindTopo 2016 aggregated to each 11 km cell (hourly mean of the valid pixels in that cell) as the "coarse" reference. The resulting transfer function

```
T_pixel(v) = F_obs,pixel^-1( F_obs,coarse(v) )      # coarse wind speed v (m/s) → pixel wind speed (m/s)
```

is learned from the same real hours. It describes only how a 250 m pixel relates to its 11 km cell, with no model noise, and is then applied to the model: `out(t) = T_pixel(simp(t))`.

- This is the cleanest separation of "downscaling" from "bias correction".
- The level then follows ALADIN (about 4.2 m/s mean over the valid pixels) and not WindTopo (2.90 m/s). ALADIN values that exceed the range of the coarse WindTopo series need an extrapolation rule (constant correction).
- The choice between 4.1 and 4.3 is therefore mainly the level question of section 3.1. `coarse_cell_group_scaling`, which was tried and rejected, also uses the ALADIN level. The reasons for rejecting it should be recorded before adopting 4.3.

### 4.4 Percentile-based quantiles with constant tails

Replace the cmethods value bins (100 bins of equal width in m/s) with probability percentiles (99 levels, τ = 0.01 … 0.99). Beyond them, apply the correction of the 1st/99th percentile.

Justification:

- **Equal sample support:** each percentile covers the same share of hours, about 88 of the 8,760 hours. Value bins at high wind speeds may contain only a handful of hours of a single year.
- **CH2018:** this is its setup (report p. 11, 22), chosen explicitly to avoid overfitting.
- **Cannon et al. (2015):** it is the probability-space formulation used for QDM.
- **Tails:** the constant tail treatment avoids unbounded ratios at very low and very high wind speeds.

This requires a small custom QDM implementation instead of `cmethods.adjust`. Because `simh` and `simp` are identical for all pixels of a cell, the ranks and deltas can be computed once per cell (543 cells with valid pixels). Only the WindTopo percentiles are needed per pixel (71,843 pixels), and they are computed once. The result should run faster than the current per-pixel cmethods call.

References to verify before citing:

- Cannon, Sobie and Murdock (2015), *J. Climate* 28, 6938–6959 (QDM).
- Feigenwinter et al. (2018), MeteoSwiss Technical Report 270.
- Gudmundsson et al. (2012), *HESS* 16, 3383–3390 (comparison of QM variants).
- Lange (2019), *GMD* 12, 3055–3070 (ISIMIP3BASD).
- Maraun (2013), *J. Climate* 26, 2137–2143 (QM as downscaling: variance inflation).

---

## 5. Decisions (2026-09-23)

- Keep the **WindTopo level** (QDM family, not 4.3).
- Implement **4.1 + 4.4**. The reference is pooled over the model years 2016–2035 **per RCP, from each RCP's own file**; rcp26 and rcp85 are not mixed. With 2017 missing, that is 19 years = 166,440 hourly values per cell.
- Validate on a test region first. The method is `pooled_percentile_qdm` in `wind_bias_correction.py`; the test is `test_downscaling_region.py`.

## 6. Test region results

**Setup of the test run:**
- **Region:** the test region (section 0), 13,972 valid pixels, or 19 % of all valid pixels, in 63 coarse cells.
- **Turbine:** E-92/2350 power curve.
- **Model years:** the new `year_map`.
- **Output:** figures and README in `data/2_intermediate_files/wind/downscaling_validation/test_region/`. The run takes about 8 min.
- **Exactness:** every method works per pixel or per coarse cell, so the values are exactly what a full run gives for these pixels.

Unless stated otherwise, **CF** below is the mean over the year (8,760 h) and over the 13,972 region pixels. **Raw 11 km** means the model wind of the nearest cell, put through the same power curve without any downscaling. Its level is therefore not comparable with WindTopo, only its changes are.

### Reference year noise

| Quantity (raw 11 km CF, test region) | rcp26 | rcp85 |
|---|---|---|
| Model year 2016 | 0.157 | 0.138 |
| Mean of annual values 2016–2035 (19 years) | 0.153 | 0.141 |
| 2016 vs this mean | +2.6 % | −2.2 % |
| 1σ year-to-year variability of the annual values 2016–2035 | 10.6 % | 12.2 % |

A single reference year can therefore be off by about ±11 % in CF (1σ). The mean of 19 independent years has an uncertainty of about 11 % / √19 ≈ ±2.5 %.

### RCP difference

CF rcp85 vs rcp26 in % for each Nexus year, i.e. `CF(rcp85) / CF(rcp26) − 1`. The underlying model years differ: 2030/2032, 2039/2039, 2052/2051.

| Nexus year | Raw 11 km | Raw 11 km, each year vs its own run's 2016–2035 mean (target) | Old cmethods QDM, ref 2016 | Percentile QDM, ref 2016 | Percentile QDM, ref pooled per RCP |
|---|---|---|---|---|---|
| 2030 | −11.6 | −4.6 | +1.0 | +0.9 | −3.5 |
| 2040 | −8.9 | −1.6 | +2.4 | +2.2 | −1.9 |
| 2050 | −12.4 | −5.6 | +0.6 | +0.6 | −3.9 |

The "target" column is `(CF85,year / CF85,2016–2035) / (CF26,year / CF26,2016–2035) − 1`. It is the RCP difference that remains once each run is measured against its own reference climate, which is what a separate pooled reference per RCP aims at.

How to read it:

- **Pooled reference:** it follows the target column within 0.3–1.7 points. The old method deviates from the target by 5.6, 4.0 and 6.2 points. That is the 2016 noise: +2.6 % (rcp26) vs −2.2 % (rcp85) in the reference year.
- **Percentiles vs value bins (4.4):** old cmethods and "Percentile QDM, ref 2016" differ by at most 0.2 points. 4.4 is kept for methodological reasons (CH2018 setup, constant tails), not because it changes the results.
- **Why the raw 11 km column differs so much:** it also contains the difference between the two runs' reference climates, i.e. the mean raw CF 2016–2035 of 0.141 (rcp85) vs 0.153 (rcp26), or −7.5 %. This part is internal variability of the two runs, not forcing, and a separate reference per RCP removes it by design.
- **Target years:** the new rcp85 years are calm years in their own run. The raw CF of 2032 is −7.1 % and that of 2051 is −9.3 % vs the rcp85 2016–2035 mean. That is why rcp85 ends up below rcp26.

### Level and profiles

Mean CF of each variant relative to WindTopo 2016. WindTopo 2016 in the test region has a CF of 0.146, which is 1,278 full-load hours.

| Scenario, Nexus year (model year) | Old cmethods QDM, ref 2016 | Percentile QDM, ref 2016 | Percentile QDM, ref pooled per RCP |
|---|---|---|---|
| rcp26 2030 (2030) | −3.6 % | −3.6 % | −1.6 % |
| rcp26 2040 (2039) | +1.0 % | +1.0 % | +3.0 % |
| rcp26 2050 (2052) | −5.0 % | −5.0 % | −3.1 % |
| rcp85 2030 (2032) | −2.7 % | −2.7 % | −5.0 % |
| rcp85 2040 (2039) | +3.4 % | +3.3 % | +1.1 % |
| rcp85 2050 (2051) | −4.4 % | −4.4 % | −6.8 % |

- **Level:** all variants stay within −7 % to +3 % of WindTopo. Compared with the old method, the pooled reference raises rcp26 by about 2 % and lowers rcp85 by about 2–2.5 %. That is the removal of the 2016 offset.
- **Sequence:** take the region-mean hourly 100 m wind (8,760 values). Its Pearson correlation between each downscaled variant and the raw model is 0.998–0.999 (column `corr_hourly_with_model` in `summary.csv`). The hourly sequence of the target year is kept.
- **Profiles:** the monthly mean CF (`fig4`) and the sorted hourly region-mean CF (duration curves, `fig5`) are almost identical across the three variants. The method changes the level by a few percent, not the shape.

## 7. Status and open points

- [x] Decide the level: WindTopo.
- [x] Implement 4.1 + 4.4 (`pooled_percentile_qdm`) and test on a region.
- [ ] Record why `coarse_cell_group_scaling` was rejected.
- [ ] Decide if the test result is acceptable, then switch `downscaling_method` in the toml.
- [ ] Rerun Stage 1 and 2 for both RCPs with the new `year_map` (about 2 h plus 6 h), then rerun `validate_downscaling` with the method actually used.
- [ ] Remove or relabel the outdated `coarse_cell_group_scaling` diagnostics in `downscaling_validation/`.
