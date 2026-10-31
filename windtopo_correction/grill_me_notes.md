# Grill-me notes: density correction and cap

One question at a time. Each entry: question, the user's answer, correction by Claude.

## Q1. Why does the density correction lower the mean CF at high altitude?

- Answer: "The pressure is lower at high altitude and the pressure is depending on the wind speed."
- Correct: lower pressure gives thinner air (lower density), and thinner air carries less energy, so the same wind speed gives less power.
- Not correct: pressure does not depend on the wind speed. What depends on the wind speed is the size of the correction (exponent 1/3 up to 7.5 m/s, 2/3 above 12.5 m/s).


## Q2. Does the density correction change the wind speed data?

- Answer: "No, it does not change the wind-speed data."
- Correct. It shifts the power curve per altitude class. Stage 1 and the WindTopo file stay unchanged.

## Q3. What does the cap do to the pixels still above mean CF 0.30 after the density correction?

- Answer: "The cap changes the annual mean so that the CF stays below 0.3."
- Correct. The mean CF of the pixel is compressed (identity up to 0.25, asymptotic towards 0.30 above). The hourly CF series is multiplied by one factor k per pixel.
- Detail: the compression approaches 0.30 and never reaches it. The cap does not touch pixels at or below 0.25.

## Q4. Why can a future year still exceed 0.30 with a fixed k?

- Answer: "They can still exceed. They should only exceed if the wind speeds are much faster than the reference period."
- Correct. k is fixed from the reference period, so a year with higher speeds gives a higher mean CF times the same k.
- Detail: the exceedance is small if the climate change in wind speed is small. Stage 4.4 measures it (maximum mean CF per climate year).

## Q5. What is the reference period for k, and where does its data come from?

- Answer: "I don't know what k is. The reference period is 2016 or 2018 to 2035 from the climate-impacted model data."
- k: one number per pixel (0 to 1) that multiplies the hourly CF of that pixel so that its mean CF follows the cap. k = 1 where the mean CF is at most 0.25.
- Reference years in the pipeline (`[processing] reference_years`): the climate model years used in Stage 1 to build the model reference distribution (2016 to 2035). Stage 1 maps the model to the WindTopo 2016 distribution.
- The plan proposed something else for k: the WindTopo hourly 2016 series (observed target of Stage 1), not the model years. Open: which one to use (see Q6).

## Q6. Which data defines the cap factor: WindTopo 2016 or the model years?

- Name chosen by the user: `cf_cap_scale` (replaces "k" in the plan).
- Answer: the WindTopo dataset.
- Reason: Stage 1 maps the model speeds onto the WindTopo 2016 speed distribution, so the downscaled speeds carry the same ridge excess as WindTopo.
- Flow: (1) compute `cf_cap_scale` per pixel from WindTopo 2016 (density-corrected, then compressed); (2) store it as a TIF; (3) Stage 2 multiplies the hourly CF of every downscaled model year by it.

## Q6b. Are the climate-impacted hourly profiles kept, because only the mean is shifted?

- Mostly yes. The hours, the timing and the climate signal stay. The change is a multiplication of the hourly CF by one number per pixel, not a shift: peaks and low hours scale by the same ratio.
- The density correction changes the shape a little: high speeds are corrected more than low speeds (exponent 1/3 to 2/3).

## Q7. Which check matters more after the rerun: maximum mean CF below 0.30, or the same ranking of the pixels?

- Answer: the mean CF 0.30.
- Note: with a fixed `cf_cap_scale`, single years can exceed 0.30 (Q4). The compression keeps the ranking of the pixels on WindTopo 2016.

## Q8. Which stages are rerun, which stay unchanged?

- Answer: all stages depend on the previous one, but only Stage 2 (the CF computation) is changed.
- Correct for the code: only Stage 2 changes.
- Rerun: Stages 2 to 5, because they use the CF files. Stage 0 and Stage 1 are not rerun, their outputs (WindTopo NetCDF, downscaled speeds) do not change.

## Q9. How would you check that the new Stage 2 code is correct?

- Answer: the annual CF is below 0.3; the hourly profile stays the same, high wind speeds in the same hours as before.
- Good: both are valid checks. Make them numeric: (a) maximum mean CF per pixel on WindTopo 2016 below 0.30; (b) rank correlation of the hourly CF before and after per pixel close to 1.
- Missing checks: (c) no change where mean CF is at most 0.25 and altitude is near sea level (density ratio near 1); (d) CF stays between 0 and 1; (e) NaN pixels stay NaN; (f) the density-corrected curve equals windpowerlib's function (already tested in the experiment).

## Q10. Where do `cf_cap_scale` and the elevation raster live?

- Answer: not recomputed on every run; a file next to the other inputs. Compute it in Stage 0, where the WindTopo mean is already computed, and do not recompute the mean. All precomputing of WindTopo data in one place.
- Claude's view: agreed. Stage 0 (`climate_to_nexus/observations.py`) already writes the NetCDF and the mean TIF and is skipped if the NetCDF exists.
- Detail: `cf_cap_scale` needs the hourly series, not the mean TIF (CF is not linear in speed), so it is a second pass over the NetCDF in blocks. The mean TIF itself is not reused for it.

## Q11. Should Stage 0 detect a stale `cf_cap_scale` and recompute?

- Answer: yes, or check how expensive the computation is.
- Cost (estimate, not measured on the full grid): the five test boxes (10,662 pixels, hourly 2016) took about 1 minute including loading. The full grid has about 1.1 million cells (852 x 1319), so the computation is expected in the range of minutes to under an hour. To be measured on one block before deciding.
- Decision: recompute when the settings change (cap, threshold, hub height, turbine type, DEM), using the existing cache attribute check (`get_cache_attributes`).

## Q11b. Decision on stale detection (revised)

- The user expects `cf_cap_scale` not to change, so no automatic stale detection. Stage 0 skips it when the file exists (as for the NetCDF). Forced recompute stays possible with the existing `recompute_cached_files` setting.
- The settings (cap, threshold, hub height, turbine type) are written into the TIF tags for inspection only.
- The runtime is timed on one small block during implementation.

## Q12. Download the DEM tiles in the pipeline or manual input?

- Answer: manual input, like the other data. The tiles go to `data/1_inputs/dem/copernicus_glo30/`.

## Q13. Only one turbine type?

- Answer: only E-92/2350.
- Consequence: one `cf_cap_scale` file is enough. `turbine_type` stays a setting (`[processing] turbine_type`) and is stored in the file tags, so a different type is detectable by eye.

## Q14. Why is the density computed at elevation + 100 m?

- Answer: hub height.
- Correct. 100 m is also the height of the WindTopo speed, so speed and density refer to the same height. It is a setting (hub height, m) named once in `constants.py`.

## Q15. What changes in Stage 3 placement (minimum mean CF 0.12)?

- Answer: nothing, as it does not impact parcels with low CF.
- Not correct: the density correction lowers the mean CF of every pixel by about 5 % (below 800 m) to 20 % (above 2000 m). A pixel at 0.13 can fall below 0.12 and drop out, so the number of placed turbines changes at the margin, most at high altitude.
- The cap only changes pixels above 0.25. Those stay placeable but with a lower mean CF.
- Check in Stage 4.4: placed turbine count and mean CF of the placed turbines, before vs after.

## Q16. Which independent data do we compare the final mean CF against?

- Answer: the climate-impacted, not downscaled 3 h input data (11 km model).
- Useful as a coarse check: the mean CF averaged over each 11 km cell should stay in the range of the CF from the 11 km speeds. It shows that Stage 1 and 2 do not distort the climate signal.
- Limits: the 11 km model has no ridges and no density at 265 m, so it cannot tell whether the ridge excess or the density is right. The Wind Atlas (speed and CF at 100 m) is the only fine-scale reference we have.

## Q17. Wind Atlas as a second check?

- Answer: only the 11 km data.
- Decision: validation compares the 11 km cell means of the corrected mean CF with the CF from the 11 km model speeds. The Wind Atlas is not used for validation. It stays in the experiments as a reference for the analysis.

## Q18. Paths of the elevation raster and `cf_cap_scale`

- Answer: add them to `[paths]` of the playlist TOMLs (`run_pipeline.toml` and the other two), like the other inputs.

## Q19. Where do the settings live?

- Answer: cap to the TOML; threshold and hub height to `constants.py`.
- Note: cap (0.30) and threshold (0.25) form one pair in the compression formula. Splitting them is the user's decision.

## Q20. What if the cap in the TOML changes (or is set below the threshold)?

- Answer: recompute the Stage 0 `cf_cap_scale`; Stage 0 should notice that the cap changed.
- This revises Q11b: the cap is a TOML setting that can change, so Stage 0 compares the cap stored in the file tags with the TOML value and recomputes on a difference (existing cache attribute check).
- Open: a cap not above the threshold (0.25) has no meaning for the compression formula. Proposal: raise an error.

## Q21. Raise an error if the cap is not above the threshold?

- Answer: yes. The check runs when the configuration is read.

## Q22. Tests before the full pipeline run

- Answer: a run of the small playlist.
- Open: whether the unit tests (plan 4.3) are also required (see Q23).

## Q23. Unit tests also required?

- User: "idk, what do you think."
- Claude recommends yes. Unit tests run in seconds, and they catch errors the small run can hide (scale above 1, NaN pixels, CF above 1, cap not above threshold). The repository already has `tests/climate_to_nexus/` and its tests pass.
- Status: waiting for the user's confirmation.

## Q24. Both unit tests and the small playlist run required?

- Answer: yes.

## Decisions (summary)

1. Wind speeds and Stage 1 stay unchanged. Only Stage 2 changes. Stages 2 to 5 are rerun.
2. Density correction: windpowerlib `power_curve_density_correction`, standard-atmosphere density at DEM elevation + 100 m (hub height, also the height of the WindTopo speed).
3. Cap: compression of the mean CF (threshold 0.25, cap 0.30). The scale `cf_cap_scale` is computed once from WindTopo 2016 hourly (density-corrected) and multiplies the hourly CF of every downscaled model year.
4. Stage 0 computes elevation raster and `cf_cap_scale` next to the existing mean TIF; recompute when the cap in the TOML changes; skipped otherwise.
5. Settings: cap in the TOML; threshold and hub height in `constants.py`; error if the cap is not above the threshold. Paths in `[paths]` of the three playlist TOMLs.
6. DEM tiles: manual input in `data/1_inputs/dem/copernicus_glo30/`.
7. One turbine type: E-92/2350.
8. Validation: maximum mean CF below 0.30 on WindTopo 2016; hourly rank correlation close to 1; 11 km cell means against the 11 km model CF; placed turbine count and mean CF (Stage 3).
9. Tests: unit tests plus a small playlist run before the full run.

## Open points

- Naming: `cf_cap_scale` chosen; confirm the other names at implementation.
- Time one small block of the `cf_cap_scale` computation.
- Low WindTopo speeds in the Alps (not investigated).
