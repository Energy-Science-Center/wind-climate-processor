# Density correction (D) and D + S1 cap on the test box

Area: phase 2 test box, 3901 pixels of about 265 m, hourly WindTopo 2016, E-92/2350. D = hourly speed times (rho / rho0)^(1/3), rho from the standard atmosphere at the pixel elevation (Copernicus 30 m DEM). D+S1 = D, then a per-pixel scale of the hourly series so that the mean CF equals compress(mean CF of D) with thr 0.25, cap 0.3. CF (-) = mean CF of the pixel; medians per bin. The speed ratio is the median mean speed (m/s) of WindTopo over the median Wind Atlas mean speed at 100 m (m/s) of the same pixels; D does not change speeds.

## By elevation band

| elev_band | n | median CF original | median CF D | median CF D+S1 | max CF original | max CF D | max CF D+S1 | pixels > 0.30 original / D / D+S1 | median speed ratio to atlas original / D+S1 |
|---|---|---|---|---|---|---|---|---|---|
| < 1100 m | 1327 | 0.159 | 0.150 | 0.150 | 0.329 | 0.317 | 0.287 | 4 / 2 / 0 | 0.93 / 0.91 |
| 1100-1300 m | 1281 | 0.212 | 0.197 | 0.197 | 0.362 | 0.342 | 0.292 | 51 / 32 / 0 | 1.14 / 1.10 |
| 1300-1500 m | 1164 | 0.260 | 0.241 | 0.241 | 0.426 | 0.407 | 0.298 | 257 / 168 / 0 | 1.24 / 1.18 |
| > 1500 m | 129 | 0.351 | 0.328 | 0.290 | 0.478 | 0.454 | 0.299 | 111 / 93 / 0 | 1.37 / 1.20 |

## By phase 2 group

| group_name | n | median CF original | median CF D | median CF D+S1 | max CF original | max CF D | max CF D+S1 | pixels > 0.30 original / D / D+S1 | median speed ratio to atlas original / D+S1 |
|---|---|---|---|---|---|---|---|---|---|
| beyond 10 km | 47 | 0.123 | 0.118 | 0.118 | 0.209 | 0.203 | 0.203 | 0 / 0 / 0 | 0.74 / 0.73 |
| core | 158 | 0.369 | 0.347 | 0.293 | 0.478 | 0.454 | 0.299 | 158 / 158 / 0 | 1.41 / 1.20 |
| ring 1 | 784 | 0.265 | 0.245 | 0.245 | 0.351 | 0.330 | 0.290 | 214 / 121 / 0 | 1.24 / 1.19 |
| ring 2 | 1292 | 0.200 | 0.186 | 0.186 | 0.356 | 0.333 | 0.291 | 34 / 11 / 0 | 1.13 / 1.09 |
| ring 3 | 1620 | 0.194 | 0.180 | 0.180 | 0.329 | 0.317 | 0.287 | 17 / 5 / 0 | 1.03 / 1.00 |

## After Stage 1 (rcp26, pooled percentile QDM, reference years 2016-2035, Nexus years 2030, 2040, 2050)

| group | variant | median mean CF | max mean CF | pixel-years above 0.30 | pixel-years |
|---|---|---|---|---|---|
| core | original | 0.367 | 0.488 | 474 | 474 |
| core | D | 0.345 | 0.465 | 474 | 474 |
| core | D+S1 | 0.290 | 0.312 | 71 | 474 |
| ring 1 | original | 0.263 | 0.358 | 627 | 2352 |
| ring 1 | D | 0.243 | 0.337 | 331 | 2352 |
| ring 1 | D+S1 | 0.243 | 0.301 | 3 | 2352 |
| ring 2 | original | 0.198 | 0.364 | 100 | 3876 |
| ring 2 | D | 0.184 | 0.342 | 33 | 3876 |
| ring 2 | D+S1 | 0.184 | 0.299 | 0 | 3876 |
| ring 3 | original | 0.191 | 0.337 | 43 | 4860 |
| ring 3 | D | 0.178 | 0.325 | 12 | 4860 |
| ring 3 | D+S1 | 0.178 | 0.295 | 0 | 4860 |

S1 on top of D changes 793 pixels (20.3 % of the box); scale range 0.729 to 1.