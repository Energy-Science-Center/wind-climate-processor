# Air density effect on the mean CF, test box

Area: phase 2 test box, 3901 pixels of about 265 m, hourly WindTopo 2016, E-92/2350. Elevation from the Copernicus 30 m DEM (m, averaged to the pixel); density from the standard atmosphere, no temperature data. Speed scaled by (rho / rho0)^(1/3). Percentages refer to the median mean CF of the same band without correction. Medians per elevation band (m).

| elev_band | n | rho_over_rho0 | cf_standard | cf_density_corrected | max_cf_standard | max_cf_density_corrected | change in median CF (%) |
|---|---|---|---|---|---|---|---|
| < 800 | 721 | 0.935 | 0.158 | 0.151 | 0.264 | 0.254 | -4.722 |
| 800-1000 | 285 | 0.917 | 0.154 | 0.145 | 0.329 | 0.317 | -6.052 |
| 1000-1200 | 921 | 0.896 | 0.184 | 0.172 | 0.330 | 0.314 | -6.987 |
| 1200-1400 | 1556 | 0.880 | 0.240 | 0.223 | 0.381 | 0.361 | -7.069 |
| 1400-1600 | 402 | 0.867 | 0.322 | 0.299 | 0.450 | 0.425 | -7.104 |
| > 1600 | 16 | 0.854 | 0.431 | 0.406 | 0.478 | 0.454 | -5.654 |

Pixels above mean CF 0.30: 423 without, 295 with the density correction. Maximum mean CF: 0.478 without, 0.454 with.