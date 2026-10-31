# Density corrections compared: fixed exponent 1/3 and windpowerlib

Area: five boxes of about 25 km x 25 km (10662 valid WindTopo pixels of about 265 m), WindTopo hourly 2016, E-92/2350, smoothed curve. Altitude: Copernicus 30 m DEM averaged to the pixel; hub altitude = elevation + 100 m. Density: standard atmosphere, reference 1.225 kg/m3. Columns: cf_std = no correction; cf_third_ground = speed x (rho/rho0)^(1/3) at the ground elevation; cf_third_hub = the same at the hub altitude; cf_wpl_hub = windpowerlib density correction of the power curve at the hub altitude, evaluated per altitude class of 25 m. CF (-) = mean CF of the pixel, medians per group; percentages refer to the median mean CF without correction, the last column to cf_third_hub.

Maximum absolute difference to windpowerlib.power_curve_density_correction on 2000 speeds at 1600 m: 0.00e+00

## Per box

| box | n | cf_std | cf_third_ground | cf_third_hub | cf_wpl_hub | change cf_third_ground (%) | change cf_third_hub (%) | change cf_wpl_hub (%) | windpowerlib vs 1/3 at hub (%) |
|---|---|---|---|---|---|---|---|---|---|
| Jura (phase 2 box) | 3901 | 0.212 | 0.198 | 0.197 | 0.194 | -6.544 | -7.119 | -8.502 | -1.489 |
| Jura north (Chasseral area) | 2521 | 0.111 | 0.106 | 0.105 | 0.105 | -4.759 | -5.461 | -6.140 | -0.718 |
| Valais / Bernese Alps | 752 | 0.032 | 0.027 | 0.027 | 0.026 | -16.108 | -16.900 | -18.182 | -1.543 |
| Gotthard / Urseren | 1000 | 0.033 | 0.028 | 0.027 | 0.027 | -17.073 | -17.901 | -18.632 | -0.891 |
| Graubunden | 2488 | 0.016 | 0.013 | 0.013 | 0.013 | -15.661 | -16.575 | -17.097 | -0.626 |

## All boxes by elevation band (m)

| band | n | cf_std | cf_third_ground | cf_third_hub | cf_wpl_hub | change cf_third_ground (%) | change cf_third_hub (%) | change cf_wpl_hub (%) | windpowerlib vs 1/3 at hub (%) |
|---|---|---|---|---|---|---|---|---|---|
| 1200-1600 | 3189 | 0.227 | 0.210 | 0.209 | 0.205 | -7.290 | -7.845 | -9.433 | -1.724 |
| < 800 | 1973 | 0.104 | 0.100 | 0.099 | 0.099 | -3.539 | -4.253 | -4.942 | -0.719 |
| 800-1200 | 2454 | 0.144 | 0.134 | 0.133 | 0.132 | -6.734 | -7.393 | -8.492 | -1.187 |
| 1600-2000 | 1781 | 0.023 | 0.019 | 0.019 | 0.019 | -17.109 | -17.923 | -18.868 | -1.151 |
| > 2000 | 1265 | 0.036 | 0.030 | 0.029 | 0.029 | -18.254 | -19.125 | -19.960 | -1.032 |

## Pixels with mean CF above 0.30

| box | cf_std | cf_third_ground | cf_third_hub | cf_wpl_hub | n |
|---|---|---|---|---|---|
| Jura (phase 2 box) | 423 | 295 | 284 | 254 | 3901 |
| Jura north (Chasseral area) | 55 | 37 | 36 | 30 | 2521 |
| Valais / Bernese Alps | 6 | 3 | 3 | 2 | 752 |
| Gotthard / Urseren | 6 | 3 | 3 | 1 | 1000 |
| Graubunden | 0 | 0 | 0 | 0 | 2488 |

Per pixel, windpowerlib vs 1/3 at hub (pixels with cf_third_hub above 0.02): median -1.45 %, 5th to 95th percentile -2.49 to -0.41 %.