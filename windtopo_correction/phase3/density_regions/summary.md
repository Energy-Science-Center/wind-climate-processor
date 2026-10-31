# Air density test on five regions

Area: five boxes of about 25 km x 25 km (10662 valid WindTopo pixels of about 265 m in total). WindTopo hourly 2016, E-92/2350. D = hourly speed times (rho / rho0)^(1/3), rho from the standard atmosphere at the pixel elevation (Copernicus 30 m DEM), rho0 = 1.225 kg/m3. CF (-) = mean CF of the pixel; speeds in m/s; medians per box or band. Percentages refer to the median mean CF without D in the same group. Wind Atlas speed is the mean speed at 100 m (m/s); Wind Atlas CF is the mean CF (-) of an unstated turbine type. Both are averaged onto the WindTopo grid.

## Per box

| box | n | elev_min | elev_median | elev_max | rho_over_rho0 | cf_std | cf_density | max_cf_std | max_cf_density | change in median CF (%) | pixels > 0.30 without / with D |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Jura (phase 2 box) | 3901 | 368.000 | 1202.360 | 1649.243 | 0.890 | 0.212 | 0.198 | 0.478 | 0.454 | -6.544 | 423 / 295 |
| Jura north (Chasseral area) | 2521 | 427.856 | 832.464 | 1572.987 | 0.922 | 0.111 | 0.106 | 0.409 | 0.386 | -4.759 | 55 / 37 |
| Valais / Bernese Alps | 752 | 622.536 | 1929.192 | 2706.531 | 0.827 | 0.032 | 0.027 | 0.383 | 0.351 | -16.108 | 6 / 3 |
| Gotthard / Urseren | 1000 | 1206.076 | 1929.537 | 2608.611 | 0.827 | 0.033 | 0.028 | 0.365 | 0.330 | -17.073 | 6 / 3 |
| Graubunden | 2488 | 594.182 | 1739.438 | 2480.405 | 0.843 | 0.016 | 0.013 | 0.242 | 0.219 | -15.661 | 0 / 0 |

## All boxes by elevation band (m)

| band | n | rho_over_rho0 | cf_std | cf_density | v_wt | v_atlas | cf_atlas | change in median CF (%) | speed WindTopo / atlas | CF WindTopo / atlas, standard | CF WindTopo / atlas, with D |
|---|---|---|---|---|---|---|---|---|---|---|---|
| < 800 | 1973 | 0.943 | 0.104 | 0.100 | 3.505 | 4.787 | 0.159 | -3.539 | 0.732 | 0.653 | 0.630 |
| 800-1200 | 2454 | 0.903 | 0.144 | 0.134 | 4.184 | 4.288 | 0.118 | -6.734 | 0.976 | 1.222 | 1.139 |
| 1200-1600 | 3189 | 0.877 | 0.227 | 0.210 | 5.352 | 4.644 | 0.148 | -7.290 | 1.152 | 1.537 | 1.425 |
| 1600-2000 | 1781 | 0.836 | 0.023 | 0.019 | 1.794 | 4.399 | 0.132 | -17.109 | 0.408 | 0.174 | 0.144 |
| > 2000 | 1265 | 0.810 | 0.036 | 0.030 | 2.264 | 4.453 | 0.137 | -18.254 | 0.509 | 0.265 | 0.217 |

## Speed and CF ratio to the Wind Atlas per box and band (bands with at least 30 pixels)

| box | band | n | speed WindTopo / atlas | CF WindTopo / atlas, standard | CF WindTopo / atlas, with D |
|---|---|---|---|---|---|
| Jura (phase 2 box) | < 800 | 721 | 0.892 | 0.973 | 0.927 |
| Jura (phase 2 box) | 800-1200 | 1206 | 1.072 | 1.458 | 1.361 |
| Jura (phase 2 box) | 1200-1600 | 1958 | 1.217 | 1.705 | 1.585 |
| Jura north (Chasseral area) | < 800 | 1103 | 0.681 | 0.602 | 0.582 |
| Jura north (Chasseral area) | 800-1200 | 938 | 0.903 | 1.073 | 1.005 |
| Jura north (Chasseral area) | 1200-1600 | 480 | 1.062 | 1.276 | 1.188 |
| Valais / Bernese Alps | 1200-1600 | 103 | 0.545 | 0.381 | 0.330 |
| Valais / Bernese Alps | 1600-2000 | 279 | 0.546 | 0.333 | 0.278 |
| Valais / Bernese Alps | > 2000 | 324 | 0.434 | 0.152 | 0.121 |
| Gotthard / Urseren | 1200-1600 | 120 | 0.540 | 0.351 | 0.298 |
| Gotthard / Urseren | 1600-2000 | 472 | 0.623 | 0.497 | 0.415 |
| Gotthard / Urseren | > 2000 | 408 | 0.599 | 0.380 | 0.307 |
| Graubunden | < 800 | 122 | 0.573 | 0.231 | 0.211 |
| Graubunden | 800-1200 | 291 | 0.377 | 0.093 | 0.083 |
| Graubunden | 1200-1600 | 528 | 0.270 | 0.051 | 0.043 |
| Graubunden | 1600-2000 | 1014 | 0.338 | 0.110 | 0.092 |
| Graubunden | > 2000 | 533 | 0.477 | 0.257 | 0.210 |