# Phase 2: hourly statistics around the strongest ridge clusters

Area: test box lat 46.466 to 46.723 degN, lon 6.127 to 6.469 degE (about 28 km N-S x 24 km E-W) in the western Jura; 3901 valid WindTopo pixels of about 265 m. The box covers clusters 60, 63 and 59 of phase 1 with a margin of 10 km. Data: hourly 100 m wind speed 2016 (m/s, variable historical_wind_speed), 8760 hours (Feb 29 dropped). Mean CF = annual mean of the hourly CF of one pixel (E-92/2350, smoothed curve); full-load hours = sum of the hourly CF over 8760 h. Hours at rated = hours with CF >= 0.99.

Groups by distance to the nearest core pixel. Core = 158 pixels in the box with mean speed >= 6.90 m/s (top 0.5 % of the 71843 valid pixels of Switzerland). Group statistics are medians (and maxima) over the pixels of the group.

## Group table

| group | n_pixels | mean_speed_ms (median) | mean_speed_ms (max) | max_hourly_speed_ms (max) | hours_above_25ms (median) | hours_above_25ms (max) |
|---|---|---|---|---|---|---|
| core | 158 | 7.247 | 8.989 | 31.286 | 6.000 | 66 |
| ring 1 (<= 1 km) | 784 | 5.828 | 6.896 | 29.990 | 0.000 | 14 |
| ring 2 (1-3 km) | 1292 | 4.966 | 6.835 | 28.950 | 0.000 | 9 |
| ring 3 (3-10 km) | 1620 | 4.804 | 6.721 | 31.761 | 0.000 | 15 |

| group | share_hours_at_rated (median) | mean_cf (median) | mean_cf (max) | full_load_hours (median) | full_load_hours (max) | atlas_mean_cf (median) |
|---|---|---|---|---|---|---|
| core | 0.067 | 0.369 | 0.477 | 3233.082 | 4182.814 | 0.188 |
| ring 1 (<= 1 km) | 0.025 | 0.265 | 0.350 | 2318.564 | 3068.353 | 0.151 |
| ring 2 (1-3 km) | 0.012 | 0.200 | 0.355 | 1751.937 | 3114.012 | 0.129 |
| ring 3 (3-10 km) | 0.009 | 0.193 | 0.329 | 1693.385 | 2882.015 | 0.148 |

## Distribution shape relative to ring 3

Group median of the pixel statistic divided by the ring 3 median (-). No elevation file is available, so ring 3 is not matched in elevation; the Wind Atlas mean CF ratio is the independent comparison.

| group | p50 ratio | p90 ratio | p99 ratio | max ratio | mean CF ratio | atlas CF ratio |
|---|---|---|---|---|---|---|
| core | 1.562 | 1.457 | 1.382 | 1.247 | 1.909 | 1.274 |
| ring 1 (<= 1 km) | 1.252 | 1.161 | 1.144 | 1.096 | 1.369 | 1.023 |
| ring 2 (1-3 km) | 1.058 | 1.010 | 1.034 | 1.036 | 1.035 | 0.873 |

## Profile of mean CF with distance (0.5 km bins, all pixels within 10 km)

| dist_mid_km | n | cf_median | cf_p10 | cf_p90 | cf_max | atlas_median | speed_median |
|---|---|---|---|---|---|---|---|
| 0.250 | 480 | 0.326 | 0.252 | 0.383 | 0.477 | 0.170 | 6.625 |
| 0.750 | 462 | 0.235 | 0.145 | 0.303 | 0.344 | 0.142 | 5.488 |
| 1.250 | 353 | 0.222 | 0.103 | 0.281 | 0.355 | 0.127 | 5.272 |
| 1.750 | 340 | 0.202 | 0.105 | 0.261 | 0.318 | 0.125 | 5.068 |
| 2.250 | 354 | 0.188 | 0.065 | 0.262 | 0.325 | 0.133 | 4.796 |
| 2.750 | 245 | 0.189 | 0.084 | 0.253 | 0.303 | 0.134 | 4.758 |
| 3.250 | 242 | 0.187 | 0.085 | 0.253 | 0.318 | 0.141 | 4.723 |
| 3.750 | 191 | 0.193 | 0.083 | 0.249 | 0.276 | 0.148 | 4.804 |
| 4.250 | 125 | 0.187 | 0.118 | 0.237 | 0.268 | 0.150 | 4.759 |
| 4.750 | 140 | 0.183 | 0.072 | 0.253 | 0.286 | 0.157 | 4.728 |
| 5.250 | 138 | 0.163 | 0.061 | 0.240 | 0.286 | 0.160 | 4.389 |
| 5.750 | 111 | 0.158 | 0.042 | 0.244 | 0.323 | 0.140 | 4.316 |
| 6.250 | 155 | 0.179 | 0.093 | 0.252 | 0.329 | 0.142 | 4.650 |
| 6.750 | 142 | 0.197 | 0.102 | 0.256 | 0.306 | 0.147 | 4.897 |
| 7.250 | 92 | 0.210 | 0.107 | 0.258 | 0.293 | 0.146 | 5.056 |
| 7.750 | 83 | 0.226 | 0.163 | 0.284 | 0.317 | 0.135 | 5.302 |
| 8.250 | 87 | 0.219 | 0.084 | 0.276 | 0.324 | 0.141 | 5.183 |
| 8.750 | 57 | 0.218 | 0.146 | 0.287 | 0.306 | 0.159 | 5.277 |
| 9.250 | 48 | 0.249 | 0.092 | 0.291 | 0.310 | 0.172 | 5.671 |
| 9.750 | 9 | 0.141 | 0.061 | 0.280 | 0.286 | 0.179 | 4.168 |

Pixels above mean CF 0.30 in the box: 422 (core 158, ring 1 213, ring 2 34, ring 3 17); above 0.25: 1096.

Figures: `fig1_groups_map.png`, `fig2_duration_curves.png`, `fig3_shape_ratios.png`, `fig4_cf_profile.png`. Per-pixel table: `per_pixel.csv`.