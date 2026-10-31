# Phase 1: WindTopo ridge analysis

Area: Switzerland, 71843 valid WindTopo pixels (about 265 m, EPSG:4326, 852 x 1319 grid). Mean speed = annual mean of the hourly wind_speed_100m 2016 (m/s). Proxy CF = E-92/2350 smoothed power curve evaluated at the mean speed (-); it ranks pixels, the true mean CF follows in phase 2.

## Top pixels by mean speed (percentages refer to the number of valid pixels)

| top_share_of_valid_pixels | threshold_mean_speed_ms | n_pixels | max_mean_speed_ms | lat_min | lat_max | lon_min | lon_max | proxy_cf_at_threshold |
|---|---|---|---|---|---|---|---|---|
| 0.1 % | 7.4950 | 72 | 9.0105 | 46.5671 | 47.1314 | 6.2735 | 7.0556 | 0.3555 |
| 0.5 % | 6.8980 | 360 | 9.0105 | 46.2100 | 47.1576 | 6.0823 | 9.1761 | 0.2739 |
| 1 % | 6.5091 | 719 | 9.0105 | 46.2100 | 47.2695 | 6.0823 | 9.5306 | 0.2275 |

Full list of the top 1 % pixels: `top1pct_pixels.csv`. Median mean speed of all valid pixels: 2.74 m/s; maximum: 9.01 m/s; maximum proxy CF: 0.594.

## Clusters of the top 0.5 % (8-connected), ranked by the maximum mean speed in the cluster

| id | n_pixels | cluster_mean_speed_ms | max_mean_speed_ms | lat_min | lat_max | lon_min | lon_max | lat_c | lon_c |
|---|---|---|---|---|---|---|---|---|---|
| 60 | 87 | 7.4540 | 9.0105 | 46.5779 | 46.6279 | 6.2961 | 6.3378 | 46.6038 | 6.3136 |
| 63 | 27 | 7.2574 | 8.4881 | 46.5564 | 46.5850 | 6.2578 | 6.2926 | 46.5710 | 6.2772 |
| 59 | 8 | 7.4055 | 8.2641 | 46.6231 | 46.6326 | 6.3273 | 6.3378 | 46.6285 | 6.3326 |
| 46 | 5 | 7.3320 | 8.2468 | 46.7802 | 46.7850 | 6.4629 | 6.4733 | 46.7824 | 6.4688 |
| 19 | 25 | 7.3746 | 8.0530 | 46.9993 | 47.0350 | 6.8036 | 6.8349 | 47.0191 | 6.8171 |
| 43 | 9 | 7.3754 | 7.9753 | 46.8517 | 46.8612 | 6.5429 | 6.5568 | 46.8568 | 6.5496 |
| 64 | 8 | 7.4888 | 7.9281 | 46.5660 | 46.5779 | 6.3030 | 6.3169 | 46.5731 | 6.3104 |
| 9 | 3 | 7.4831 | 7.8470 | 47.1279 | 47.1326 | 7.0504 | 7.0608 | 47.1306 | 7.0556 |

Strongest cluster: 87 pixels, cluster mean 7.45 m/s, maximum 9.01 m/s. Bounding box: lat 46.5779 to 46.6279 degN, lon 6.2961 to 6.3378 degE (about 5.6 km N-S x 3.2 km E-W).

## Comparison with the Swiss Wind Atlas

The Wind Atlas mean CF (-) from `climate_cf_mean_wind_atlas_resampled.tif` (grid about 91 m E-W x 134 m N-S) is averaged onto the WindTopo grid (rasterio `Resampling.average`). The turbine type behind the Wind Atlas CF is not stated in the file. WindTopo is shown as proxy CF (-), so both axes are dimensionless.

- Common pixels: 71843 of 71843 valid WindTopo pixels.
- Spearman rank correlation: 0.41; Pearson: 0.31.
- Mean difference, WindTopo proxy CF minus Wind Atlas mean CF, all common pixels: -0.091 (-).
- Top 0.5 % WindTopo pixels (common pixels): proxy CF 0.328, Wind Atlas mean CF 0.197, difference +0.131 (-).
- Maximum over common pixels: proxy CF 0.594, Wind Atlas mean CF 0.401. Pixels above 0.30: proxy 231, Wind Atlas 325.

Figures: `fig1_map_top_pixels.png`, `fig2_hist_tail.png`, `fig3_atlas_comparison.png`.