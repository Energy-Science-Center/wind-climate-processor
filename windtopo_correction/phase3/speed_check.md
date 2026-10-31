# WindTopo against the Wind Atlas mean speed at 100 m

Wind Atlas: `v_mean_100m.tif` (mean speed at 100 m in m/s, 100 m grid, EPSG:2056), averaged onto the WindTopo grid. WindTopo: mean of the hourly 100 m speed 2016 (m/s). Medians per bin.

## Switzerland (71843 pixels of about 265 m), by Wind Atlas mean speed

| bin | n | atlas_median | windtopo_median | windtopo_p90 | windtopo_max | windtopo / atlas (medians) |
|---|---|---|---|---|---|---|
| (1.0, 2.0] | 315 | 1.868 | 1.237 | 2.081 | 2.723 | 0.662 |
| (2.0, 3.0] | 7108 | 2.722 | 1.642 | 2.845 | 5.735 | 0.603 |
| (3.0, 4.0] | 19859 | 3.542 | 2.236 | 3.756 | 7.442 | 0.631 |
| (4.0, 5.0] | 33234 | 4.543 | 3.236 | 5.071 | 8.247 | 0.712 |
| (5.0, 6.0] | 10445 | 5.226 | 3.423 | 5.663 | 9.011 | 0.655 |
| (6.0, 7.0] | 847 | 6.234 | 2.492 | 4.596 | 7.812 | 0.400 |
| (7.0, 8.0] | 35 | 7.170 | 2.675 | 4.678 | 7.847 | 0.373 |

## Test box by terrain class from the DEM (TPI over 3 km, independent of the wind)

| terrain | n | WindTopo (m/s) | Wind Atlas (m/s) | ratio of medians |
|---|---|---|---|---|
| valley / basin (TPI3 < -20 m) | 840.000 | 4.479 | 4.132 | 1.084 |
| flat / mid-slope (-20 to 20 m) | 1012.000 | 4.742 | 4.476 | 1.059 |
| upper slope (20 to 50 m) | 680.000 | 5.242 | 4.564 | 1.149 |
| ridge / crest (TPI3 > 50 m) | 1369.000 | 5.828 | 4.916 | 1.186 |

## Test box by elevation band and terrain class (classes with at least 20 pixels)

| elev_band | terrain | n | WindTopo (m/s) | Wind Atlas (m/s) | ratio of medians |
|---|---|---|---|---|---|
| < 1100 m | valley / basin (TPI3 < -20 m) | 577.000 | 4.265 | 4.171 | 1.022 |
| < 1100 m | flat / mid-slope (-20 to 20 m) | 479.000 | 4.278 | 4.867 | 0.879 |
| < 1100 m | upper slope (20 to 50 m) | 163.000 | 4.641 | 4.806 | 0.966 |
| < 1100 m | ridge / crest (TPI3 > 50 m) | 108.000 | 4.838 | 4.963 | 0.975 |
| 1100-1300 m | valley / basin (TPI3 < -20 m) | 162.000 | 4.659 | 4.019 | 1.159 |
| 1100-1300 m | flat / mid-slope (-20 to 20 m) | 382.000 | 5.027 | 4.345 | 1.157 |
| 1100-1300 m | upper slope (20 to 50 m) | 359.000 | 5.303 | 4.539 | 1.168 |
| 1100-1300 m | ridge / crest (TPI3 > 50 m) | 378.000 | 5.462 | 4.984 | 1.096 |
| 1300-1500 m | valley / basin (TPI3 < -20 m) | 101.000 | 5.315 | 4.141 | 1.283 |
| 1300-1500 m | flat / mid-slope (-20 to 20 m) | 151.000 | 5.583 | 4.305 | 1.297 |
| 1300-1500 m | upper slope (20 to 50 m) | 158.000 | 5.639 | 4.469 | 1.262 |
| 1300-1500 m | ridge / crest (TPI3 > 50 m) | 754.000 | 5.995 | 4.856 | 1.234 |
| > 1500 m | ridge / crest (TPI3 > 50 m) | 129.000 | 7.024 | 5.126 | 1.370 |

## Test box by phase 2 group (defined from WindTopo speed)

| group_name | n | WindTopo (m/s) | Wind Atlas (m/s) | ratio of medians |
|---|---|---|---|---|
| beyond 10 km | 47.000 | 3.781 | 5.125 | 0.738 |
| core | 158.000 | 7.247 | 5.133 | 1.412 |
| ring 1 | 784.000 | 5.828 | 4.690 | 1.243 |
| ring 2 | 1292.000 | 4.966 | 4.411 | 1.126 |
| ring 3 | 1620.000 | 4.804 | 4.659 | 1.031 |