# DEM check of the WindTopo excess on the test box

Area: phase 2 test box, 3901 pixels of about 265 m. DEM: Copernicus GLO-30 (30 m), averaged onto the WindTopo grid. TPI = pixel elevation minus the mean elevation inside a circle (m); mean CF (-) as in phase 2; medians per bin.

Spearman rank correlation over the box pixels:

| radius | TPI vs WindTopo mean CF | TPI vs Wind Atlas mean CF | TPI vs WindTopo / Wind Atlas |
|---|---|---|---|
| 1 km | 0.452 | 0.786 | -0.152 |
| 3 km | 0.584 | 0.689 | 0.026 |
| 10 km | 0.619 | 0.284 | 0.349 |

## By TPI (3 km radius)

| tpi3_bin | n | elevation_m | windtopo | atlas | pixels_above_0_30 | windtopo / atlas |
|---|---|---|---|---|---|---|
| < -100 | 116 | 1003.500 | 0.136 | 0.068 | 0 | 1.988 |
| -100 to -50 | 262 | 949.097 | 0.166 | 0.097 | 0 | 1.708 |
| -50 to -20 | 462 | 1078.973 | 0.176 | 0.115 | 0 | 1.532 |
| -20 to 0 | 492 | 1102.490 | 0.175 | 0.126 | 1 | 1.387 |
| 0 to 20 | 520 | 1142.647 | 0.194 | 0.136 | 5 | 1.421 |
| 20 to 50 | 680 | 1238.528 | 0.225 | 0.140 | 28 | 1.605 |
| 50 to 100 | 719 | 1323.686 | 0.254 | 0.155 | 130 | 1.632 |
| > 100 | 650 | 1358.835 | 0.284 | 0.190 | 258 | 1.495 |

## Groups relative to ring 3 pixels within 50 m elevation

| group | n | elevation_m | tpi3_m | windtopo_vs_ring3_same_elev | atlas_vs_ring3_same_elev |
|---|---|---|---|---|---|
| nan | 47 | 489.287 | 3.095 | 1.000 | 1.040 |
| core | 158 | 1493.507 | 127.987 | 1.412 | 0.846 |
| ring 1 | 784 | 1365.094 | 81.046 | 1.014 | 0.864 |
| ring 2 | 1292 | 1178.125 | 13.087 | 0.963 | 0.982 |
| ring 3 | 1620 | 1050.221 | 8.087 | 1.000 | 1.001 |