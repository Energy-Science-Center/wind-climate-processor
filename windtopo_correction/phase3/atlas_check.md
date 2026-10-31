# Wind Atlas check of the WindTopo excess on the test box

Area: phase 2 test box, 3901 pixels of about 265 m. All values are mean CF (-) of the E-92/2350 curve, WindTopo 2016; the Wind Atlas mean CF (-) is averaged onto the WindTopo grid and its turbine type is not stated, so only ratios between groups are interpreted, not the level. Values are medians over the pixels of each bin.

## By distance to the core

| dist_bin | n | windtopo | after_S1 | atlas | windtopo / atlas | after S1 / atlas |
|---|---|---|---|---|---|---|
| core | 158 | 0.369 | 0.295 | 0.188 | 1.963 | 1.571 |
| 0-0.5 km | 322 | 0.302 | 0.282 | 0.162 | 1.865 | 1.742 |
| 0.5-1 km | 462 | 0.235 | 0.235 | 0.142 | 1.653 | 1.653 |
| 1-2 km | 693 | 0.211 | 0.211 | 0.126 | 1.671 | 1.671 |
| 2-3 km | 599 | 0.189 | 0.189 | 0.133 | 1.420 | 1.420 |
| 3-5 km | 698 | 0.187 | 0.187 | 0.148 | 1.269 | 1.269 |
| 5-10 km | 922 | 0.195 | 0.195 | 0.148 | 1.324 | 1.324 |

## By WindTopo mean CF (bins of 0.05)

| cf_bin | n | windtopo | atlas_median | atlas_p10 | atlas_p90 | share_core_or_ring1 | atlas / windtopo |
|---|---|---|---|---|---|---|---|
| (0.0, 0.05] | 161 | 0.037 | 0.115 | 0.064 | 0.187 | 0.081 | 3.127 |
| (0.05, 0.1] | 251 | 0.079 | 0.136 | 0.083 | 0.184 | 0.092 | 1.728 |
| (0.1, 0.15] | 423 | 0.130 | 0.139 | 0.089 | 0.185 | 0.125 | 1.073 |
| (0.15, 0.2] | 884 | 0.177 | 0.132 | 0.087 | 0.188 | 0.123 | 0.747 |
| (0.2, 0.25] | 1086 | 0.226 | 0.139 | 0.109 | 0.175 | 0.160 | 0.616 |
| (0.25, 0.3] | 674 | 0.270 | 0.156 | 0.121 | 0.193 | 0.365 | 0.579 |
| (0.3, 0.35] | 289 | 0.323 | 0.169 | 0.143 | 0.227 | 0.827 | 0.524 |
| (0.35, 0.4] | 104 | 0.366 | 0.184 | 0.147 | 0.227 | 0.990 | 0.503 |
| (0.4, 0.45] | 25 | 0.425 | 0.219 | 0.193 | 0.239 | 1.000 | 0.517 |
| (0.45, 0.5] | 4 | 0.463 | 0.252 | 0.243 | 0.253 | 1.000 | 0.545 |