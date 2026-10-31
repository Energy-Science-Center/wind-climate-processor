"""Values shared by several stages: each one is defined here only.

Names follow nexus-e-framework/nexus_e/core_modules/wind_processing/wind_constants.py where the
concept is the same.
"""

from collections.abc import Sequence

import numpy as np
import pandas as pd

HOURS_PER_YEAR = 8760
HOURS_PER_LEAP_YEAR = 8784

# Capacity-factor bins of the Nexus-E generators; the labels are read by the nexus-e uploader.
# A CF on an edge belongs to the lower bin (0.2 is in (0.15, 0.2]); 0 belongs to the first bin.
CF_BIN_EDGES = (0, 0.15, 0.2, 0.25, 0.3, 1)
CF_BIN_LABELS = ("cat5", "cat4", "cat3", "cat2", "cat1")
CF_BIN_DISPLAY_LABELS = ("cf <= 0.15", "0.15-0.2", "0.2-0.25", "0.25-0.3", "cf > 0.3")

# End year of the generators per Nexus-E year (nexus-e pathway rule: 2030 to 2039, 2040 to 2049, 2050 to 2100).
NEXUS_END_YEARS = {2030: 2039, 2040: 2049, 2050: 2100}

# Generator and profile name in gens.csv / profiles.csv; Cd1 marks a candidate unit for the uploader.
GENERATOR_NAME = "CH_RES_Wind_Cd1_cat{cf_bin_number}_{node_id}"

# Variable names: the external climate input, and the NetCDFs written by the stages.
CLIMATE_WIND_VARIABLE = "wind100m"
WIND_SPEED_VARIABLE = "wind_speed_100m"   # m/s at 100 m: WindTopo, hourly model, downscaled
CAPACITY_FACTOR_VARIABLE = "capacity_factor"   # 0-1; the turbine type is in its attribute turbine_type

# Mean-CF compression of Stage 0: identity up to the threshold, asymptotic towards the cap (mean CF, 0-1).
# The cap is the setting cf_cap of the playlist.
CF_COMPRESSION_THRESHOLD = 0.25
HUB_HEIGHT_M = 100.0   # hub height (m) of the WindTopo speeds and of the air density correction

# Margin added around the WindTopo extent when cropping climate data to Switzerland (degrees).
WINDTOPO_BOUNDS_BUFFER_DEG = 0.1

# File names written by one stage and read by another ({rcp}, {climate_year}, {mask_name}, {name}).
WINDTOPO_NC_FILE_NAME = "WindTopo_windspeed_100m_res5x.nc"
WINDTOPO_MEAN_TIF_FILE_NAME = "WindTopo_windspeed_100m_res5x_mean.tif"
MODEL_TARGET_HOURLY_FILE_NAME = "wind_simp_1h_{rcp}.nc"
DOWNSCALED_FILE_NAME = "wind_speed_100m_downscaled_{rcp}_{climate_year}.nc"
DOWNSCALING_DIAGNOSTIC_FILE_NAME = "wind_means_diagnostic_{rcp}_{climate_year}.nc"
CAPACITY_FACTOR_YEAR_FILE_NAME = "capacity_factor_{rcp}_{climate_year}.nc"
# Subfolder of wind_capacity_factor_dir with the per-year CF files; it can be deleted after a run.
CAPACITY_FACTOR_TEMP_FOLDER_NAME = "temp"
CF_MEAN_TIF_FILE_NAME = "capacity_factor_mean_{rcp}.tif"
CF_MEAN_MASK_GRID_TIF_FILE_NAME = "capacity_factor_mean_{rcp}_mask_grid.tif"
COMBINED_PLACEMENT_NAME = "combined"  # used in place of {rcp} for the placement on the RCP-averaged CF
TURBINE_PLACEMENT_PREFIX = "turbine_placement_"
TURBINE_PLACEMENT_FILE_NAME = TURBINE_PLACEMENT_PREFIX + "{mask_name}.geojson"
NODE_NC_PREFIX = "node_profiles_"
NODE_NC_FILE_NAME = NODE_NC_PREFIX + "{mask_name}_{rcp}.nc"
NODE_CSV_FILE_NAME = NODE_NC_PREFIX + "{mask_name}_{rcp}.csv"


def get_cf_bin(cf_values: Sequence[float] | np.ndarray | pd.Series, labels: Sequence[str]) -> pd.Categorical:
    """Return the CF bin label of each capacity factor (CF_BIN_LABELS or CF_BIN_DISPLAY_LABELS); NaN outside [0, 1]."""
    return pd.cut(np.asarray(cf_values, dtype=float), bins=list(CF_BIN_EDGES), labels=list(labels),
                  right=True, include_lowest=True)
