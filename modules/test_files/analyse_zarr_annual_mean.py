# """
# Check whether hours 2920-5839 of year 2050 are missing in the zarr
# (those are the hours missing in the node NC for 2050 partial pairs).
# """

# import numpy as np
# import pandas as pd
# import xarray as xr

# #ZARR_PATH = "data/1_inputs/climate_wind/capacity_factor_1h_250m/wind_power_rcp26.zarr"
# ZARR_PATH = "H:/Backup/wind/wind_power_rcp26.zarr"
# VAR_NAME  = "E-92_2350"

# # Hour indices within 2050 found to be missing in the node NC
# MISSING_H_START = 2920
# MISSING_H_END   = 5839   # inclusive

# print(f"Opening: {ZARR_PATH}")
# ds = xr.open_zarr(ZARR_PATH, chunks="auto")
# da = ds[VAR_NAME]

# da_2050 = da.sel(time=da["time"].dt.year == 2050)
# print(f"2050 timesteps in zarr: {da_2050.time.size}")
# print()

# # Probe three hour indices: one known valid, one at start of missing range, one mid
# for label, idx in [("valid (h=1)", 1),
#                    ("missing start (h=2920)", MISSING_H_START),
#                    ("missing mid  (h=3500)", 3500)]:
#     snap = da_2050.isel(time=idx).compute().values
#     total = snap.size
#     valid = int(np.sum(~np.isnan(snap)))
#     ts    = da_2050.isel(time=idx).time.values
#     print(f"  {label}  →  timestamp={ts}  valid={valid}/{total}  "
#           f"NaN={total-valid} ({100*(total-valid)/total:.1f}%)")

import xarray as xr
import matplotlib.pyplot as plt
from pathlib import Path

REPO_ROOT = Path(__file__).parent.parent.parent
ds_wind = xr.open_dataset(
    REPO_ROOT / "data/1_inputs/climate_wind/downscaled_data/wind_speed_100m_downscaled_rcp26.nc",
    chunks="auto",
)
ds_cf = xr.open_dataset(
    REPO_ROOT / "data/1_inputs/climate_wind/capacity_factor_1h_250m/wind_power_rcp26.nc",
    chunks="auto",
)

da_wind = ds_wind["wind100m"]
da_cf = ds_cf[list(ds_cf.data_vars)[0]]

first_wind = da_wind.isel(time=0).compute()
first_cf = da_cf.isel(time=0).compute()
timestamp = str(da_wind.time.values[0])

print(f"First timestep: {timestamp}")
print(f"Wind   — shape: {first_wind.shape}, NaN: {int(first_wind.isnull().sum())}/{first_wind.size}, range: {float(first_wind.min()):.2f}–{float(first_wind.max()):.2f} m/s")
print(f"CF     — shape: {first_cf.shape},  NaN: {int(first_cf.isnull().sum())}/{first_cf.size},  range: {float(first_cf.min()):.4f}–{float(first_cf.max()):.4f}")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
first_wind.plot(ax=ax1)
ax1.set_title(f"Wind speed 100m — {timestamp}")
first_cf.plot(ax=ax2)
ax2.set_title(f"Capacity factor ({da_cf.name}) — {timestamp}")
plt.tight_layout()
plt.show()

# import xarray as xr
# import matplotlib.pyplot as plt
# from pathlib import Path

# REPO_ROOT = Path(__file__).parent.parent.parent
# import zarr

# zarr_path = REPO_ROOT / "data/1_inputs/climate_wind/capacity_factor_1h_250m/wind_power_rcp26_20260403.zarr"
# z = zarr.open(str(zarr_path), mode="r")
# print("Zarr arrays:", list(z.keys()))

# ds = xr.open_zarr(zarr_path, chunks="auto")
# print(ds)
# print("Data vars:", list(ds.data_vars))
# print("Coords:", list(ds.coords))