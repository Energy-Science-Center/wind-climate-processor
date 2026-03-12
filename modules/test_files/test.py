# import xarray as xr

# ds = xr.open_zarr("data/1_inputs/wind_power_rcp85.zarr")
# da = ds["E-92_2350"]

# # Try first time step of each year, full spatial domain
# for y in sorted(set(da.time.dt.year.values)):
#     print("Year", y)
#     try:
#         # select all times in that year, then take the first one (time=0 within that year)
#         da_t0 = da.sel(time=str(y)).isel(time=0)
#         _ = da_t0.load()
#         print("  OK for first time step of this year (full lat/lon)")
#     except Exception as e:
#         print("  ERROR:", e)
#         break

import xarray as xr

path = "data/1_inputs/climate_wind/wind_power_rcp85.zarr"  # adjust to your folder
ds = xr.open_zarr(path)

da = ds["E-92_2350"]

# Try first time step of each year, full spatial domain
for y in sorted(set(da.time.dt.year.values)):
    print("Year", y)
    try:
        # select all times in that year, then take the first one (time=0 within that year)
        da_t0 = da.sel(time=str(y)).isel(time=0)
        _ = da_t0.load()
        print("  OK for first time step of this year (full lat/lon)")
    except Exception as e:
        print("  ERROR:", e)
        break