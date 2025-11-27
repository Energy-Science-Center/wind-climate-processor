import xarray as xr

ds = xr.open_zarr("data/1_inputs/wind_power_rcp85.zarr")
da = ds["E-92_2350"]

# Try small slices to see what breaks
for y in sorted(set(da.time.dt.year.values)):
    print("Year", y)
    try:
        _ = da.sel(time=str(y)).isel(lat=slice(0, 50), lon=slice(0, 50)).load()
        print("  OK for this subdomain")
    except Exception as e:
        print("  ERROR:", e)
        break
