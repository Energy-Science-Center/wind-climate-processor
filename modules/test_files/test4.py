import blosc
import numcodecs
import zarr
import xarray as xr

print(blosc.__version__)
print(numcodecs.__version__)
print(zarr.__version__)

ds = xr.open_zarr("data/1_inputs/climate_wind/wind_power_rcp85.zarr", chunks=None)
ds.isel(time=0).values
print("OK")