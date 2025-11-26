import xarray as xr
from pathlib import Path

def save_annual_means(
    zarr_path,
    out_nc_path,
    var_name="E-92_2350",
    years=None,
):
    """
    Read a .zarr dataset, compute annual means for each lat/lon point
    and save as NetCDF.

    Parameters
    ----------
    zarr_path : str or Path
        Path to the .zarr directory.
    out_nc_path : str or Path
        Output NetCDF file.
    var_name : str
        Name of the data variable to average.
    years : list[int] or None
        Years to include (e.g. [2039] or [2039, 2040]).
        If None, all years in the dataset are used.
    """
    zarr_path = Path(zarr_path)
    out_nc_path = Path(out_nc_path)

    ds = xr.open_zarr(zarr_path)  # uses existing dask chunks
    da = ds[var_name]

    if years is not None:
        # keep only selected years
        year_mask = da["time"].dt.year.isin(years)
        da = da.sel(time=year_mask)

    # annual mean over time for each lat/lon
    da_year = da.groupby("time.year").mean("time")

    # optional: rechunk for nicer NetCDF layout
    da_year = da_year.chunk({"year": -1, "lat": 128, "lon": 128})

    # store to NetCDF (will trigger dask computation)
    da_year.to_dataset(name=var_name).to_netcdf(out_nc_path)


# EXAMPLES
# 1) only first year (2039)
save_annual_means(
    zarr_path=r"data\\1_input\\wind\\climate-impacte-cf\\wind_power_rcp26.zarr",
    out_nc_path="wind_annual_mean_all.nc",
    var_name="E-92_2350",
)

# 2) all years in the dataset
# save_annual_means("...wind_power_rcp26.zarr", "wind_annual_mean_all.nc")
