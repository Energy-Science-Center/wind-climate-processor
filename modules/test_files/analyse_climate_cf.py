import xarray as xr
from pathlib import Path
import rasterio
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt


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


# # EXAMPLES
# # 1) only first year (2039)
# save_annual_means(
#     zarr_path=r"data\\1_input\\wind\\climate-impacte-cf\\wind_power_rcp26.zarr",
#     out_nc_path="wind_annual_mean_all.nc",
#     var_name="E-92_2350",
# )

# 2) all years in the dataset
# save_annual_means("...wind_power_rcp26.zarr", "wind_annual_mean_all.nc")


# file_observed = "data\\1_inputs\\climate_wind\\historical_high_temporal_spatial_resolution\\WindTopo_windspeed_100m_res5x.nc"
# ds_observed = xr.open_dataset(file_observed)
# print(ds_observed)

# file_downscaled = "data\\1_inputs\\climate_wind\\downscaled_data\\2050_rcp26_final.nc"
# ds_downscaled = xr.open_dataset(file_downscaled)
# print(ds_downscaled)
# calculate the annual mean for the year 2016
# ds_observed_2016 = ds_observed.sel(time=slice("2016-01-01", "2016-12-31"))
# ds_observed_2016_mean = ds_observed_2016.mean(dim='time')
# # create one plot
# import matplotlib.pyplot as plt
# plt.figure()
# ds_observed_2016_mean['historical_wind_speed'].plot()
# plt.tight_layout()
# plt.show()




# def plot_downscaled_wind():
#     """Plot downscaled wind speed data from GeoTIFF files.
#     The values should be show as following
#     - lower than 0: red
#     - 0: blue
#     - higher than 0: green
#     no x- and y-axis
#     """
#     file_downscaled_min = "data\\4_plots\\coarse_wind_speed\\wind_speed_min_cropped_2050_rcp26_final.tif"

#     with rasterio.open(file_downscaled_min) as src:
#         wind_data_min = src.read(1)

#     plt.figure()
#     # Discrete colormap and norm so exact zeros map to blue, negatives to red, positives to green.
#     cmap = mcolors.ListedColormap(["red", "blue", "green"])
#     norm = mcolors.BoundaryNorm([-10, -1e-9, 1e-9, 10], cmap.N)

#     img = plt.imshow(wind_data_min, cmap=cmap, norm=norm)
#     plt.colorbar(img, label="Wind Speed (m/s)")
#     plt.axis("off")
#     plt.title("Downscaled Wind Speed (Min) 2050 RCP2.6")
#     plt.tight_layout()
#     plt.show()

# if __name__ == "__main__":
#     plot_downscaled_wind()

import rioxarray as rxr

# cf_tif_path_historic = "C:\Users\jspaete\Documents\Code\s2z_final_js\data\input\wind\high_spatial\wind_power_enercon_e92_2350_98m\CH_OREES_mask_2016_1h_quarterPx_2016123118_2016123123_pow_wt_enercon_e92_2350_capacity_factor.tif"
# cf_tif_path_rcp26 = "data\\4_plots\\coarse_wind_speed\\capacity_factor_mean_2050_rcp26.tif"

cf_tif_path_historic = r"C:\Users\jspaete\Documents\Code\s2z_final_js\data\input\wind\high_spatial\wind_power_enercon_e92_2350_98m\CH_OREES_mask_2016_1h_quarterPx_2016123118_2016123123_pow_wt_enercon_e92_2350_capacity_factor.tif"
cf_tif_path_rcp26 = r"data\4_plots\coarse_wind_speed\capacity_factor_mean_2050_rcp26.tif"


def calculate_abolute_difference(cf_path1, cf_path2, out_path):
    """Calculate absolute difference between two capacity factor GeoTIFFs and save to new GeoTIFF."""
    da1 = rxr.open_rasterio(cf_path1, masked=True).squeeze()
    da2 = rxr.open_rasterio(cf_path2, masked=True).squeeze()

    # Ensure both DataArrays have the same shape and coordinates
    da2 = da2.reindex_like(da1, method="nearest")

    # Calculate absolute difference
    da_diff = da2 - da1

    # Save to new GeoTIFF
    da_diff.rio.to_raster(out_path)

# Example usage
calculate_abolute_difference(
    cf_tif_path_historic,
    cf_tif_path_rcp26,
    "data\\4_plots\\coarse_wind_speed\\capacity_factor_absolute_difference_2050_rcp26_minus_historic.tif"
)