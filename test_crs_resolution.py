import numpy as np
import xarray as xr
import rioxarray as rxr

climate_impacted_cf_file = r"data\1_inputs\climate_wind\capacity_factor_1h_250m\wind_power_rcp26.zarr"
historic_cf_file = r"H:\repos\s2z_BIO2NexusE\data\1_input\wind\high-spatial\wind_power_enercon_e92_2350_98m\CH_OREES_mask_2016_1h_quarterPx_2016123118_2016123123_pow_wt_enercon_e92_2350_capacity_factor.tif"


def describe_hist(name, da):
    tf = da.rio.transform()
    res = da.rio.resolution()
    print(f"\n[{name}] (GeoTIFF)")
    print(f"  CRS:         {da.rio.crs}")
    print(f"  shape:       {da.shape}")
    print(f"  resolution:  {res}")
    print(f"  transform:   {tf}")
    print(f"  bounds:      {da.rio.bounds()}")


def describe_latlon(name, da):
    lat = da["lat"].values
    lon = da["lon"].values
    # estimate mean resolution from coordinate deltas
    dlat = float(np.mean(np.diff(lat))) if len(lat) > 1 else np.nan
    dlon = float(np.mean(np.diff(lon))) if len(lon) > 1 else np.nan
    print(f"\n[{name}] (Zarr)")
    print(f"  dims:        {da.dims}")
    print(f"  shape:       {da.shape}")
    print(f"  CRS:         {da.rio.crs if hasattr(da, 'rio') else 'n/a'}")
    print(f"  mean dlat:   {dlat}")
    print(f"  mean dlon:   {dlon}")
    print(f"  lat bounds:  ({lat.min()}, {lat.max()})")
    print(f"  lon bounds:  ({lon.min()}, {lon.max()})")


def offset_latlon(name_a, da, name_b, db):
    lat_a, lon_a = da["lat"].values, da["lon"].values
    lat_b, lon_b = db["lat"].values, db["lon"].values
    # upper-left (first) centers
    ul_a = (lon_a[0], lat_a[0])
    ul_b = (lon_b[0], lat_b[0])
    dx = ul_b[0] - ul_a[0]
    dy = ul_b[1] - ul_a[1]
    # pixel size from A
    dlon_a = float(np.mean(np.diff(lon_a))) if len(lon_a) > 1 else np.nan
    dlat_a = float(np.mean(np.diff(lat_a))) if len(lat_a) > 1 else np.nan
    print(f"\nOffset {name_b} vs {name_a} (centers):")
    print(f"  Δlon: {dx} (Δlon / res_a: {dx / dlon_a if dlon_a else None})")
    print(f"  Δlat: {dy} (Δlat / res_a: {dy / dlat_a if dlat_a else None})")


def main():
    # climate zarr: use xarray (rasterio cannot open blosc-compressed zarr)
    ds_cli = xr.open_zarr(climate_impacted_cf_file)
    var_cli = list(ds_cli.data_vars)[0]
    da_cli = ds_cli[var_cli].isel(time=0)  # single slice is enough for grid info
    da_cli = da_cli.rio.write_crs("EPSG:4326", inplace=False)
    da_cli_xy = (
        da_cli
        .rename({"lat": "y", "lon": "x"})
        .rio.set_spatial_dims(x_dim="x", y_dim="y")
    )

    # historic GeoTIFF: rasterio/rioxarray
    da_hist = rxr.open_rasterio(historic_cf_file, masked=True).squeeze()
    da_hist = da_hist.rio.write_crs("EPSG:4326", inplace=False)

    describe_latlon("climate", da_cli)
    describe_hist("historic", da_hist)

    # reproject historic to climate grid to see the shift after alignment
    da_hist_on_cli = da_hist.rio.reproject_match(da_cli_xy)
    describe_hist("historic→climate grid", da_hist_on_cli)

    # simple offset check of first-cell centers after reproject
    lon_cli0, lat_cli0 = float(da_cli["lon"].values[0]), float(da_cli["lat"].values[0])
    lon_hst0, lat_hst0 = float(da_hist_on_cli["x"].values[0]), float(da_hist_on_cli["y"].values[0])
    print("\nFirst-cell center deltas (hist_on_cli vs climate):")
    print(f"  Δlon: {lon_hst0 - lon_cli0}")
    print(f"  Δlat: {lat_hst0 - lat_cli0}")

    # check if plain reindex would match (it should after reproject_match)
    same_lon = np.allclose(da_cli["lon"].values, da_hist_on_cli.reindex_like(da_cli_xy, method=None)["x"].values)
    same_lat = np.allclose(da_cli["lat"].values, da_hist_on_cli.reindex_like(da_cli_xy, method=None)["y"].values)
    print(f"\nExact coord match after reproject_match? lon: {same_lon}, lat: {same_lat}")


if __name__ == "__main__":
    main()