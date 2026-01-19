import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
import logging
import rioxarray as rxr
from pathlib import Path
import logging
import pickle
import numpy as np

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

FILE_PATH_COARSE_WIND_SPEED = "data/1_inputs/climate_wind/wind_speed_3h_11km"
FILE_PATH_FINE_CAPACITY_FACTOR = "data/1_inputs/climate_wind/capacity_factor_1h_250m"
FILE_PATH_TURBINE_CAPACITY_FACTOR = "data/3_final_files/wind/wind_node_dict_incr_climate/node_dicts" 
FILE_PATH_NEXUS_FILES = "data/3_final_files/wind/wind_node_dict_incr_climate/nexuse_files"
FILE_PATH_WIND_ZONES_CURRENT = "H:/repos/s2z_BIO2NexusE/data/3_final_files/wind/mask_biodiversity/final_mask_legal_lakes/CH3Div_pa_current_adjusted_wind_mask.tif"
FILE_DIR_DOWNSCALED_WIND_SPEED = "data/2_intermediate_files/wind/downscaled_wind_speed"
FILE_PATH_HISTORICAL_WIND_SPEED = "data/1_inputs/climate_wind/historical_high_temporal_spatial_resolution/WindTopo_windspeed_100m_res5x.nc"

OUT_DIR = "data/4_plots/coarse_wind_speed"

#RCPS = ['rcp26', 'rcp85']
RCPS = ['rcp26']  # TESTING
TARGET_CRS = 'EPSG:4257'

YEAR_MAP = {
    "rcp26": {2030: 2030, 2039: 2040, 2050: 2050},
    "rcp85": {2030: 2030, 2042: 2040, 2048: 2050},
}


COLOR_PALETTE = ["#a6d854", "#e78ac3", "#8da0cb", "#fc8d62", "#66c2a5"]
CF_LABELS = ['cf < 0.15', '0.15-0.2', '0.2-0.25', '0.25-0.3', '≥ 0.3']
METRICS = {
    'P': 'Installed Capacity [GW]',
    'E_ann': 'Annual Energy [TWh]'
}






def load_coarse_wind_speed_data(rcp):
    file_path = (
        f"{FILE_PATH_COARSE_WIND_SPEED}/"
        f"wind100m_CNRM-ALADIN63_CNRM-CERFACS-CNRM-CM5_r1i1p1_{rcp}_v2.nc"
    )
    return xr.open_dataset(file_path)


def load_fine_capacity_factor(rcp):
    file_path = (
        f"{FILE_PATH_FINE_CAPACITY_FACTOR}/"
        f"wind_power_{rcp}.zarr"
    )
    return xr.open_zarr(file_path)


def prepare_and_plot_historical_wind_speed():
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)
    logging.info("Loading historical wind speed data...")
    ds = xr.open_dataset(FILE_PATH_HISTORICAL_WIND_SPEED)
    logging.info("Loaded historical wind speed data.")

    years = [2016]

    # select years
    ds_sel = ds.sel(time=ds["time"].dt.year.isin(years))

    annual_rows = []
    annual_means_list = []

    for y in years:
        ds_year = ds_sel["historical_wind_speed"].sel(time=str(y))

       # 1) reduce time first (small result)
        annual_mean_map = ds_year.mean(dim="time", skipna=True)   # (lat, lon)
        annual_min_map  = ds_year.min(dim="time", skipna=True)
        annual_max_map  = ds_year.max(dim="time", skipna=True)

        # 2) then reduce space (tiny scalars)
        mean_all = annual_mean_map.mean(dim=("lat", "lon"), skipna=True)
        min_all  = annual_min_map.min(dim=("lat", "lon"), skipna=True)
        max_all  = annual_max_map.max(dim=("lat", "lon"), skipna=True)


        annual_rows.append({
            "year": y,
            "mean": float(mean_all),
            "min":  float(min_all),
            "max":  float(max_all),
        })

        annual_means_list.append(annual_mean_map)

        logging.info(
            f"Year {y}: mean={mean_all.values:.2f}, "
            f"min={min_all.values:.2f}, max={max_all.values:.2f}"
        )

    # ---- CSV with annual overview ----
    df_annual = pd.DataFrame(annual_rows)
    csv_file = f"{OUT_DIR}/historical_wind_speed_annual_summary.csv"
    df_annual.to_csv(csv_file, index=False)
    logging.info(f"Saved annual summary CSV to {csv_file}")

    # ---- GeoTIFF with annual spatial means ----
    annual_da = xr.concat(annual_means_list, dim="year")
    annual_da = annual_da.assign_coords(year=years)
    annual_da.name = "annual_wind_speed"

    annual_da = annual_da.rename({"lat": "y", "lon": "x"})
    annual_da = annual_da.rio.set_spatial_dims(x_dim="x", y_dim="y")
    crs = ds_sel.rio.crs if ds_sel.rio.crs is not None else TARGET_CRS
    annual_da = annual_da.rio.write_crs(crs)

    for y in years:
        tif_file = f"{OUT_DIR}/historical_wind_speed_annual_mean_{y}.tif"
        annual_da.sel(year=y).rio.to_raster(tif_file)
        logging.info(f"Saved annual mean TIF for year {y} to {tif_file}")

def crop_to_wind_zones(ds):
    mask = rxr.open_rasterio(FILE_PATH_WIND_ZONES_CURRENT).squeeze(drop=True)

    if mask.rio.crs is None:
        mask = mask.rio.write_crs(TARGET_CRS)
    if mask.rio.crs.to_string() != TARGET_CRS:
        mask = mask.rio.reproject(TARGET_CRS)

    mask = mask.rename({"y": "lat", "x": "lon"})

    # Resample ds to match the mask's (finer) spatial resolution
    ds_resampled = ds.interp(
        lat=mask["lat"],
        lon=mask["lon"],
        method="linear",
    )

    # Create valid mask: True where mask is not NaN and not a large negative fill value
    # Common fill values are -9999, -32768, etc.
    valid = (~mask.isnull()) & (mask > -900)

    # Apply mask to the resampled dataset - set to NaN where invalid
    ds_masked = ds_resampled.where(valid)

    return ds_masked
 


def prepare_and_plot_coarse_wind_speed(rcp):
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)
    logging.info("Loading coarse wind speed data...")
    ds = load_coarse_wind_speed_data(rcp)
    logging.info(f"Loaded coarse wind speed data for {rcp}.")
    
    # Always use all years from YEAR_MAP
    years = list(YEAR_MAP[rcp].keys())

    # add 2016 to the years if not present (for baseline comparison)
    if 2016 not in years:
        years = [2016] + years

    # 1–2) select only required years
    ds_sel = ds.sel(time=ds["time"].dt.year.isin(years))

    # 3) crop to wind zones
    ds_crop = crop_to_wind_zones(ds_sel)
    logging.info(f"Cropped coarse wind speed data.")

    wind_var = list(ds_crop.data_vars)[0]  # auto-detect variable name

    # 4) collect annual data for boxplot and percentiles
    data_per_year = []
    percentiles = [0.05, 0.25, 0.5, 0.75, 0.95]
    percentile_data = []
    annual_means_list = []
    
    for y in years:
        # Get data for this year
        ds_year = ds_crop[wind_var].sel(time=str(y))
        vals = ds_year.values.flatten()
        vals = vals[~pd.isna(vals)]
        data_per_year.append(vals)
        
        # Calculate percentiles
        q_vals = np.percentile(vals, [p*100 for p in percentiles])
        for p, q in zip(percentiles, q_vals):
            percentile_data.append({
                'dataset': 'coarse_3h_11km',
                'year': y,
                'percentile': int(p*100),
                'value': q
            })
        
        # Calculate spatial annual mean
        annual_mean = ds_year.mean(dim='time').values
        annual_means_list.append(annual_mean)
        
        logging.info(f"Year {y}: mean={vals.mean():.2f}, std={vals.std():.2f}")

    # 5) Save percentile data to CSV
    df_percentiles = pd.DataFrame(percentile_data)
    csv_file = f"{OUT_DIR}/coarse_wind_speed_percentiles_{rcp}.csv"
    df_percentiles.to_csv(csv_file, index=False)
    logging.info(f"Saved percentile data to {csv_file}")

    # 6) Save annual means as TIF file
    # Stack annual means and create DataArray
    annual_means_array = np.stack(annual_means_list, axis=0)
    annual_da = xr.DataArray(
        annual_means_array,
        coords={
            'year': years,
            'lat': ds_crop['lat'].values,
            'lon': ds_crop['lon'].values
        },
        dims=['year', 'lat', 'lon'],
        name='annual_wind_speed'
    )
    
    # Ensure rioxarray sees spatial dims as x/y for safe GeoTIFF export
    annual_da = annual_da.rename({'lat': 'y', 'lon': 'x'})
    crs = ds_crop.rio.crs if ds_crop.rio.crs is not None else TARGET_CRS
    annual_da = annual_da.rio.write_crs(crs)
    annual_da = annual_da.rio.set_spatial_dims(x_dim='x', y_dim='y')
    
    # Save to TIF (one file per year since TIFF has limitations with 3D data)
    for idx, year in enumerate(years):
        tif_file = f"{OUT_DIR}/coarse_wind_speed_annual_mean_{rcp}_{year}.tif"
        annual_da.isel(year=idx).rio.to_raster(tif_file)
        logging.info(f"Saved annual mean TIF for year {year} to {tif_file}")
    

def prepare_and_plot_fine_capacity_factor(rcp):
    print(f"Preparing and plotting fine capacity factor for {rcp}...")
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)

    ds = load_fine_capacity_factor(rcp)
    logging.info(f"Loaded fine wind speed data for {rcp}.")
    years = list(YEAR_MAP[rcp].keys())

    # 1–2) select only required years
    ds_sel = ds.sel(time=ds["time"].dt.year.isin(years))

    # 3) crop to wind zones
    ds_crop = crop_to_wind_zones(ds_sel)
    logging.info(f"Cropped fine wind speed data.")

    # 

    wind_var = list(ds_crop.data_vars)[0]  # auto-detect variable name

    # 4) collect annual data for boxplot
    percentiles = [0.05, 0.25, 0.5, 0.75, 0.95]
    q_per_year = []

    for y in years:
        q = (
            ds_crop[wind_var]
            .sel(time=str(y))
            .quantile(percentiles, dim=["time", "lat", "lon"], skipna=True)
            .compute()
        )
        q_per_year.append(q.values)


    # Store the annual data to a csv file. 

    logging.info("Collected annual data for boxplot.")
    # 5) plot per RCP and store
    plt.figure()
    plt.boxplot(
        q_per_year,
        labels=years,
        whis=(5, 95),
        showfliers=False
    )
    plt.xlabel("Year")
    plt.ylabel("Capacity Factor at 100 m")
    plt.title(rcp)
    plt.tight_layout()

    out_file = f"{OUT_DIR}/fine_capacity_factor_boxplot_{rcp}.png"
    plt.savefig(out_file, dpi=300)
    print(f"Saved: {out_file}")
    plt.close()

    print(f"Saved: {out_file}")

    # 6) Create a tif-file for annual values
    # ...

    # 7) Store the annual values to a csv file 



def plot_histogram_node_dict(data_per_year, years, rcp):

    plt.figure()
    plt.boxplot(data_per_year, labels=years)
    plt.xlabel("Year")
    plt.ylabel("Capacity Factor")
    plt.title(rcp)
    plt.tight_layout()

    out_file = f"{OUT_DIR}/node_dict_cf_boxplot_{rcp}.png"
    plt.savefig(out_file, dpi=300)
    plt.close()



def plot_stacked_bar(df, metric, rcp):

    cf_label_map = {
        1: CF_LABELS[4],
        2: CF_LABELS[3],
        3: CF_LABELS[2],
        4: CF_LABELS[1],
        5: CF_LABELS[0],
    }

    color_map = {
        1: COLOR_PALETTE[0],
        2: COLOR_PALETTE[1],
        3: COLOR_PALETTE[2],
        4: COLOR_PALETTE[3],
        5: COLOR_PALETTE[4],
    }

    df = df.copy()
    df["cf_bin"] = df["cf_bin"].astype(int)

    df_pivot = df.pivot_table(
        index="year",
        columns="cf_bin",
        values=metric,
        aggfunc="sum"
    ).fillna(0)

    fig, ax = plt.subplots()
    bottom = np.zeros(len(df_pivot))

    for cf in sorted(df_pivot.columns):
        values = df_pivot[cf].values
        ax.bar(
            df_pivot.index,
            values,
            bottom=bottom,
            label=cf_label_map[cf],
            color=color_map[cf]
        )
        bottom += values

    ax.set_ylabel(METRICS[metric])
    ax.set_xlabel("Year")
    # define x-tickes
    ax.set_xticks([2030,2040,2050])
    ax.set_title(f"{METRICS[metric]} – {rcp}")
    ax.legend(title="Capacity Factor Ranges")

    out_file = f"{OUT_DIR}/stacked_bar_{metric}_{rcp}.png"
    fig.savefig(out_file, dpi=300)
    plt.close()



def prepare_node_dict_data(rcp, bio="bio_current", public="public00"):

    file_path = f"{FILE_PATH_TURBINE_CAPACITY_FACTOR}/{rcp}/{bio}/{public}/node_dict.pkl"
    with open(file_path, "rb") as f:
        node_dict_all_years = pickle.load(f)

    years = sorted(node_dict_all_years.keys())
    hist_data = []
    stacked_rows = []

    for year in years:
        vals_year = []

        for node, bins in node_dict_all_years[year].items():
            for cf_bin, values in bins.items():

                # --- histogram data ---
                vals_year.append(values["np_profile"].ravel())

                # --- stacked bar data ---
                stacked_rows.append({
                    "year": year,
                    "cf_bin": cf_bin.replace("cf_bin", ""),
                    "P": values["P"],
                    "E_ann": values["E_ann"],
                })

        vals_year = np.concatenate(vals_year)
        vals_year = vals_year[~np.isnan(vals_year)]
        hist_data.append(vals_year)

    df_stacked = pd.DataFrame(stacked_rows)

    return hist_data, df_stacked, years


def plot_stacked_bar_nexuse(df, metric, rcp):

    category_label_map = {
        1: CF_LABELS[4],
        2: CF_LABELS[3],
        3: CF_LABELS[2],
        4: CF_LABELS[1],
        5: CF_LABELS[0],
    }

    color_map = {
        1: COLOR_PALETTE[0],
        2: COLOR_PALETTE[1],
        3: COLOR_PALETTE[2],
        4: COLOR_PALETTE[3],
        5: COLOR_PALETTE[4],
    }

    df = df.copy()
    df["category"] = df["category"].astype(int)

    df_pivot = df.pivot_table(
        index="year",
        columns="category",
        values=metric,
        aggfunc="sum"
    ).fillna(0)

    fig, ax = plt.subplots()
    bottom = np.zeros(len(df_pivot))

    for cat in sorted(df_pivot.columns):
        values = df_pivot[cat].values
        ax.bar(
            df_pivot.index,
            values,
            bottom=bottom,
            label=category_label_map[cat],
            color=color_map[cat]
        )
        bottom += values

    ax.set_ylabel(METRICS[metric])
    ax.set_xlabel("Year")
    ax.set_xticks([2030, 2040, 2050])
    ax.set_title(f"{METRICS[metric]} – {rcp}")
    ax.legend(title="Capacity Factor Ranges")

    out_file = f"{OUT_DIR}/stacked_bar_nexuse_{metric}_{rcp}.png"
    fig.savefig(out_file, dpi=300)
    plt.close()


def prepare_nexuse_data(rcp, bio="bio_current", public="public00"):

    file_path_profiles = f"{FILE_PATH_NEXUS_FILES}/{rcp}/{bio}/{public}/profiles.csv"
    file_path_gens = f"{FILE_PATH_NEXUS_FILES}/{rcp}/{bio}/{public}/gens.csv"

    df_gens = pd.read_csv(file_path_gens)
    df_profiles = pd.read_csv(file_path_profiles)

    # --- extract category after "cat" ---
    df_profiles["category"] = df_profiles["Name"].str.extract(r"cat(\d+)")
    df_gens["category"] = df_gens["name"].str.extract(r"cat(\d+)")

    df_profiles["category"] = df_profiles["category"].astype(int)
    df_gens["category"] = df_gens["category"].astype(int)

    # --- group by year & category ---
    df_profiles_category = (
        df_profiles
        .groupby(["year", "category"], as_index=False)
        .agg(E_ann=("SUM", "sum"))
    )

    # --- group by start_year & category ---
    df_gens_category = (
        df_gens
        .groupby(["start_year", "category"], as_index=False)
        .agg(P=("P_gen_max in 2015 (MW)", "sum"))
    )

    return df_profiles_category, df_gens_category





# def change_crs():
#     # Function to change coordinate reference system (CRS) of wind data
#     pass


# run for both RCPs
for rcp in RCPS:
    #prepare_and_plot_coarse_wind_speed(rcp)  # Automatically uses all years from YEAR_MAP[rcp]
    prepare_and_plot_historical_wind_speed()
    #prepare_and_plot_fine_capacity_factor(rcp)
    # hist_data, df_stacked, years = prepare_node_dict_data(rcp)

    ##### NODE DICTS #############
    # plot_histogram_node_dict(hist_data, years, rcp)
    # plot_stacked_bar(df_stacked, "P", rcp)
    # plot_stacked_bar(df_stacked, "E_ann", rcp)

    # ## NEXUS_E INPUTS
    # df_profiles_cat, df_gens_cat = prepare_nexuse_data(rcp)
    # plot_stacked_bar_nexuse(df_profiles_cat, "E_ann", rcp)
    # plot_stacked_bar_nexuse(df_gens_cat.rename(columns={"start_year": "year"}),
    #                         "P", rcp)

