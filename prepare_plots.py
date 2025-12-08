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

OUT_DIR = "data/4_plots/coarse_wind_speed"

RCPS = ['rcp26', 'rcp85']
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


def crop_to_wind_zones(ds):
    mask = rxr.open_rasterio(FILE_PATH_WIND_ZONES_CURRENT).squeeze(drop=True)

    if mask.rio.crs is None:
        mask = mask.rio.write_crs(TARGET_CRS)
    if mask.rio.crs.to_string() != TARGET_CRS:
        mask = mask.rio.reproject(TARGET_CRS)

    mask = mask.rename({"y": "lat", "x": "lon"})

    mask_on_grid = mask.interp(
        lat=ds["lat"],
        lon=ds["lon"],
        method="nearest",
    )

    valid = mask_on_grid == 1

    return ds.isel(
        lat=valid.any("lon"),
        lon=valid.any("lat"),
    )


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



def prepare_and_plot_coarse_wind_speed(rcp):
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)

    ds = load_coarse_wind_speed_data(rcp)
    logging.info(f"Loaded coarse wind speed data for {rcp}.")
    years = list(YEAR_MAP[rcp].keys())

    # 1–2) select only required years
    ds_sel = ds.sel(time=ds["time"].dt.year.isin(years))

    # 3) crop to wind zones
    ds_crop = crop_to_wind_zones(ds_sel)
    logging.info(f"Cropped coarse wind speed data.")

    wind_var = list(ds_crop.data_vars)[0]  # auto-detect variable name

    # 4) collect annual data for boxplot
    data_per_year = []
    for y in years:
        vals = ds_crop[wind_var].sel(time=str(y)).values.flatten()
        vals = vals[~pd.isna(vals)]
        data_per_year.append(vals)

    logging.info("Collected annual data for boxplot.")
    # 5) plot per RCP and store
    plt.figure()
    plt.boxplot(data_per_year, labels=years)
    plt.xlabel("Year")
    plt.ylabel("Wind speed at 100 m")
    plt.title(rcp)
    plt.tight_layout()

    out_file = f"{OUT_DIR}/coarse_wind_speed_boxplot_{rcp}.png"
    plt.savefig(out_file, dpi=300)
    plt.close()

    print(f"Saved: {out_file}")

def prepare_and_plot_fine_capacity_factor(rcp):
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)

    ds = load_fine_capacity_factor(rcp)
    logging.info(f"Loaded coarse wind speed data for {rcp}.")
    years = list(YEAR_MAP[rcp].keys())

    # 1–2) select only required years
    ds_sel = ds.sel(time=ds["time"].dt.year.isin(years))

    # 3) crop to wind zones
    ds_crop = crop_to_wind_zones(ds_sel)
    logging.info(f"Cropped coarse wind speed data.")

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
    plt.close()

    print(f"Saved: {out_file}")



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







# def change_crs():
#     # Function to change coordinate reference system (CRS) of wind data
#     pass


# run for both RCPs
for rcp in RCPS:
    #prepare_and_plot_coarse_wind_speed(rcp)
    prepare_and_plot_fine_capacity_factor(rcp)
    # hist_data, df_stacked, years = prepare_node_dict_data(rcp)

    # plot_histogram_node_dict(hist_data, years, rcp)
    # plot_stacked_bar(df_stacked, "P", rcp)
    # plot_stacked_bar(df_stacked, "E_ann", rcp)
