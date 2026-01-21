"""
Script: create_node_dict_climate.py
Author: Jara Spaete
Created: 20.11.25
Last updated: 27.11.25


Inputs:
- wind_turbine_placement
    - coordinates
    - municipality
- climate-impacted-time-series-cf
    - zarr dataset with time series of wind power generation per lat and lon
- municipality to node mapping

Tasks:
- allocating for each turbine the climate-impacted time series based on its coordinates
- calculating annual capacity factor
- aggregating the data to node level and CF bins using the annual capacity factor
    Parameters per bin and node:
    - number of turbines
    - installed capacity
    - annual energy generation
    - winter energy generation
    - mean capacity factor
    - representative profiles

"""
import pickle
import geopandas as gpd
import pandas as pd
import rasterio
import logging
import xarray as xr
import rioxarray as rxr
import os
import numpy as np


# start logging
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S"
)


TURBINE_PLACEMENT_FOLDER = "data/1_inputs/turbine_placement"
WIND_MASK_PATH = "data/1_inputs/wind-topo_turbine_mask/wind-topo_turbine_mask.tif"
HISTORIC_CF_PATH = r"H:/repos/s2z_BIO2NexusE/data/1_input/wind/high-spatial/wind_power_enercon_e92_2350_98m/CH_OREES_mask_2016_1h_quarterPx_2016123118_2016123123_pow_wt_enercon_e92_2350_capacity_factor.tif"
MUN_TO_NODE_UPDATED_FILE = "data/1_inputs/nexuse/munis_nodes_names.pickle"
TARGET_CRS = "EPSG:4326"  # WGS84 lat/lon
CLIMATE_WIND_DIR = "data/1_inputs/climate_wind/capacity_factor_1h_250m"  # adjust to your folder
# available years for rcp85: 2030, 2042, 2048
BIN_EDGES = [0, 0.15, 0.2, 0.25, 0.3, 1]
BIN_LABELS = ["cf_bin5", "cf_bin4", "cf_bin3", "cf_bin2", "cf_bin1"]
TURBINE_DICT_DIR = "data/2_intermediate_files/turbine_dict_climate"
NODE_DICT_DIR = "data/3_final_files/wind/wind_node_dict_incr_climate"

# --- add at the top ---

N_TURBINES_TEST = 1000   # how many turbines to keep
N_CELLS_TEST    = 100   # how many grid cells to keep
YEARS_TEST      = [2030]

def assign_municipality_to_node(gdf):
    """
    Add a 'node_name' column to the GeoDataFrame based on a
    municipality -> node mapping stored in MUN_TO_NODE_UPDATED_FILE.
    """
    with open(MUN_TO_NODE_UPDATED_FILE, "rb") as f:
        mun_to_node = pickle.load(f)   # dict: {municipality_name: node_name}

    gdf = gdf.copy()
    # assumes gdf has a column 'municipality' with names matching mun_to_node keys
    gdf["node_name"] = gdf["municipality"].map(mun_to_node)  # unmapped -> NaN

    return gdf



def load_wind_trubine_placement(bio_scenario, test_mode):
    """
    cols: ['municipality', 'P', 'public_acceptance', 'geometry']
    """
    file = f"2025-09-30_turbine_placement_{bio_scenario}_adjusted.geojson"
    cols = ['municipality','public_acceptance','mean_profile', 'mean_profile_winter', 'geometry']
    gdf = gpd.read_file(f"{TURBINE_PLACEMENT_FOLDER}/{file}")
    logging.info(f"Available cols: {gdf.columns.tolist()}")
    gdf = gdf[cols]
    # rename mean_profile to historic_cf_mean and mean_profile_winter to historic_cf_mean_winter
    gdf = gdf.rename(
        columns={
            "mean_profile": "historic_cf_mean",
            "mean_profile_winter": "historic_cf_mean_winter",
        }
    )

    gdf_updated = assign_municipality_to_node(gdf)
    # change crs
    gdf_updated = gdf_updated.to_crs(TARGET_CRS)
    gdf_updated["P"] = 2.35  # MW per turbine

    if test_mode:
        # e.g. only first N turbines (or filter by one municipality)
        gdf_updated = gdf_updated.head(N_TURBINES_TEST)
        logging.info(f"TEST_MODE: using only {len(gdf_updated)} turbines")

    return gdf_updated




def load_time_series_zarr(rcp_scenario):
    """Load the climate-impacted time series zarr dataset and apply mask."""
    logging.info(f"Start loading zarr dataset")
    zarr_file = f"{CLIMATE_WIND_DIR}/wind_power_{rcp_scenario}.zarr"
    ds = xr.open_zarr(zarr_file)

    years = sorted(set(ds["time"].dt.year.values))
    logging.info(f"Available years in the dataset (after mask): {years}")

    return ds, years


def align_climate_to_mask_grid(ds, var_name="E-92_2350"):
    """Align climate grid to the historic capacity factor TIF grid by shifting coordinates only.

    Compares UL pixel centers between historic CF TIF and climate grids, then shifts climate
    coordinates to align. Keeps time dimension intact; no resample.
    """
    da = ds[var_name]

    # Load historic CF TIF and extract grid info from affine transform
    historic_cf = rxr.open_rasterio(HISTORIC_CF_PATH, masked=True).squeeze()
    historic_cf = historic_cf.rio.write_crs(TARGET_CRS, inplace=False)
    tf = historic_cf.rio.transform()
    
    resx, resy = tf.a, tf.e  # resy is negative in north-up rasters
    ul_x_historic = tf.c
    ul_y_historic = tf.f
    
    # UL pixel CENTER (historic CF)
    ul_lon_historic = ul_x_historic + resx / 2.0
    ul_lat_historic = ul_y_historic + resy / 2.0
    
    # Climate UL CENTER from coordinates
    lon0 = float(da["lon"].values[0])
    lat0 = float(da["lat"].values[0])
    
    # Shift needed
    dlon = ul_lon_historic - lon0
    dlat = ul_lat_historic - lat0
    
    da_shifted = da.assign_coords(
        lon=("lon", da["lon"].values + dlon),
        lat=("lat", da["lat"].values + dlat),
    )

    logging.info(
        f"Historic CF grid: UL center=({ul_lon_historic:.8f}, {ul_lat_historic:.8f}), res=({resx:.8f}, {resy:.8f})"
    )
    logging.info(
        f"Climate grid: UL center=({lon0:.8f}, {lat0:.8f})"
    )
    logging.info(
        f"Applied shift: Δlon={dlon:.8f}, Δlat={dlat:.8f}"
    )

    return da_shifted.to_dataset(name=var_name)


def build_turbine_dict_light(
    gdf,
    ds,
    var_name="E-92_2350",
    year=None,
    bin_edges=None,
    bin_labels=None,
):
    """
    Single-year version.
    Builds turbine_dict for exactly one year.
    Raises an error if the year is not available.
    """

    if year is None:
        raise ValueError("You must provide exactly one year (int).")

    if bin_edges is None:
        bin_edges = [0, 0.15, 0.2, 0.25, 0.3, 1]
    if bin_labels is None:
        bin_labels = ["cf_bin5", "cf_bin4", "cf_bin3", "cf_bin2", "cf_bin1"]

    da = ds[var_name]

    # ---------------------------
    # 1) Select exactly one year
    # ---------------------------
    logging.info(f"Analyzing year: {year}")
    da_sel = da.sel(time=slice(f"{year}-01-01", f"{year}-12-31"))

    if da_sel.time.size == 0:
        raise ValueError(f"Year {year} not found in dataset.")

    # -------------------------------------
    # 2) Annual mean CF per grid cell
    # -------------------------------------
    da_cf_ann = da_sel.mean("time")   # dims: (lat, lon)
    logging.info("Calculated annual mean")

    # -------------------------------------
    # 3) Prepare turbine coordinates
    # -------------------------------------
    turbine_ids = gdf.index.to_numpy()
    logging.info("Selecting lats/lons for turbines")

    lats = xr.DataArray(
        gdf.geometry.y.values,
        dims=("turbine",),
        coords={"turbine": turbine_ids},
    )
    lons = xr.DataArray(
        gdf.geometry.x.values,
        dims=("turbine",),
        coords={"turbine": turbine_ids},
    )

    # -------------------------------------
    # 4) CF at turbine locations
    # -------------------------------------
    logging.info("Assigning CF to turbines using nearest grid point")
    da_turb = da_cf_ann.sel(lat=lats, lon=lons, method="nearest").compute()
    # dims: (turbine,)

    grid_lats = da_turb["lat"].values
    grid_lons = da_turb["lon"].values

    # -------------------------------------
    # 5) Distances turbine ↔ grid point
    # -------------------------------------
    tur_lat = gdf.geometry.y.values
    tur_lon = gdf.geometry.x.values

    R = 6371000
    phi1 = np.radians(tur_lat)
    phi2 = np.radians(grid_lats)
    dphi = np.radians(grid_lats - tur_lat)
    dlambda = np.radians(grid_lons - tur_lon)

    a = np.sin(dphi / 2) ** 2 + np.cos(phi1) * np.cos(phi2) * np.sin(dlambda / 2) ** 2
    dist_m = 2 * R * np.arcsin(np.sqrt(a))

    # -------------------------------------
    # 6) CF binning (single-year = same as mean)
    # -------------------------------------
    cf_vals = da_turb.values

    cf_bins = pd.Series(
        pd.cut(
            cf_vals,
            bins=bin_edges,
            labels=bin_labels,
            right=True,
            include_lowest=True,
        ),
        index=turbine_ids,
    )

    # -------------------------------------
    # 7) Build turbine_dict
    # -------------------------------------
    turbine_dict = {}
    year_int = int(year)

    logging.info("Building turbine_dict")
    for i, tid in enumerate(turbine_ids):
        row = gdf.loc[tid]

        cf_val = float(da_turb.isel(turbine=i).values)

        turbine_dict[tid] = {
            "municipality": row["municipality"],
            "node_name": row["node_name"],
            "P": float(row["P"]),
            "public_acceptance": float(row["public_acceptance"]),
            "grid_lat": float(grid_lats[i]),
            "grid_lon": float(grid_lons[i]),
            "cf_ann": {year_int: cf_val},   # unchanged format
            "cf_bin": str(cf_bins.loc[tid]) if pd.notna(cf_bins.loc[tid]) else None,
            "dist_to_grid_m": float(dist_m[i]),
            "historic_cf_mean": float(row.get("historic_cf_mean", np.nan)),
            "historic_cf_mean_winter": float(row.get("historic_cf_mean_winter", np.nan)),
        }

    return turbine_dict





def tubine_dict_to_dataframe(turbine_dict):
    records = []
    for tid, info in turbine_dict.items():
        records.append(
            {
                "tid": tid,
                "node_name": info["node_name"],
                "cf_bin": info["cf_bin"],
                "grid_lat": info["grid_lat"],
                "grid_lon": info["grid_lon"],
                "P": info["P"],
            }
        )
    df = pd.DataFrame.from_records(records)

    # drop entries without node or bin or coords
    df = df.dropna(subset=["node_name", "cf_bin", "grid_lat", "grid_lon"])

    if df.empty:
        return {}

    # ------------------------------------------------------------------
    # 2) Unique grid cells and cell IDs
    # ------------------------------------------------------------------
    latlon_pairs = list(zip(df["grid_lat"], df["grid_lon"]))
    cell_ids, _ = pd.factorize(latlon_pairs)
    df["cell_id"] = cell_ids
    cells = (
        df[["cell_id", "grid_lat", "grid_lon"]]
        .drop_duplicates()
        .set_index("cell_id")
        .sort_index()
    )

    return df, cells

def create_cf_profiles_for_cells(ds, cells, var_name="E-92_2350", years=None):
    da = ds[var_name]
    if years is not None:
        da = da.sel(time=da.time.dt.year.isin(years))

    cell_index = cells.index.values
    lats_da = xr.DataArray(
        cells["grid_lat"].values,
        dims=("cell",),
        coords={"cell": cell_index},
        name="lat_sel",
    )
    lons_da = xr.DataArray(
        cells["grid_lon"].values,
        dims=("cell",),
        coords={"cell": cell_index},
        name="lon_sel",
    )

    # dims: time, cell
    da_cells = da.sel(lat=lats_da, lon=lons_da, method="nearest")
    return da_cells


def aggregate_cf_bins(df):
    group_cell = (
        df.groupby(["node_name", "cf_bin", "cell_id"])
        .agg(
            N=("tid", "size"),
            P_total=("P", "sum"),
        )
        .reset_index()
    )

    # per (node, cf_bin) summary (for N)
    group_nb = (
        df.groupby(["node_name", "cf_bin"])
        .agg(
            N_total=("tid", "size"),
        )
        .reset_index()
        .set_index(["node_name", "cf_bin"])
    )

    return group_cell, group_nb




def create_node_dict_from_turbine(
    group_cell,
    group_nb,
    da_cells,
    winter_months=(10, 11, 12, 1, 2, 3),
):
    node_dict = {}
    opti = "sum"

    # 0) load all profiles for selected cells into memory once
    da_cells = da_cells.load()   # no more dask, just NumPy-backed

    group_nb_iter = list(group_nb.iterrows())
    total_groups = len(group_nb_iter)

    for idx, ((node_name, cf_bin), row_nb) in enumerate(group_nb_iter, start=1):
        if idx % 50 == 0 or idx == 1 or idx == total_groups:
            logging.info(f"Processing node-bin group {idx}/{total_groups}")

        sub = group_cell[
            (group_cell["node_name"] == node_name)
            & (group_cell["cf_bin"] == cf_bin)
        ]

        cell_ids_group = sub["cell_id"].values
        if len(cell_ids_group) == 0:
            continue

        weights = sub["P_total"].values  # numpy

        # profiles: dims (time, cell)
        profiles = da_cells.sel(cell=cell_ids_group)

        weights_da = xr.DataArray(
            weights,
            dims=("cell",),
            coords={"cell": cell_ids_group},
        )

        # everything below is now eager, no .compute()
        cf_profile_weighted = (profiles * weights_da).sum("cell") / weights_da.sum()

        P_group = float(weights.sum())  # MW

        np_profile = cf_profile_weighted * P_group  # power [MW]

        E_ann = float(np_profile.sum("time").values) /1000  # GWh

        is_winter = np_profile["time"].dt.month.isin(list(winter_months))
        E_win = float(np_profile.where(is_winter).sum("time").values) /1000  # GWh

        cf_mean_weighted = float(cf_profile_weighted.mean("time").values)

        N_group = int(row_nb["N_total"])

        node_dict.setdefault(node_name, {})
        node_dict[node_name].setdefault(cf_bin, {})

        node_dict[node_name][cf_bin][opti] = {
            "N": N_group,
            "E_ann": E_ann,
            "E_win": E_win,
            "P": P_group,
            "cf_mean": cf_mean_weighted,
            "np_profile": cf_profile_weighted.values,  # 1D ndarray
        }

    return node_dict

def filter_turbine_dict_public_acceptance(turbine_dict, threshold):
    return {
        tid: data
        for tid, data in turbine_dict.items()
        if data.get("public_acceptance", np.nan) >= threshold
    }



def main(mode, rcp_scenario, test_mode=False, public_acceptance_threshold=None):
    logging.info(f"Running simulation with: \n mode={mode}, \n rcp_scenario={rcp_scenario}, \n test_mode={test_mode}, \n public_acceptance_threshold={public_acceptance_threshold}")
    #bio_scenarios = ['current', 'target']
    bio_scenarios = ['current']  # for testing
    for bio_scenario in bio_scenarios:
        logging.info(f"Processing bio scenario: {bio_scenario} for rcp: {rcp_scenario}")
        TURBINE_DICT_PATH = f"{TURBINE_DICT_DIR}/turbine_dict_climate_{bio_scenario}_{rcp_scenario}_shifted.pkl"

        ####### CREATE TURBINE DICT WITH CLIMATE DATA #######
        if mode == 'create_turbine_dict':

            gdf = load_wind_trubine_placement(bio_scenario, test_mode)
            ds, years = load_time_series_zarr(rcp_scenario=rcp_scenario)
            #ds = align_climate_to_mask_grid(ds_raw, var_name="E-92_2350")


            logging.info(f"loaded zarr dataset for years: {years}")
            turbine_dict = build_turbine_dict_light(
                gdf=gdf,
                ds=ds,
                var_name="E-92_2350",
                year=2050,  # small test
            )


            print(turbine_dict[list(turbine_dict.keys())[0]])

            os.makedirs(os.path.dirname(TURBINE_DICT_PATH), exist_ok=True)
            with open(TURBINE_DICT_PATH, "wb") as f:
                pickle.dump(turbine_dict, f)

        ####### CREATE NODE DICT WITH AGGREGATED DATA #######
        #check turbine_dict exists
        elif mode == 'create_node_dict':
            if os.path.exists(TURBINE_DICT_PATH):
                with open(TURBINE_DICT_PATH, "rb") as f:
                    turbine_dict = pickle.load(f)
            else:
                logging.error(f"Turbine dict not found at {TURBINE_DICT_PATH}")
                continue
            logging.info("Loaded turbine_dict from disk")

            if public_acceptance_threshold:
                turbine_dict = filter_turbine_dict_public_acceptance(turbine_dict, public_acceptance_threshold)
                public_acceptance_name = str(public_acceptance_threshold).replace('.','')

            # delet {2039: ...} from cf_ann to reduce size and store it as float
            for tid in turbine_dict:
                if 'cf_ann' in turbine_dict[tid]:
                    turbine_dict[tid]['cf_ann'] = float(list(turbine_dict[tid]['cf_ann'].values())[0])
            # create df from turbine_dict
            df_turbine_dict = pd.DataFrame.from_dict(turbine_dict, orient='index').reset_index().rename(columns={'index':'tid'})

            # df_turbine_dict to geoDataFrame on grid_lat and gird_lon using geopandas
            gdf_turbine_dict = gpd.GeoDataFrame(
                df_turbine_dict,
                geometry=gpd.points_from_xy(df_turbine_dict.grid_lon, df_turbine_dict.grid_lat),
                crs=TARGET_CRS
            )

            # save gdf_turbine_dict to geojson for checking
            gdf_turbine_dict.to_file("data\\2_intermediate_files\\check_turbine_placement\\gdf_turbine_shifted.geojson", driver='GeoJSON')
            logging.info(f"Created dataframe from turbine_dict with {len(df_turbine_dict)} turbines")

            # 1) build df, cells
            df, cells = tubine_dict_to_dataframe(turbine_dict)
            # save df 
            df_turbine_dict.to_csv("data\\2_intermediate_files\\check_turbine_placement\\df_turbine_shifted.csv", index=False)

            # # 2) shrink for test mode
            # if test_mode:
            #     cells = cells.head(N_CELLS_TEST)
            #     logging.info(f"TEST_MODE: using only {len(cells)} grid cells")

            #     df = df[df["cell_id"].isin(cells.index)]
            #     logging.info(f"TEST_MODE: df reduced to {len(df)} rows for selected cells")

            # # 3) load ds + create da_cells only for selected cells
            # ds, years = load_time_series_zarr(rcp_scenario=rcp_scenario)
            # for year in years:
            #     da_cells = create_cf_profiles_for_cells(
            #         ds,
            #         cells,
            #         var_name="E-92_2350",
            #         years=[year],
            #     )
            #     logging.info("Created capacity factor profiles for cells")

            #     group_cell, group_nb = aggregate_cf_bins(df)
            #     logging.info("Grouped data to node and CF bin level")

            #     node_dict = create_node_dict_from_turbine(
            #         group_cell,
            #         group_nb,
            #         da_cells,
            #     )
            #     logging.info("Created node_dict with aggregated data")
            #     if public_acceptance_threshold:
            #         NODE_DICT_PATH = os.path.join(
            #             NODE_DICT_DIR, f"node_dict_climate_{bio_scenario}_{rcp_scenario}_{year}_pa{public_acceptance_name}.pkl"
            #         )
            #     else:
            #         NODE_DICT_PATH = os.path.join(
            #             NODE_DICT_DIR, f"node_dict_climate_{bio_scenario}_{rcp_scenario}_{year}_pa00.pkl"
            #         )
            #     os.makedirs(os.path.dirname(NODE_DICT_PATH), exist_ok=True)
            #     with open(NODE_DICT_PATH, "wb") as f:
            #         pickle.dump(node_dict, f)
            #     logging.info(f"Saved node_dict to {NODE_DICT_PATH}")
        else:
            logging.error(f"Unknown mode: {mode}. Available modes: create_turbine_dict, create_node_dict")

if __name__ == "__main__":
    main(
        mode='create_node_dict',  # 'create_turbine_dict' or 'create_node_dict'
        rcp_scenario="rcp26", # rcp26 or rcp85
        test_mode = False, 
        public_acceptance_threshold = 00
    )