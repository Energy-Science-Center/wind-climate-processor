"""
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
MUN_TO_NODE_UPDATED_FILE = "data/1_inputs/nexuse/munis_nodes_names.pickle"
TARGET_CRS = "EPSG:4326"  # WGS84 lat/lon
CLIMATE_WIND_DIR = "data/1_inputs/wind_power_rcp26.zarr"  # adjust to your folder
BIN_EDGES = [0, 0.15, 0.2, 0.25, 0.3, 1]
BIN_LABELS = ["cf_bin5", "cf_bin4", "cf_bin3", "cf_bin2", "cf_bin1"]
TURBINE_DICT_DIR = "data/2_intermediate_files/turbine_dict_climate"
NODE_DICT_DIR = "data/3_final_files/wind/wind_node_dict_incr_climate"

# --- add at the top ---
TEST_MODE = False
N_TURBINES_TEST = 1000   # how many turbines to keep
N_CELLS_TEST    = 100   # how many grid cells to keep
YEARS_TEST      = [2039]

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



def load_wind_trubine_placement(bio_scenario):
    """
    cols: ['municipality', 'P', 'public_acceptance', 'geometry']
    """
    file = f"2025-09-30_turbine_placement_{bio_scenario}_adjusted.geojson"
    cols = ['municipality','public_acceptance', 'geometry']
    gdf = gpd.read_file(f"{TURBINE_PLACEMENT_FOLDER}\\{file}")
    gdf = gdf[cols]

    gdf_updated = assign_municipality_to_node(gdf)
    # change crs
    gdf_updated = gdf_updated.to_crs(TARGET_CRS)
    gdf_updated["P"] = 2.35  # MW per turbine    
    
    if TEST_MODE:
        # e.g. only first N turbines (or filter by one municipality)
        gdf_updated = gdf_updated.head(N_TURBINES_TEST)
        logging.info(f"TEST_MODE: using only {len(gdf_updated)} turbines")

    return gdf_updated

def load_wind_mask_to_grid(ds):
    """Load wind mask GeoTIFF and resample to the lat/lon grid of ds."""
    mask = rxr.open_rasterio(WIND_MASK_PATH).squeeze(drop=True)  # dims: y, x

    # ensure CRS and reproject if needed
    if mask.rio.crs is None:
        mask = mask.rio.write_crs(TARGET_CRS)
    if mask.rio.crs.to_string() != TARGET_CRS:
        logging.info(f"Reprojecting mask from {mask.rio.crs} to {TARGET_CRS}")
        mask = mask.rio.reproject(TARGET_CRS)

    # rename dims to lat/lon
    mask = mask.rename({"y": "lat", "x": "lon"})

    # resample/interpolate to dataset grid
    mask_on_grid = mask.interp(
        lat=ds["lat"],
        lon=ds["lon"],
        method="nearest",
    )

    # make sure it's 0/1 or True/False
    logging.info("Loaded wind mask")
    return (mask_on_grid == 1)


def load_time_series_zarr():
    """Load the climate-impacted time series zarr dataset and apply mask."""
    logging.info(f"Start loading zarr dataset")
    ds = xr.open_zarr(CLIMATE_WIND_DIR)
    logging.info("Loading mask file")
    mask_on_grid = load_wind_mask_to_grid(ds)  # dims: lat, lon, bool

    valid = mask_on_grid               # True where you keep data

    # keep only lat that have at least one True over lon
    lat_keep = valid["lat"].where(valid.any("lon"), drop=True)
    # keep only lon that have at least one True over lat
    lon_keep = valid["lon"].where(valid.any("lat"), drop=True)

    # subset ds once
    ds = ds.sel(lat=lat_keep, lon=lon_keep)               # broadcast to (time, lat, lon)
    logging.info("Applied wind mask to dataset")
    # check that there is still data after masking
    #valid_count = ds["E-92_2350"].isel(time=0).count().compute()
    #logging.info(f"Non-NaN points after masking: {int(valid_count)}")

    years = sorted(set(ds["time"].dt.year.values))
    logging.info(f"Available years in the dataset (after mask): {years}")

    return ds, years





def build_turbine_dict_light(
    gdf,
    ds,
    var_name="E-92_2350",
    years=None,
    bin_edges=None,
    bin_labels=None,
):
    """
    Build a memory-light turbine_dict.

    For each turbine (row in gdf) store:
      - municipality
      - node_name
      - P
      - public_acceptance
      - grid_lat, grid_lon  (nearest Zarr grid point)
      - cf_ann: {year: annual_CF_at_grid_point}
      - cf_bin: CF bin from mean CF over selected years

    Parameters
    ----------
    gdf : GeoDataFrame
        Must contain: ['municipality', 'P', 'public_acceptance', 'node_name', 'geometry'].
        CRS must be EPSG:4326.
    ds : xarray.Dataset
        Zarr dataset with `var_name` on dims (time, lat, lon).
    var_name : str
        Name of data variable in ds.
    years : list[int] or None
        Years to use (e.g. [2039] for a test). If None, use all years.
    bin_edges : list[float] or None
        CF bin edges (default: [0, 0.15, 0.2, 0.25, 0.3, 1]).
    bin_labels : list[str] or None
        CF bin labels (default: ["cf_bin5", "cf_bin4", "cf_bin3", "cf_bin2", "cf_bin1"]).

    Returns
    -------
    turbine_dict : dict
        Keys: turbine_id (gdf index).
        Values: dict with fields described above.
    """

    if bin_edges is None:
        bin_edges = [0, 0.15, 0.2, 0.25, 0.3, 1]
    if bin_labels is None:
        bin_labels = ["cf_bin5", "cf_bin4", "cf_bin3", "cf_bin2", "cf_bin1"]

    da = ds[var_name]

    # restrict to desired years (still lazy)
    if years is not None:
        da = da.sel(time=da.time.dt.year.isin(years))

    # annual mean CF per grid cell (lazy, stays on disk)
    da_cf_ann = da.groupby("time.year").mean("time")  # dims: year, lat, lon

    # prepare turbine coordinates (vectorised selection)
    turbine_ids = gdf.index.to_numpy()
    logging.info("Selecting lats/lons for turbines")
    lats = xr.DataArray(
        gdf.geometry.y.values,
        dims=("turbine",),
        coords={"turbine": turbine_ids},
        name="lat_sel",
    )
    lons = xr.DataArray(
        gdf.geometry.x.values,
        dims=("turbine",),
        coords={"turbine": turbine_ids},
        name="lon_sel",
    )

    # annual CF at turbine locations (still dask, but small after compute)
    # dims: year, turbine
    logging.info("Assigning annual CF to turbines using nearest grid point")
    da_turb_ann = da_cf_ann.sel(lat=lats, lon=lons, method="nearest")

    # compute only this small subset into memory
    da_turb_ann = da_turb_ann.compute()

    # obtain the actual grid lat/lon used after 'nearest' (per turbine)
    grid_lats = da_turb_ann["lat"].values   # shape: (turbine,)
    grid_lons = da_turb_ann["lon"].values   # shape: (turbine,)

    # turbine coords
    tur_lat = gdf.geometry.y.values
    tur_lon = gdf.geometry.x.values

    # grid coords used by .sel(method="nearest")
    grid_lat = grid_lats
    grid_lon = grid_lons

    # haversine distance in meters (vectorised)
    R = 6371000  # Earth radius [m]
    phi1 = np.radians(tur_lat)
    phi2 = np.radians(grid_lat)
    dphi = np.radians(grid_lat - tur_lat)
    dlambda = np.radians(grid_lon - tur_lon)

    a = np.sin(dphi/2)**2 + np.cos(phi1)*np.cos(phi2)*np.sin(dlambda/2)**2
    dist_m = 2 * R * np.arcsin(np.sqrt(a))    # shape: (turbine,)


    # mean CF over selected years for binning (per turbine)
    # mean CF over selected years for binning (per turbine)
    cf_mean_over_years = da_turb_ann.mean("year")  # dims: turbine
    cf_vals = cf_mean_over_years.values  # np.array, shape (turbine,)

    # make a Series indexed by turbine_id for robust lookup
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


    turbine_dict = {}
    years_arr = da_turb_ann["year"].values  # e.g. [2039, 2040, ...]
    logging.info("Building turbine_dict")
    for i, tid in enumerate(turbine_ids):
        row = gdf.loc[tid]

        # annual CF per year for this turbine
        cf_ann_da = da_turb_ann.isel(turbine=i)  # dims: year
        cf_ann = {
            int(y): float(cf_ann_da.sel(year=y).values)
            for y in years_arr
        }

        cf_bin_raw = cf_bins.loc[tid]
        cf_bin_label = str(cf_bin_raw) if pd.notna(cf_bin_raw) else None

        turbine_dict[tid] = {
            "municipality": row["municipality"],
            "node_name": row["node_name"],
            "P": float(row["P"]),
            "public_acceptance": float(row["public_acceptance"]),
            "grid_lat": float(grid_lats[i]),
            "grid_lon": float(grid_lons[i]),
            "cf_ann": cf_ann,
            "cf_bin": cf_bin_label,
            "dist_to_grid_m": float(dist_m[i]),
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

# def create_node_dict_from_turbine(
#     group_cell,
#     group_nb,
#     da_cells,
#     winter_months=(10, 11, 12, 1, 2, 3),
# ):
#     """
#     Build node_dict from turbine_dict and the climate-impacted CF dataset.

#     node_dict[node][cf_bin]["sum"] = {
#         "N": total_N,
#         "E_ann": total_E_ann,
#         "E_win": total_E_win,
#         "P": total_P,
#         "cf_mean": cf_mean_weighted,
#         "np_profile": np_profile_weighted (1D np.array over time),
#     }
#     """

#     node_dict = {}
#     opti = "sum"
#     for (node_name, cf_bin), row_nb in group_nb.iterrows():
#         # all cells used by this node+bin
#         sub = group_cell[
#             (group_cell["node_name"] == node_name)
#             & (group_cell["cf_bin"] == cf_bin)
#         ]

#         cell_ids_group = sub["cell_id"].values
#         weights = sub["P_total"].values  # MW per cell

#         if len(cell_ids_group) == 0:
#             continue

#         # CF profiles for these cells
#         profiles = da_cells.sel(cell=cell_ids_group)  # dims: time, cell

#         # weighted mean CF profile over cells
#         weights_da = xr.DataArray(
#             weights,
#             dims=("cell",),
#             coords={"cell": cell_ids_group},
#         )
#         cf_profile_weighted = (profiles * weights_da).sum("cell") / weights_da.sum()
#         # compute to in-memory numpy-backed array
#         cf_profile_weighted = cf_profile_weighted.compute()

#         # total installed capacity for this node+bin
#         P_group = float(weights_da.sum().compute())

#         # power profile [MW]
#         np_profile = (cf_profile_weighted * P_group).compute()

#         # annual energy [MWh], assuming hourly timestep
#         E_ann = float(np_profile.sum("time").compute())

#         # winter energy [MWh]
#         is_winter = np_profile["time"].dt.month.isin(list(winter_months))
#         E_win = float(np_profile.where(is_winter).sum("time").compute())

#         # mean CF over all hours
#         cf_mean_weighted = float(cf_profile_weighted.mean("time").compute())

#         # store 1D numpy array
#         np_profile_1d = np_profile.values  # now real numpy array


#         # total number of turbines in this node+bin
#         N_group = int(row_nb["N_total"])

#         # ensure node_dict structure
#         node_dict.setdefault(node_name, {})
#         node_dict[node_name].setdefault(cf_bin, {})

#         node_dict[node_name][cf_bin][opti] = {
#             "N": N_group,
#             "P": P_group,
#             "E_ann": E_ann,
#             "E_win": E_win,
#             "cf_mean": cf_mean_weighted,
#             "np_profile": np_profile_1d  # 1D numpy array over time
#         }

#     return node_dict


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

        E_ann = float(np_profile.sum("time").values)

        is_winter = np_profile["time"].dt.month.isin(list(winter_months))
        E_win = float(np_profile.where(is_winter).sum("time").values)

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
            "np_profile": np_profile.values,  # 1D ndarray
        }

    return node_dict


def main():
    print("Creating node_dict with climate-impacted data...")
    bio_scenarios = ['current']
    for bio_scenario in bio_scenarios:
        TURBINE_DICT_PATH = os.path.join(
            TURBINE_DICT_DIR, f"turbine_dict_climate_{bio_scenario}.pkl")
        print(TURBINE_DICT_PATH)
        # data\2_intermediate_files\wind\turbine_dict_climate\turbine_dict_climate_current.pkl
        # ####### CREATE TURBINE DICT WITH CLIMATE DATA #######
        # gdf = load_wind_trubine_placement(bio_scenario)
        # ds, years = load_time_series_zarr()

        # # # OPTIONAL: if you really want an on-disk copy, use NetCDF instead:
        # # out_path_ds = (
        # #     "data\\2_intermediate_files\\wind\\turbine_dict_climate"
        # #     f"\\zarr_dataset_{bio_scenario}.nc"
        # # )
        # # os.makedirs(os.path.dirname(out_path_ds), exist_ok=True)
        # # ds.to_netcdf(out_path_ds)

        # logging.info(f"loaded zarr dataset for years: {years}")
        # turbine_dict = build_turbine_dict_light(
        #     gdf=gdf,
        #     ds=ds,
        #     var_name="E-92_2350",
        #     years=[2039],  # small test
        # )

        # print(turbine_dict[list(turbine_dict.keys())[0]])

        # os.makedirs(os.path.dirname(TURBINE_DICT_PATH), exist_ok=True)
        # with open(TURBINE_DICT_PATH, "wb") as f:
        #     pickle.dump(turbine_dict, f)

        ####### CREATE NODE DICT WITH AGGREGATED DATA #######
        # chheck turbine_dict exists
        if os.path.exists(TURBINE_DICT_PATH):
            with open(TURBINE_DICT_PATH, "rb") as f:
                turbine_dict = pickle.load(f)
        else:
            logging.error(f"Turbine dict not found at {TURBINE_DICT_PATH}")
            continue
        logging.info("Loaded turbine_dict from disk")

        # 1) build df, cells
        df, cells = tubine_dict_to_dataframe(turbine_dict)

        # 2) shrink for test mode
        if TEST_MODE:
            cells = cells.head(N_CELLS_TEST)
            logging.info(f"TEST_MODE: using only {len(cells)} grid cells")

            df = df[df["cell_id"].isin(cells.index)]
            logging.info(f"TEST_MODE: df reduced to {len(df)} rows for selected cells")

        # 3) load ds + create da_cells only for selected cells
        ds, years = load_time_series_zarr()
        YEAR = 2050
        da_cells = create_cf_profiles_for_cells(
            ds,
            cells,
            var_name="E-92_2350",
            years=[YEAR],
        )
        logging.info("Created capacity factor profiles for cells")

        group_cell, group_nb = aggregate_cf_bins(df)
        logging.info("Grouped data to node and CF bin level")

        node_dict = create_node_dict_from_turbine(
            group_cell,
            group_nb,
            da_cells,
        )
        logging.info("Created node_dict with aggregated data")

        NODE_DICT_PATH = os.path.join(
            NODE_DICT_DIR, f"node_dict_climate_{bio_scenario}_{YEAR}.pkl"
        )
        os.makedirs(os.path.dirname(NODE_DICT_PATH), exist_ok=True)
        with open(NODE_DICT_PATH, "wb") as f:
            pickle.dump(node_dict, f)
        logging.info(f"Saved node_dict to {NODE_DICT_PATH}")

if __name__ == "__main__":
    main()