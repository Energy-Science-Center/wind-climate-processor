import logging
from pathlib import Path
import pandas as pd
import numpy as np
import pickle
import os, re
from itertools import product

logging.basicConfig(level=logging.INFO, format="%(asctime)s — %(levelname)s — %(message)s")


NEXUSE_TEMPLATE_FILE = "data/1_inputs/nexuse/Nexuse_DB-Input_v48_TYNDP24-DE09_CentIvPV_template.xlsx"


def remove_feb_29_hours(profile):
    feb_29_start = (31 + 28) * 24
    feb_29_end = feb_29_start + 24
    return np.concatenate([profile[:feb_29_start], profile[feb_29_end:]])



def generate_new_profiles(node_dict, skip_cf_bin5=False):
    """
    node_dict structure:
        node_dict[year][node][cf_bin] = {
            "N", "E_ann", "E_win", "P", "cf_mean", "np_profile"
        }
    """
    logging.info("Generating new profiles from aggregated node_dict...")
    new_profiles = []

    # counters per cf_bin (no season anymore)
    bin_counts = {f"cf_bin{i}": 1 for i in range(1, 6)}


    for year, nodes in node_dict.items():
        logging.info(f"Processing year {year} of node dict")

        for node, node_data in nodes.items():
            if node in [np.nan, "nan"]:
                raise ValueError(f"Invalid node: {node}")

            for bin_key, bin_data in node_data.items():
                if bin_key not in bin_counts:
                    continue
                if skip_cf_bin5 and bin_key == "cf_bin5":
                    continue

                profile = np.asarray(bin_data.get("np_profile", None))
                P = bin_data.get("P", 0) or 0

                if profile is None or P <= 0:
                    continue

                if len(profile) != 8760:
                    profile = remove_feb_29_hours(profile)
                    logging.debug(
                        "Removed Feb 29 hours for node %s - %s (year %s)",
                        node, bin_key, year
                    )
                    if len(profile) != 8760:
                        raise ValueError(
                            f"Profile for {node} - {bin_key} (year {year}) "
                            f"has length {len(profile)}"
                        )

                if np.all(np.isnan(profile)) or np.all(profile == 0):
                    continue

                scaled_profile = profile * P
                cat = bin_key[-1]

                bin_index = bin_counts[bin_key]
                name = f"CH_RES_Wind_Cd1_cat{cat}_{bin_index}"

                new_profiles.append({
                    "cf_bin": int(cat),
                    "bin_index": bin_index,
                    "node": node,
                    "P": P,
                    "Name": name,
                    "year": int(year),
                    "type": "WindGen",
                    "resolution": 1,
                    "unit": "MWh",
                    "profile_array": scaled_profile,
                })

                bin_counts[bin_key] += 1


    # ordering only by cf_bin, then index
    new_profiles.sort(key=lambda r: (r["cf_bin"], r["bin_index"]))

    # build final table with automatic numbering
    final_rows = []
    current_id = 1

    for row in new_profiles:
        profile_number = current_id
        current_id += 1

        out_row = {
            "Profile Number": profile_number,
            "Name": row["Name"],
            "Country": "CH",
            "node": row["node"],
            "P": row["P"],
            "year": row["year"],
            "type": row["type"],
            "resolution": row["resolution"],
            "unit": row["unit"],
        }

        out_row.update({i + 1: v for i, v in enumerate(row["profile_array"])})

        stats = {
            "": "",
            "SUM": np.nansum(row["profile_array"]),
            "MAX": np.nanmax(row["profile_array"]),
            "MIN": np.nanmin(row["profile_array"]),
            "AVG": np.nanmean(row["profile_array"]),
            "Std Dev": np.nanstd(row["profile_array"]),
        }
        out_row.update(stats)

        final_rows.append(out_row)

    logging.info("Modified profiles from node dict to nexus-e format")
    return pd.DataFrame(final_rows)

def extract_template_values(df_gens):
    mask = df_gens['name'].astype(str).str.contains("CH_RES_Wind") & df_gens['start_year'].isin([2030, 2040, 2050])
    filtered = df_gens[mask].copy()
    if filtered.empty:
        raise ValueError("No matching generator rows found.")


    exclude_cols = {
        'GenNum', 'name', 'Gen_ID', 'AfemNodeNum', 'NodeCode', 'NodeName', 'NodeId',
        'Canton', 'CantonCode', 'start_year', 'end_year (50yrNucl)',
        'P_gen_max in 2015 (MW)', 'idProfile', 'Fixed O&M Costs (Euro/MW/yr)',
        'Investment Cost (Euro/MWel/yr)', 'IC lookup'
    }
    template_cols = set(df_gens.columns) - exclude_cols
    template_values = {}
    for col in template_cols:
        vals = filtered[col].dropna().unique()
        template_values[col] = vals[0] if len(vals) == 1 else None

    year_config = {}
    for year in [2030, 2040, 2050]:
        cols_to_extract = [
            'Fixed O&M Costs (Euro/MW/yr)',
            'IC lookup',
            'Investment Cost (Euro/MWel/yr)'
        ]
        year_subset = filtered.loc[filtered['start_year'] == year, cols_to_extract].dropna(how='all')
        config = {}
        for col in cols_to_extract:
            vals = year_subset[col].dropna().unique()
            if len(vals) != 1:
                raise ValueError(f"Unexpected values for '{col}' in year {year}: {vals}")
            config[col] = vals[0]
        year_config[year] = config

    return template_values, year_config, df_gens.columns.tolist()

def build_node_info_lookup(df_gens):
    key_cols = ['Gen_ID', 'AfemNodeNum', 'NodeCode', 'NodeName', 'NodeId', 'Canton', 'CantonCode']
    lookup = {}
    grouped = df_gens.dropna(subset=['NodeId']).groupby('NodeId')
    for node_id, group in grouped:
        sample = group.iloc[0]
        lookup[node_id] = {col: sample[col] for col in key_cols}
    return lookup


def generate_new_gens_rows(df_profiles, node_info_lookup, template_values, year_config):
    """
    df_profiles: output of generate_new_profiles (one row per profile)
      - must contain columns: ['Profile Number', 'Name', 'node', 'P', 'year', ...]

    node_info_lookup: dict[node_id] -> {
        'AfemNodeNum', 'NodeCode', 'NodeName',
        'Canton', 'CantonCode'
    }

    year_config: dict[start_year] -> {
        'Fixed O&M Costs (Euro/MW/yr)',
        'IC lookup',
        'Investment Cost (Euro/MWel/yr)',
        ...
    }

    GenNum is assigned sequentially from 1.
    Year ranges are created automatically from the set of years in df_profiles:
      - each year is a start_year
      - end_year is (next_start_year - 1), last one goes to 2100.
    """
    new_rows = []
    current_id = 1

    # determine automatic year ranges from df_profiles
    years_sorted = sorted(int(y) for y in df_profiles["year"].unique())
    year_to_end = {}
    for i, y in enumerate(years_sorted):
        if i < len(years_sorted) - 1:
            year_to_end[y] = years_sorted[i + 1] - 1
        else:
            year_to_end[y] = 2100  # open-ended for last period

    logging.info("Year ranges used for generators:")
    for y in years_sorted:
        logging.info("  %s -> %s", y, year_to_end[y])

    for _, row in df_profiles.iterrows():
        node_id = row["node"]
        base_name = row["Name"].rsplit("_", 1)[0].replace("CH_", "")
        start_year = int(row["year"])

        if start_year not in year_config:
            raise KeyError(f"start_year {start_year} not in year_config")
        
        year_cfg = year_config[start_year]
        end_year = year_to_end[start_year]
        

        gen_num = current_id
        current_id += 1

        node_info = node_info_lookup[node_id]

        gen_row = {
            "GenNum": gen_num,
            "name": row["Name"],
            "Gen_ID": f"{base_name}_{node_id}",
            "AfemNodeNum": node_info["AfemNodeNum"],
            "NodeCode": node_info["NodeCode"],
            "NodeName": node_info["NodeName"],
            "NodeId": node_id,
            "Canton": node_info["Canton"],
            "CantonCode": node_info["CantonCode"],
            "start_year": start_year,
            "end_year (50yrNucl)": end_year,
            "P_gen_max in 2015 (MW)": row["P"],
            "idProfile": row["Profile Number"],
            "Fixed O&M Costs (Euro/MW/yr)": year_cfg["Fixed O&M Costs (Euro/MW/yr)"],
            "IC lookup": year_cfg["IC lookup"],
            "Investment Cost (Euro/MWel/yr)": year_cfg["Investment Cost (Euro/MWel/yr)"],
            **template_values,
        }

        new_rows.append(gen_row)

    logging.info("Generated %d generator rows", len(new_rows))
    return pd.DataFrame(new_rows)




def get_node_dict(node_dict_path):
    """
    Returns loaded node_dict from:
    base/rcp/bio_<bio>/public<pa>/node_dict.pkl
    """


    if not node_dict_path.exists():
        raise FileNotFoundError(f"node_dict not found: {node_dict_path}")

    with open(node_dict_path, "rb") as f:
        node_dict = pickle.load(f)

    # check if years exist
    if not isinstance(node_dict, dict) or len(node_dict) == 0:
        raise ValueError(f"Loaded node_dict is empty or invalid: {node_dict_path}")

    logging.info(
        "Loaded node_dict from %s with years: %s",
        node_dict_path,
        sorted(node_dict.keys()),
    )

    return node_dict

# --------------- MAIN ---------------
def main(parent_dir, rcps, bios, pas):


    # Load Nexus-e template once
    logging.info("Loading Nexus-e template...")
    
    df_gens_template = pd.read_excel(NEXUSE_TEMPLATE_FILE, sheet_name="gens")
    df_node_info_lookup = pd.read_excel(NEXUSE_TEMPLATE_FILE, sheet_name="node_info_lookup")
    node_info_lookup = df_node_info_lookup.set_index('NodeId').to_dict(orient='index')


    template_values, year_config, cols_order_gens = extract_template_values(df_gens_template)
    logging.info("Loaded Nexus-e template.")

    for rcp, bio, pa in product(rcps, bios, pas):
        logging.info(f"Processing RCP: {rcp}, BIO: {bio}, PA: {pa}")

        ##### DEFINE_PATHS #####
        base_path = Path(parent_dir)
        node_dict_path = base_path / "node_dicts" / rcp / f"bio_{bio}" / f"public{pa}" / "node_dict.pkl"

        nexuse_output_path = base_path / "nexuse_files" / rcp / f"bio_{bio}" / f"public{pa}"
        profile_path = nexuse_output_path / "profiles.csv"
        gens_path = nexuse_output_path / "gens.csv"

        ###### Create output directory ######
        nexuse_output_path.mkdir(parents=True, exist_ok=True)
        logging.info(f"Created output directory: {nexuse_output_path}")

        ###### LOAD NODE DICT ##########################
        node_dict = get_node_dict(node_dict_path)
        logging.info("Loaded node_dict")

        ###### ADD PROFILES ##########################
        logging.info("Generating new profiles...")
        df_new_profiles = generate_new_profiles(
            node_dict,
            skip_cf_bin5=False
        )
        df_new_profiles_save = df_new_profiles.drop(columns=['node', 'P'])
        df_new_profiles_save = df_new_profiles_save.sort_values('Profile Number')

        ######## ADD GENS #####################################################

        df_new_gens = generate_new_gens_rows(
            df_new_profiles,
            node_info_lookup,
            template_values,
            year_config
        )

        ###### SAVE FILES #########################################################
        df_new_profiles_save.to_csv(profile_path, index=False)
        logging.info(f"Profiles saved to {profile_path}")
        df_new_gens[cols_order_gens].to_csv(gens_path, index=False)
        logging.info(f"Gens saved to {gens_path}")

if __name__ == "__main__":
    main(
        parent_dir = "data/3_final_files/wind/wind_node_dict_incr_climate",
        rcps=["rcp26", "rcp85"],
        bios=["current", "target"],
        pas=["00", "06"])
