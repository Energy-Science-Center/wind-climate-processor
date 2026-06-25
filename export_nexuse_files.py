"""
Module: export_nexuse_files_climate
Author: Jara Spaete
Created: 2026-03-12

Description:
Exports node-level NetCDF files to Nexus-E profiles.csv and gens.csv.

Follows the same structure as wind_node_nc_to_nexuse.py in s2z_BIO2NexusE.

For each node_dict_*.nc file in nc_folder:
- Year is parsed from the filename suffix: node_dict_{mask}_{rcp}_{nexus_year}.nc
- hourly_profile (dims: node × time × bin) is scaled by installed capacity P
  to produce 8760-hour MWh profiles.
- Generator metadata rows are created from the node-info lookup and cost tables.
- Outputs are written to output_dir/{nc_stem}/profiles.csv + gens.csv.

Cost data (investment + FOM) is read from CSV files in costs.data_dir
and annualized using WACC and lifetime parameters (same as BIO2NexusE).

Configuration: modules_playlist/wind_node_nc_to_nexus_csv.toml
"""

import logging
import os
import unicodedata
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from column_map import apply_db_format_gens, apply_db_format_profiles

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib


logging.basicConfig(
    level=logging.INFO, format="%(asctime)s — %(levelname)s — %(message)s"
)

# =============================================================================
# String sanitization
# =============================================================================

# German umlauts must be expanded before generic decomposition,
# otherwise ä → a (not ae), which is incorrect in German contexts.
_UMLAUT_MAP = str.maketrans({
    "ä": "ae", "ö": "oe", "ü": "ue",
    "Ä": "Ae", "Ö": "Oe", "Ü": "Ue",
    "ß": "ss",
})


def _sanitize(value: str) -> str:
    """Replace umlauts and other non-ASCII characters with ASCII equivalents."""
    value = value.translate(_UMLAUT_MAP)
    # Decompose remaining accented chars (e.g. é → e + combining accent) and drop the accent
    return "".join(
        c for c in unicodedata.normalize("NFD", value)
        if unicodedata.category(c) != "Mn"   # Mn = non-spacing mark (accent)
    )


def _sanitize_df(df: pd.DataFrame) -> pd.DataFrame:
    """Apply _sanitize to every string cell in a DataFrame (in-place copy)."""
    df = df.copy()
    for col in df.select_dtypes(include="object").columns:
        df[col] = df[col].apply(
            lambda v: _sanitize(v) if isinstance(v, str) else v
        )
    return df


# =============================================================================
# Defaults (overridden by TOML)
# =============================================================================

DEFAULT_COST_SCENARIO   = "Reference"
DEFAULT_COST_TECHNOLOGY = "WindOn"
DEFAULT_COST_SIZE       = ""
DEFAULT_COST_YEARS      = (2030, 2040, 2050)
DEFAULT_END_YEAR_SPAN   = 9


# =============================================================================
# Configuration
# =============================================================================

def _load_config(config_path: Path) -> dict:
    if not config_path or not Path(config_path).exists():
        return {}
    with open(config_path, "rb") as f:
        return tomllib.load(f)


def _deep_merge(base: dict, overrides: dict) -> dict:
    """Recursively merge overrides into base (in-place). Returns base."""
    for k, v in overrides.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_merge(base[k], v)
        else:
            base[k] = v
    return base


# =============================================================================
# Strgrid path resolver
# =============================================================================

def _resolve_strgrid_paths(config: dict) -> None:
    """
    Resolve node_codes (and voronoi_shp) from strgrid_dir + strgrid version,
    and inject them into config["paths"] in-place.

    Expected folder layout under strgrid_dir:
        strgird{year}/
            nodeCodes_strgrid{year}.xlsx
            strgird{year}_shp/
                *.shp

    processing.strgrid must be "strgrid2017" or "strgrid2040".
    """
    strgrid = config.get("processing", {}).get("strgrid")
    if not strgrid:
        return

    strgrid_dir = config.get("paths", {}).get("strgrid_dir")
    if not strgrid_dir:
        raise ValueError(
            "processing.strgrid is set but paths.strgrid_dir is missing in config"
        )

    year = strgrid.replace("strgrid", "")           # "2017" or "2040"
    subfolder  = Path(strgrid_dir) / f"strgird{year}"
    shp_folder = subfolder / f"strgird{year}_shp"
    node_codes = subfolder / f"nodeCodes_strgrid{year}.xlsx"

    # Voronoi shapefile
    shp_files = list(shp_folder.glob("*.shp")) if shp_folder.exists() else []
    if not shp_files:
        raise FileNotFoundError(
            f"Voronoi shapefile not found for strgrid='{strgrid}'.\n"
            f"  Looked in:        {shp_folder}\n"
            f"  Expected pattern: *.shp"
        )

    # nodeCodes
    if not node_codes.exists():
        raise FileNotFoundError(
            f"nodeCodes file not found for strgrid='{strgrid}'.\n"
            f"  Looked in:      {subfolder}\n"
            f"  Expected name:  nodeCodes_strgrid{year}.xlsx"
        )

    config.setdefault("paths", {})
    config["paths"]["voronoi_shp"] = str(shp_files[0])
    config["paths"]["node_codes"]  = str(node_codes)
    logging.info(f"strgrid='{strgrid}': voronoi_shp → {shp_files[0].name}")
    logging.info(f"strgrid='{strgrid}': node_codes  → {node_codes.name}")

    # Node-level outputs are specific to this strgrid version — append it as
    # the final path segment so different strgrid runs never overwrite each other.
    # run_pipeline.py shares one [paths] dict across stages, so this must be
    # idempotent against being called more than once on the same dict.
    for key in ("node_nc_dir", "nexuse_csv_dir"):
        base_dir = config["paths"].get(key)
        if base_dir and Path(base_dir).name != strgrid:
            config["paths"][key] = str(Path(base_dir) / strgrid)


# =============================================================================
# Cost helpers  (identical to s2z_BIO2NexusE wind_node_nc_to_nexuse.py)
# =============================================================================

def _read_cost_data(cost_data_dir: Path) -> tuple:
    df_inv = pd.read_csv(cost_data_dir / "investment_costs.csv")
    df_ann = pd.read_csv(cost_data_dir / "annualization_parameters.csv")
    df_fom = pd.read_csv(cost_data_dir / "FOM_costs.csv")
    df_conv = pd.read_csv(cost_data_dir / "currency_conversion.csv")
    currency_conversion = {
        (r["From"], r["To"]): r["ConversionFactor"] for _, r in df_conv.iterrows()
    }
    return df_inv, df_ann, df_fom, currency_conversion


def _calculate_annualized_costs(df_inv, df_ann, currency_conversion) -> pd.DataFrame:
    df = df_inv.merge(df_ann, on="Technology", how="left")

    missing = df["WACC"].isna()
    if missing.any():
        logging.warning(
            "No annualization params for: %s — using 5%% WACC, 30yr",
            df.loc[missing, "Technology"].unique(),
        )
        df.loc[missing, "WACC"] = 0.05
        df.loc[missing, "Lifetime"] = 30

    chf_to_eur = currency_conversion.get(("CHF", "EUR"), 1.1)
    chf_mask = df["Unit"].str.contains("CHF", na=False)
    df["Investment_cost_EUR"] = df["Investment_cost"].copy()
    df.loc[chf_mask, "Investment_cost_EUR"] *= chf_to_eur

    wacc = df["WACC"]
    life = df["Lifetime"]
    df["annualization_factor"] = wacc * (1 + wacc) ** life / ((1 + wacc) ** life - 1)
    df["annualized_cost"] = df["Investment_cost_EUR"] * df["annualization_factor"]
    df["Size"] = df["Size"].fillna("")
    return df.dropna(subset=["Year", "Investment_cost"])


def _build_year_config(
    cost_data_dir: Path,
    technology: str = DEFAULT_COST_TECHNOLOGY,
    scenario: str = DEFAULT_COST_SCENARIO,
    size: str = DEFAULT_COST_SIZE,
    years: tuple = DEFAULT_COST_YEARS,
    ic_lookup: str = None,
) -> dict:
    df_inv, df_ann, df_fom, currency_conversion = _read_cost_data(cost_data_dir)

    df_inv = df_inv[
        (df_inv["Technology"] == technology) & (df_inv["Variant"] == scenario)
    ].copy()
    if df_inv.empty:
        raise ValueError(f"No cost data for technology={technology}, scenario={scenario}")

    df_costs = _calculate_annualized_costs(df_inv, df_ann, currency_conversion)
    df_fom = df_fom.copy()
    df_fom["percentage_per_annualizedCosts"] = df_fom["percentage_per_annualizedCosts"].fillna(0)
    df_fom["annualized_costs [EUR/kW/Year]"] = df_fom["annualized_costs [EUR/kW/Year]"].fillna(0)

    lookup_value = ic_lookup or technology
    year_config = {}

    for year in years:
        rows = df_costs[df_costs["Year"] == year]
        if size:
            rows = rows[rows["Size"] == size]
        if rows.empty:
            raise ValueError(f"No cost data for technology={technology}, year={year}, size='{size}'")

        row = rows.iloc[0]
        ann_cost_eur_mw = float(row["annualized_cost"] * 1000)
        raw_cost_eur_mw = float(row["Investment_cost_EUR"] * 1000)

        fom_row = df_fom[
            (df_fom["Technology"] == technology) & (df_fom["Year"] == year)
        ]
        if fom_row.empty:
            fom_cost = 0.0
        else:
            fom_r = fom_row.iloc[0]
            pct = float(fom_r["percentage_per_annualizedCosts"])
            ann_fom = float(fom_r["annualized_costs [EUR/kW/Year]"])
            if ann_fom > 0:
                fom_cost = ann_fom * 1000
            elif pct > 0:
                fom_cost = raw_cost_eur_mw * (pct / 100)
            else:
                fom_cost = 0.0

        year_config[year] = {
            "Fixed O&M Costs (Euro/MW/yr)":    fom_cost,
            "IC lookup":                        lookup_value,
            "Investment Cost (Euro/MWel/yr)":   ann_cost_eur_mw,
            "Lifetime (yr)":                    float(row["Lifetime"]),
        }

    return year_config


# =============================================================================
# Template helpers
# =============================================================================

def extract_template_values(
    df_gens_template: pd.DataFrame,
    year_config: dict,
    years: list,
) -> tuple:
    """Extract reusable column values from the generator template CSV/DataFrame."""
    if df_gens_template.empty:
        raise ValueError("gensTemplate is empty")

    template_row = df_gens_template.iloc[0]
    exclude_cols = {
        "GenNum", "name", "Gen_ID", "AfemNodeNum", "NodeCode", "NodeName",
        "NodeId", "Canton", "CantonCode", "start_year", "end_year (50yrNucl)",
        "P_gen_max in 2015 (MW)", "idProfile",
        "Fixed O&M Costs (Euro/MW/yr)", "Investment Cost (Euro/MWel/yr)", "IC lookup",
        "Lifetime (yr)",
    }
    template_values = {
        col: (template_row[col] if pd.notna(template_row.get(col)) else None)
        for col in df_gens_template.columns
        if col not in exclude_cols
    }

    return template_values, year_config, df_gens_template.columns.tolist()


def build_node_info_lookup(df_node_codes: pd.DataFrame) -> dict:
    """Build {NodeId: {AfemNodeNum, NodeCode, NodeName, ...}} from node-codes table."""
    key_cols = ["AfemNodeNum", "NodeCode", "NodeName", "NodeId", "Canton", "CantonCode"]
    lookup = {}
    for node_id, grp in df_node_codes.dropna(subset=["NodeId"]).groupby("NodeId"):
        sample = grp.iloc[0]
        lookup[node_id] = {col: sample[col] for col in key_cols}
    return lookup


# =============================================================================
# Profile generation
# =============================================================================

def generate_new_profiles_from_nc(
    ds: xr.Dataset,
    starting_id: int,
    year: int,
) -> tuple:
    """
    Generate one profile row per (node, bin) with P > 0 for a single year.

    Supports multi-year NCs (hourly_profile dims: node × year × time × bin)
    as well as legacy single-year NCs (dims: node × time × bin).

    Args:
        ds:          node_dict NetCDF dataset
        starting_id: first profile number to assign
        year:        Nexus-E scenario year to select (also stored in 'year' column)

    Returns:
        (df_profiles, next_starting_id)
    """
    if "P" not in ds or "hourly_profile" not in ds:
        raise ValueError("Dataset missing 'P' or 'hourly_profile'")

    nodes = ds["node"].values
    bins  = ds["bin"].values
    rows  = []
    profile_number = starting_id

    # Select the year slice from hourly_profile if the year dimension is present
    if "year" in ds["hourly_profile"].dims:
        hourly = ds["hourly_profile"].sel(year=year)   # → (node, time, bin)
    else:
        hourly = ds["hourly_profile"]                   # legacy: (node, time, bin)

    for node in nodes:
        for bin_idx in bins:
            bin_key = str(bin_idx)
            P       = float(ds["P"].sel(node=node, bin=bin_idx).values)
            profile = hourly.sel(node=node, bin=bin_idx).values

            if np.isnan(P) or P <= 0:
                continue
            if profile is None or np.all(np.isnan(profile)) or np.all(profile == 0):
                continue
            if len(profile) != 8760:
                raise ValueError(
                    f"Profile length {len(profile)} ≠ 8760 for node={node}, bin={bin_idx}, year={year}"
                )

            scaled  = profile * P
            # Name = Gen_ID format: type_cat{n}_{node_id}
            # This makes profiles.Name == gens.Gen_ID so both tables can be
            # sorted by (Name/Gen_ID, year/start_year) and numbered consistently.
            cat_num = int(bin_key.replace("cat", "")) if bin_key.startswith("cat") else bin_key
            name    = f"CH_RES_Wind_Cd1_cat{cat_num}_{node}"

            out = {
                "Profile Number": profile_number,   # placeholder; renumbered after sort
                "Name":           name,
                "Country":        "CH",
                "year":           year,
                "type":           "WindGen",
                "resolution":     1,
                "unit":           "MWh",
                "node":           node,
                "P":              P,
            }
            out.update({i + 1: v for i, v in enumerate(scaled)})
            out.update(
                {
                    "":        "",
                    "SUM":     np.nansum(scaled),
                    "MAX":     np.nanmax(scaled),
                    "MIN":     np.nanmin(scaled),
                    "AVG":     np.nanmean(scaled),
                    "Std Dev": np.nanstd(scaled),
                }
            )
            rows.append(out)
            profile_number += 1

    df = pd.DataFrame(rows)
    return df, starting_id + len(df)


# =============================================================================
# Generator rows generation
# =============================================================================

def generate_new_gens_rows(
    df_profiles: pd.DataFrame,
    node_info_lookup: dict,
    template_values: dict,
    year_config: dict,
    year_pairs_map: dict,   # {nexus_year: (start_year, end_year)}
) -> pd.DataFrame:
    """
    Create exactly one generator row per profile row (1:1 mapping).

    profiles.Name == gens.Gen_ID (same identifier).
    The year_pair for each gens row is looked up from the profile's year column.
    GenNum and idProfile are placeholders; the caller renumbers both after
    sorting profiles by (Name, year) and gens by (Gen_ID, start_year).

    Returns:
        df_gens
    """
    new_rows = []

    for _, row in df_profiles.iterrows():
        node_id = row["node"]
        year    = int(row["year"])

        if node_id not in node_info_lookup:
            logging.warning(f"Node {node_id} not in lookup — skipping gens row")
            continue
        if year not in year_pairs_map:
            logging.warning(f"Year {year} not in year_pairs_map — skipping gens row")
            continue

        start_year, end_year = year_pairs_map[year]
        year_cfg = year_config[start_year]

        gen_row = {
            "GenNum":                          row["Profile Number"],   # placeholder; renumbered after sort
            "name":                            row["Name"],
            "Gen_ID":                          row["Name"],             # Name IS the Gen_ID
            "AfemNodeNum":                     node_info_lookup[node_id]["AfemNodeNum"],
            "NodeCode":                        node_info_lookup[node_id]["NodeCode"],
            "NodeName":                        node_info_lookup[node_id]["NodeName"],
            "NodeId":                          node_id,
            "Canton":                          node_info_lookup[node_id]["Canton"],
            "CantonCode":                      node_info_lookup[node_id]["CantonCode"],
            "start_year":                      start_year,
            "end_year (50yrNucl)":             end_year,
            "P_gen_max in 2015 (MW)":          row["P"],
            "idProfile":                       row["Profile Number"],   # matched to sorted Profile Number
            "Fixed O&M Costs (Euro/MW/yr)":    year_cfg["Fixed O&M Costs (Euro/MW/yr)"],
            "IC lookup":                       year_cfg["IC lookup"],
            "Investment Cost (Euro/MWel/yr)":  year_cfg["Investment Cost (Euro/MWel/yr)"],
            "Lifetime (yr)":                   year_cfg["Lifetime (yr)"],
            **template_values,
        }
        new_rows.append(gen_row)

    return pd.DataFrame(new_rows)


# =============================================================================
# Year helpers
# =============================================================================

def _parse_year_from_nc_name(nc_stem: str) -> int:
    """
    Extract Nexus-E year from NC filename stem.
    Expected format: node_dict_{mask}_{rcp}_{nexus_year}
    Returns the last integer token.
    """
    parts = nc_stem.split("_")
    for part in reversed(parts):
        if part.isdigit():
            return int(part)
    raise ValueError(f"Cannot parse year from NC filename: {nc_stem}")


def _build_year_pairs(years: list, end_years: dict) -> list:
    pairs = []
    for year in sorted(set(years)):
        end = end_years.get(str(year), end_years.get(year, year + DEFAULT_END_YEAR_SPAN))
        pairs.append((int(year), int(end)))
    return pairs


# =============================================================================
# Single NC processing
# =============================================================================

def _process_single_nc(
    nc_path: Path,
    output_dir: str,
    node_info_lookup: dict,
    template_values: dict,
    year_config: dict,
    year_pairs_map: dict,   # {nexus_year: (start_year, end_year)}
    cols_order: list,
    output_format: str = "db-format",
) -> None:
    """Process one NC file → profiles.csv + gens.csv in a named sub-folder.

    Supports multi-year NCs (year dimension in the dataset) as well as legacy
    single-year NCs (year parsed from filename).
    """
    nc_stem = nc_path.stem.replace("node_dict_", "")
    nc_output_dir = os.path.join(output_dir, nc_stem)
    os.makedirs(nc_output_dir, exist_ok=True)

    logging.info(f"\n{'='*60}")
    logging.info(f"Processing: {nc_path.name}")
    logging.info(f"Output:     {nc_output_dir}")

    ds = xr.open_dataset(nc_path, decode_timedelta=False)

    # Read years from NC coordinate if present, otherwise fall back to filename
    if "year" in ds.dims:
        years_in_nc = sorted(int(y) for y in ds.coords["year"].values)
        logging.info(f"Years in NC: {years_in_nc}")
    else:
        years_in_nc = [_parse_year_from_nc_name(nc_path.stem)]
        logging.info(f"Year from filename: {years_in_nc[0]}")

    # Generate profiles for every year in the NC
    all_profile_dfs = []
    starting_id = 1
    for year in years_in_nc:
        if year not in year_config:
            logging.warning(f"Year {year} not in year_config — skipping")
            continue
        df_year, starting_id = generate_new_profiles_from_nc(ds, starting_id, year)
        if not df_year.empty:
            all_profile_dfs.append(df_year)
            logging.info(f"  year {year}: {len(df_year)} profile rows")

    ds.close()

    if not all_profile_dfs:
        logging.warning(f"No profiles generated for {nc_path.name}")
        return

    df_profiles = pd.concat(all_profile_dfs, ignore_index=True)

    # --- Sort profiles by (Name, year) and assign final Profile Numbers ---
    df_profiles = df_profiles.sort_values(["Name", "year"]).reset_index(drop=True)
    df_profiles["Profile Number"] = range(1, len(df_profiles) + 1)

    # --- Build gens: one row per profile, year_pair from row["year"] ---
    df_gens = generate_new_gens_rows(
        df_profiles,
        node_info_lookup,
        template_values,
        year_config,
        year_pairs_map,
    )

    # --- Sort gens by (Gen_ID, start_year) and assign final GenNums ---
    # Since Gen_ID == profiles.Name and start_year == profiles.year,
    # the sort order matches profiles exactly → idProfile values are already correct.
    if not df_gens.empty:
        df_gens = df_gens.sort_values(["Gen_ID", "start_year"]).reset_index(drop=True)
        df_gens["GenNum"] = range(1, len(df_gens) + 1)

    profiles_path = os.path.join(nc_output_dir, "profiles.csv")
    gens_path     = os.path.join(nc_output_dir, "gens.csv")

    df_profiles_out = _sanitize_df(df_profiles.drop(columns=["node", "P"], errors="ignore"))
    if output_format == "db-format":
        df_profiles_out = apply_db_format_profiles(df_profiles_out)
    df_profiles_out.to_csv(profiles_path, index=False, encoding="utf-8-sig", chunksize=100_000)
    logging.info(f"Saved profiles: {profiles_path}")

    if not df_gens.empty:
        if output_format == "db-format":
            gens_out = apply_db_format_gens(df_gens)
        else:
            gens_cols = [c for c in cols_order if c in df_gens.columns]
            if "Lifetime (yr)" in df_gens.columns and "Lifetime (yr)" not in gens_cols:
                gens_cols.append("Lifetime (yr)")
            gens_out = _sanitize_df(df_gens[gens_cols])
        gens_out.to_csv(gens_path, index=False, encoding="utf-8-sig")
    logging.info(f"Saved gens:     {gens_path}")


# =============================================================================
# Main
# =============================================================================

def main(overrides: dict = None) -> None:
    config_path = Path(__file__).parent / "modules_playlist" / "wind_node_nc_to_nexus_csv.toml"
    config = _load_config(config_path)
    if overrides:
        _deep_merge(config, overrides)
    _resolve_strgrid_paths(config)

    # --- NC folder ---
    paths_cfg = config.get("paths", {})
    node_nc_dir = paths_cfg.get("node_nc_dir")
    if not node_nc_dir:
        raise ValueError("Missing paths.node_nc_dir in TOML config")
    nc_files = sorted(Path(node_nc_dir).glob("node_dict_*.nc"))
    if not nc_files:
        raise ValueError(f"No node_dict_*.nc files found in: {node_nc_dir}")
    allowed_masks = config.get("processing", {}).get("placement_masks")
    combined_rcp_cf = config.get("processing", {}).get("combined_rcp_cf", False)
    if allowed_masks:
        nc_files = [
            f for f in nc_files
            if any(
                f.stem.startswith(f"node_dict_combined_{m}_") if combined_rcp_cf
                else f.stem.startswith(f"node_dict_{m}_")
                for m in allowed_masks
            )
        ]
        logging.info(f"placement_masks filter (combined={combined_rcp_cf}): {len(nc_files)} NC file(s) selected")
    else:
        logging.info(f"Found {len(nc_files)} NC files")

    # --- Output directory ---
    output_dir = paths_cfg.get("nexuse_csv_dir")
    if not output_dir:
        raise ValueError("Missing paths.nexuse_csv_dir in TOML config")
    os.makedirs(output_dir, exist_ok=True)

    # --- Templates ---
    template_file_gens  = paths_cfg.get("gensTemplate")
    template_file_nodes = paths_cfg.get("node_codes")
    if not template_file_gens or not Path(template_file_gens).exists():
        raise FileNotFoundError(f"gensTemplate not found: {template_file_gens}")
    if not template_file_nodes or not Path(template_file_nodes).exists():
        raise FileNotFoundError(f"node_codes not found: {template_file_nodes}")

    logging.info("Loading templates...")
    df_gens_template = pd.read_csv(template_file_gens, delimiter=";")
    df_node_codes    = pd.read_excel(template_file_nodes, sheet_name="Sheet1")
    node_info_lookup = build_node_info_lookup(df_node_codes)

    # --- Cost configuration ---
    costs_cfg = config.get("costs", {})
    cost_data_dir = Path(costs_cfg.get("data_dir", "cost_data"))
    cost_scenario = costs_cfg.get("cost_scenario", DEFAULT_COST_SCENARIO)
    cost_tech     = costs_cfg.get("technology", DEFAULT_COST_TECHNOLOGY)
    cost_size     = costs_cfg.get("size", DEFAULT_COST_SIZE)
    ic_lookup     = costs_cfg.get("ic_lookup", cost_tech)

    # Collect all unique years from NC files (year coordinate, or filename as fallback)
    years = []
    for nc_path in nc_files:
        try:
            ds_tmp = xr.open_dataset(nc_path, decode_timedelta=False)
            if "year" in ds_tmp.dims:
                years.extend(int(y) for y in ds_tmp.coords["year"].values)
            else:
                years.append(_parse_year_from_nc_name(nc_path.stem))
            ds_tmp.close()
        except Exception as e:
            logging.warning(f"Could not determine years from {nc_path.name}: {e}")
    years = sorted(set(years))
    logging.info(f"Nexus-E years to process: {years}")

    year_config = _build_year_config(
        cost_data_dir,
        technology=cost_tech,
        scenario=cost_scenario,
        size=cost_size,
        years=tuple(years),
        ic_lookup=ic_lookup,
    )

    output_format = config.get("processing", {}).get("output_format", "db-format")

    # --- End-year mapping ---
    end_years_cfg = config.get("end_years", {})
    year_pairs_list = _build_year_pairs(years, end_years_cfg)
    year_pairs_map  = {start: (start, end) for start, end in year_pairs_list}
    logging.info(f"Year ranges: {year_pairs_list}")

    # --- Template values + column order ---
    template_values, year_config, cols_order = extract_template_values(
        df_gens_template, year_config, years
    )

    # --- Process each NC file ---
    n_ok = 0
    failed_files = []
    for i, nc_path in enumerate(nc_files, 1):
        logging.info(f"\n[{i}/{len(nc_files)}]")
        try:
            _process_single_nc(
                nc_path,
                output_dir,
                node_info_lookup,
                template_values,
                year_config,
                year_pairs_map,
                cols_order,
                output_format=output_format,
            )
            n_ok += 1
        except Exception as e:
            logging.error(f"FAILED: {nc_path.name}: {type(e).__name__}: {e}")
            failed_files.append(nc_path.name)

    if failed_files:
        raise RuntimeError(
            f"{len(failed_files)} of {len(nc_files)} NC file(s) failed:\n"
            + "\n".join(f"  - {f}" for f in failed_files)
        )
    logging.info(f"Done. {n_ok}/{len(nc_files)} NC files processed successfully.")


if __name__ == "__main__":
    main()
