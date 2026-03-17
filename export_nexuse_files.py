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
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib


logging.basicConfig(
    level=logging.INFO, format="%(asctime)s — %(levelname)s — %(message)s"
)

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
    if not config_path.exists():
        raise FileNotFoundError(f"Config not found: {config_path}")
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
    }
    template_values = {
        col: (template_row[col] if pd.notna(template_row.get(col)) else None)
        for col in df_gens_template.columns
        if col not in exclude_cols
    }

    reusable_ids: list = []
    return reusable_ids, 0, template_values, year_config, df_gens_template.columns.tolist()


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
    Generate one profile row per (node, bin) with P > 0.

    Args:
        ds:          node_dict NetCDF dataset
        starting_id: first profile number to assign
        year:        Nexus-E scenario year (stored in the 'year' column)

    Returns:
        (df_profiles, next_starting_id)
    """
    if "P" not in ds or "hourly_profile" not in ds:
        raise ValueError("Dataset missing 'P' or 'hourly_profile'")

    nodes = ds["node"].values
    bins  = ds["bin"].values
    rows  = []
    profile_number = starting_id
    bin_counts = {int(b): 1 for b in bins}

    for node in nodes:
        for bin_idx in bins:
            P       = float(ds["P"].sel(node=node, bin=bin_idx).values)
            profile = ds["hourly_profile"].sel(node=node, bin=bin_idx).values

            if np.isnan(P) or P <= 0:
                continue
            if profile is None or np.all(np.isnan(profile)) or np.all(profile == 0):
                continue
            if len(profile) != 8760:
                raise ValueError(
                    f"Profile length {len(profile)} ≠ 8760 for node={node}, bin={bin_idx}"
                )

            scaled = profile * P
            cat    = int(bin_idx) + 1
            suffix = str(bin_counts[int(bin_idx)])
            name   = f"CH_RES_Wind_Cd1_cat{cat}_{suffix}"

            out = {
                "Profile Number": profile_number,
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
            bin_counts[int(bin_idx)] += 1
            profile_number += 1

    df = pd.DataFrame(rows)
    if not df.empty:
        df = df.sort_values("Profile Number").reset_index(drop=True)

    return df, starting_id + len(df)


# =============================================================================
# Generator rows generation
# =============================================================================

def generate_new_gens_rows(
    df_profiles: pd.DataFrame,
    node_info_lookup: dict,
    template_values: dict,
    reusable_ids: list,
    starting_gen_num: int,
    year_config: dict,
    year_pairs: list,
) -> tuple:
    """
    Create one generator row per (profile, start_year/end_year pair).

    Args:
        year_pairs: list of (start_year, end_year) tuples

    Returns:
        (df_gens, next_starting_gen_num)
    """
    new_rows   = []
    id_iter    = iter(reusable_ids)
    current_id = starting_gen_num + 1

    for _, row in df_profiles.iterrows():
        node_id = row["node"]
        if node_id not in node_info_lookup:
            logging.warning(f"Node {node_id} not in lookup — skipping gens row")
            continue

        base_name = row["Name"].rsplit("_", 1)[0]

        for start_year, end_year in year_pairs:
            try:
                gen_num = next(id_iter)
            except StopIteration:
                gen_num = current_id
                current_id += 1

            year_cfg = year_config[start_year]
            gen_row = {
                "GenNum":                          gen_num,
                "name":                            row["Name"],
                "Gen_ID":                          f"{base_name}_{node_id}",
                "AfemNodeNum":                     node_info_lookup[node_id]["AfemNodeNum"],
                "NodeCode":                        node_info_lookup[node_id]["NodeCode"],
                "NodeName":                        node_info_lookup[node_id]["NodeName"],
                "NodeId":                          node_id,
                "Canton":                          node_info_lookup[node_id]["Canton"],
                "CantonCode":                      node_info_lookup[node_id]["CantonCode"],
                "start_year":                      start_year,
                "end_year (50yrNucl)":             end_year,
                "P_gen_max in 2015 (MW)":          row["P"],
                "idProfile":                       row["Profile Number"],
                "Fixed O&M Costs (Euro/MW/yr)":    year_cfg["Fixed O&M Costs (Euro/MW/yr)"],
                "IC lookup":                       year_cfg["IC lookup"],
                "Investment Cost (Euro/MWel/yr)":  year_cfg["Investment Cost (Euro/MWel/yr)"],
                **template_values,
            }
            new_rows.append(gen_row)

    return pd.DataFrame(new_rows), current_id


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
    reusable_ids: list,
    year_config: dict,
    year_pairs_map: dict,   # {nexus_year: (start_year, end_year)}
    cols_order: list,
) -> None:
    """Process one NC file → profiles.csv + gens.csv in a named sub-folder."""
    nc_stem = nc_path.stem.replace("node_dict_", "")
    nc_output_dir = os.path.join(output_dir, nc_stem)
    os.makedirs(nc_output_dir, exist_ok=True)

    logging.info(f"\n{'='*60}")
    logging.info(f"Processing: {nc_path.name}")
    logging.info(f"Output:     {nc_output_dir}")

    year = _parse_year_from_nc_name(nc_path.stem)
    logging.info(f"Nexus-E year: {year}")

    if year not in year_config:
        logging.error(f"Year {year} not in year_config — skipping {nc_path.name}")
        return

    ds = xr.open_dataset(nc_path)
    df_profiles, _ = generate_new_profiles_from_nc(ds, starting_id=1, year=year)
    ds.close()

    if df_profiles.empty:
        logging.warning(f"No profiles generated for {nc_path.name}")
        return

    # Year pairs for gens: only the pair for this year
    year_pairs = [year_pairs_map[year]] if year in year_pairs_map else []

    df_gens, _ = generate_new_gens_rows(
        df_profiles,
        node_info_lookup,
        template_values,
        sorted(reusable_ids),
        0,
        year_config,
        year_pairs,
    )

    profiles_path = os.path.join(nc_output_dir, "profiles.csv")
    gens_path     = os.path.join(nc_output_dir, "gens.csv")

    df_profiles.drop(columns=["node", "P"], errors="ignore").to_csv(
        profiles_path, index=False, chunksize=100_000
    )
    logging.info(f"Saved profiles: {profiles_path}")

    if not df_gens.empty:
        # Only keep columns that exist in cols_order
        gens_cols = [c for c in cols_order if c in df_gens.columns]
        df_gens[gens_cols].to_csv(gens_path, index=False)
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
    nc_folder = paths_cfg.get("nc_folder")
    if not nc_folder:
        raise ValueError("Missing paths.nc_folder in TOML config")
    nc_files = sorted(Path(nc_folder).glob("node_dict_*.nc"))
    if not nc_files:
        raise ValueError(f"No node_dict_*.nc files found in: {nc_folder}")
    allowed_masks = config.get("processing", {}).get("placement_masks")
    if allowed_masks:
        nc_files = [
            f for f in nc_files
            if any(f.stem.startswith(f"node_dict_{m}_") for m in allowed_masks)
        ]
        logging.info(f"placement_masks filter: {len(nc_files)} NC file(s) selected")
    else:
        logging.info(f"Found {len(nc_files)} NC files")

    # --- Output directory ---
    output_dir = paths_cfg.get("output_dir")
    if not output_dir:
        raise ValueError("Missing paths.output_dir in TOML config")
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

    # Collect all unique years from NC filenames
    years = []
    for nc_path in nc_files:
        try:
            years.append(_parse_year_from_nc_name(nc_path.stem))
        except ValueError as e:
            logging.warning(e)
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

    # --- End-year mapping ---
    end_years_cfg = config.get("end_years", {})
    year_pairs_list = _build_year_pairs(years, end_years_cfg)
    year_pairs_map  = {start: (start, end) for start, end in year_pairs_list}
    logging.info(f"Year ranges: {year_pairs_list}")

    # --- Template values + column order ---
    reusable_ids, _, template_values, year_config, cols_order = extract_template_values(
        df_gens_template, year_config, years
    )

    # --- Process each NC file ---
    for i, nc_path in enumerate(nc_files, 1):
        logging.info(f"\n[{i}/{len(nc_files)}]")
        try:
            _process_single_nc(
                nc_path,
                output_dir,
                node_info_lookup,
                template_values,
                reusable_ids,
                year_config,
                year_pairs_map,
                cols_order,
            )
        except Exception as e:
            logging.error(f"Error processing {nc_path.name}: {e}")
            continue

    logging.info(f"\nDone. Processed {len(nc_files)} NC files.")


if __name__ == "__main__":
    main()
