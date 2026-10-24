"""
Module: export_nexuse_files_climate
Author: Jara Spaete
Created: 2026-03-12

Description:
Exports node-level NetCDF files to Nexus-E profiles.csv and gens.csv.

Follows the same structure as wind_node_nc_to_nexuse.py in s2z_BIO2NexusE.

For each node_profiles_*.nc file of the configured strgrid:
- Years are read from the year coordinate (one file holds all Nexus-E years).
- hourly_profile (dims: node × year × time × bin) is scaled by installed capacity P
  to produce 8760-hour MWh profiles.
- Generator metadata rows are created from the node-info lookup and cost tables.
- Outputs are written to output_dir/{nc_stem}/profiles.csv + gens.csv.

Cost data (investment + FOM) is read from CSV files in costs.data_dir
and annualized using WACC and lifetime parameters (same as BIO2NexusE).

Configuration: passed in by run_pipeline.py (modules_playlist/run_pipeline.toml)
"""

import logging
import os
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from climate_to_nexus.column_map import apply_db_format_gens, apply_db_format_profiles
from climate_to_nexus.config import PipelineConfig
from climate_to_nexus.constants import GENERATOR_NAME, HOURS_PER_YEAR, NODE_NC_PREFIX
from climate_to_nexus.node_aggregation import get_node_nc_files



# =============================================================================
# Cost data selection
# =============================================================================

# Rows of the nexus-e cost tables used for onshore wind; size "" = the rows without a size class.
COST_TECHNOLOGY = "WindOn"
COST_SIZE       = ""
DEFAULT_END_YEAR_SPAN   = 9


# =============================================================================
# Cost helpers  (identical to s2z_BIO2NexusE wind_node_nc_to_nexuse.py)
# =============================================================================

@dataclass(frozen=True)
class CostTables:
    """The nexus-e cost tables of one cost data folder."""

    investment: pd.DataFrame        # investment_costs.csv
    annualization: pd.DataFrame     # annualization_parameters.csv (WACC, lifetime)
    fixed_om: pd.DataFrame          # FOM_costs.csv
    currency_conversion: dict[tuple[str, str], float]   # (from, to) -> factor


def _read_cost_data(cost_data_dir: Path) -> CostTables:
    """Read the four cost tables of the nexus-e cost data folder."""
    df_conv = pd.read_csv(cost_data_dir / "currency_conversion.csv")
    return CostTables(
        investment=pd.read_csv(cost_data_dir / "investment_costs.csv"),
        annualization=pd.read_csv(cost_data_dir / "annualization_parameters.csv"),
        fixed_om=pd.read_csv(cost_data_dir / "FOM_costs.csv"),
        currency_conversion={(r["From"], r["To"]): r["ConversionFactor"] for _, r in df_conv.iterrows()},
    )


def _calculate_annualized_costs(df_inv: pd.DataFrame, df_ann: pd.DataFrame,
                                currency_conversion: dict[tuple[str, str], float]) -> pd.DataFrame:
    """Return the investment cost rows with the cost in EUR and the annualised cost (EUR/kW/yr).

    The annuity factor is WACC (1 + WACC)^lifetime / ((1 + WACC)^lifetime - 1).
    """
    df = df_inv.merge(df_ann, on="Technology", how="left")

    missing = df["WACC"].isna() | df["Lifetime"].isna()
    if missing.any():
        raise ValueError(f"No WACC or lifetime in annualization_parameters.csv for: "
                         f"{sorted(df.loc[missing, 'Technology'].unique())}")
    not_per_kw = ~df["Unit"].str.contains("/kW", na=False)
    if not_per_kw.any():
        raise ValueError(f"Investment costs must be per kW, got units {sorted(df.loc[not_per_kw, 'Unit'].unique())}")

    chf_mask = df["Unit"].str.contains("CHF", na=False)
    if chf_mask.any() and ("CHF", "EUR") not in currency_conversion:
        raise ValueError("currency_conversion.csv has no CHF -> EUR factor")
    chf_to_eur = currency_conversion.get(("CHF", "EUR"))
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
    nexus_years: tuple[int, ...],
    scenario: str,
    technology: str = COST_TECHNOLOGY,
    size: str = COST_SIZE,
    ic_lookup: str | None = None,
) -> dict[int, dict[str, float | str]]:
    """Return per Nexus-E year the gens.csv cost columns: FOM and annualised investment (EUR/MW/yr), lifetime."""
    cost_tables = _read_cost_data(cost_data_dir)
    df_inv, df_ann, df_fom = cost_tables.investment, cost_tables.annualization, cost_tables.fixed_om
    currency_conversion = cost_tables.currency_conversion

    df_inv = df_inv[
        (df_inv["Technology"] == technology) & (df_inv["Variant"] == scenario)
    ].copy()
    if df_inv.empty:
        raise ValueError(f"No cost data for technology={technology}, scenario={scenario}")

    df_costs = _calculate_annualized_costs(df_inv, df_ann, currency_conversion)
    lookup_value = ic_lookup or technology
    year_config = {}

    for nexus_year in nexus_years:
        rows = df_costs[df_costs["Year"] == nexus_year]
        if size:
            rows = rows[rows["Size"] == size]
        if rows.empty:
            raise ValueError(f"No cost data for technology={technology}, year={nexus_year}, size='{size}'")
        if rows["Investment_cost"].nunique() > 1:
            raise ValueError(f"Several different investment costs for technology={technology}, year={nexus_year}, "
                             f"size='{size}': {sorted(rows['Investment_cost'].unique())}")

        row = rows.iloc[0]
        ann_cost_eur_mw = float(row["annualized_cost"] * 1000)
        raw_cost_eur_mw = float(row["Investment_cost_EUR"] * 1000)

        fom_row = df_fom[
            (df_fom["Technology"] == technology) & (df_fom["Year"] == nexus_year)
        ]
        if fom_row.empty:
            raise ValueError(f"No fixed O&M costs in FOM_costs.csv for technology={technology}, year={nexus_year}")
        fom_r = fom_row.iloc[0]
        pct = fom_r["percentage_per_investmentCost"]
        ann_fom = fom_r["annualized_costs [EUR/kW/Year]"]
        if pd.notna(ann_fom) == pd.notna(pct):
            raise ValueError(f"FOM_costs.csv must give either an absolute cost or a percentage for "
                             f"technology={technology}, year={nexus_year}, got {ann_fom} and {pct}")
        if pd.notna(ann_fom):
            fom_cost = float(ann_fom) * 1000                    # EUR/kW/yr -> EUR/MW/yr
        else:
            fom_cost = raw_cost_eur_mw * (float(pct) / 100)     # % of the investment cost per year

        year_config[nexus_year] = {
            "Fixed O&M Costs (Euro/MW/yr)":    fom_cost,
            "IC lookup":                        lookup_value,
            "Investment Cost (Euro/MWel/yr)":   ann_cost_eur_mw,
            "Lifetime (yr)":                    float(row["Lifetime"]),
        }

    return year_config


# =============================================================================
# Template helpers
# =============================================================================

def extract_template_values(df_gens_template: pd.DataFrame) -> dict:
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

    return template_values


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
    nexus_year: int,
) -> tuple:
    """
    Generate one profile row per (node, bin) with P > 0 for one Nexus-E year.

    hourly_profile has the dims node × year × time × bin.

    Args:
        ds:          node profiles NetCDF (Stage 4)
        starting_id: first profile number to assign
        nexus_year:  Nexus-E year to select (also stored in the 'year' column)

    Returns:
        (df_profiles, next_starting_id)
    """
    if "P" not in ds or "hourly_profile" not in ds:
        raise ValueError("Dataset missing 'P' or 'hourly_profile'")

    nodes = ds["node"].values
    bins  = ds["bin"].values
    rows  = []
    profile_number = starting_id

    hourly = ds["hourly_profile"].sel(year=nexus_year)   # → (node, time, bin)

    for node in nodes:
        for bin_idx in bins:
            bin_key = str(bin_idx)
            P       = float(ds["P"].sel(node=node, bin=bin_idx).values)
            profile = hourly.sel(node=node, bin=bin_idx).values

            if np.isnan(P) or P <= 0:
                continue   # no turbines in this (node, bin)
            if np.isnan(profile).any() or np.all(profile == 0):
                raise ValueError(
                    f"Profile of node={node}, bin={bin_idx}, year={nexus_year} with {P} MW "
                    f"is missing values or zero in every hour"
                )
            if len(profile) != HOURS_PER_YEAR:
                raise ValueError(
                    f"Profile length {len(profile)} != {HOURS_PER_YEAR} for node={node}, bin={bin_idx}, year={nexus_year}"
                )

            scaled  = profile * P
            # Name = Gen_ID format: type_cat{n}_{node_id}
            # This makes profiles.Name == gens.Gen_ID so both tables can be
            # sorted by (Name/Gen_ID, year/start_year) and numbered consistently.
            cat_num = int(bin_key.replace("cat", "")) if bin_key.startswith("cat") else bin_key
            name    = GENERATOR_NAME.format(cf_bin_number=cat_num, node_id=node)

            out = {
                "Profile Number": profile_number,   # placeholder; renumbered after sort
                "Name":           name,
                "Country":        "CH",
                "year":           nexus_year,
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
        nexus_year    = int(row["year"])

        if node_id not in node_info_lookup:
            raise ValueError(f"Node {node_id} is not in the nodeCodes file")
        if nexus_year not in year_pairs_map:
            raise ValueError(f"Year {nexus_year} has no start/end year pair")

        start_year, end_year = year_pairs_map[nexus_year]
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

def _build_year_pairs(nexus_years: list[int], end_years: dict[str | int, int]) -> list[tuple[int, int]]:
    """Return (start year, end year) per Nexus-E year; the end year defaults to start + DEFAULT_END_YEAR_SPAN."""
    pairs = []
    for nexus_year in sorted(set(nexus_years)):
        end = end_years.get(str(nexus_year), end_years.get(nexus_year, nexus_year + DEFAULT_END_YEAR_SPAN))
        pairs.append((int(nexus_year), int(end)))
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
) -> None:
    """Process one multi-year NC file → profiles.csv + gens.csv in a named sub-folder."""
    nc_stem = nc_path.stem.replace(NODE_NC_PREFIX, "")
    nc_output_dir = os.path.join(output_dir, nc_stem)
    os.makedirs(nc_output_dir, exist_ok=True)

    logging.info(f"\n{'='*60}")
    logging.info(f"Processing: {nc_path.name}")
    logging.info(f"Output:     {nc_output_dir}")

    ds = xr.open_dataset(nc_path, decode_timedelta=False)

    nexus_years_in_nc = sorted(int(y) for y in ds.coords["year"].values)
    logging.info(f"Years in NC: {nexus_years_in_nc}")

    # Generate profiles for every year in the NC
    all_profile_dfs = []
    starting_id = 1
    for nexus_year in nexus_years_in_nc:
        df_year, starting_id = generate_new_profiles_from_nc(ds, starting_id, nexus_year)
        if not df_year.empty:
            all_profile_dfs.append(df_year)
            logging.info(f"  Nexus-E year {nexus_year}: {len(df_year)} profile rows")

    ds.close()

    if not all_profile_dfs:
        raise ValueError(f"No profiles with capacity in {nc_path.name}")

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
    df_gens = df_gens.sort_values(["Gen_ID", "start_year"]).reset_index(drop=True)
    df_gens["GenNum"] = range(1, len(df_gens) + 1)

    profiles_path = os.path.join(nc_output_dir, "profiles.csv")
    gens_path     = os.path.join(nc_output_dir, "gens.csv")

    df_profiles_out = apply_db_format_profiles(df_profiles.drop(columns=["node", "P"], errors="ignore"))
    df_profiles_out.to_csv(profiles_path, index=False, encoding="utf-8-sig", chunksize=100_000)
    logging.info(f"Saved profiles: {profiles_path}")

    gens_out = apply_db_format_gens(df_gens)
    gens_out.to_csv(gens_path, index=False, encoding="utf-8-sig")
    logging.info(f"Saved gens:     {gens_path}")


# =============================================================================
# Main
# =============================================================================

def main(config: PipelineConfig) -> None:
    """Write profiles.csv and gens.csv for every node NetCDF of the configured strgrid."""
    # --- NC folder ---
    node_nc_dir = config.node_nc_output_dir
    nc_files = get_node_nc_files(config)
    if not nc_files:
        raise ValueError(f"No {NODE_NC_PREFIX}*.nc files (of placement_masks) found in: {node_nc_dir}")
    logging.info(f"Found {len(nc_files)} NC files")

    # --- Output directory ---
    output_dir = config.nexuse_csv_output_dir
    os.makedirs(output_dir, exist_ok=True)

    # --- Templates ---
    template_file_gens  = config.paths.gens_template
    template_file_nodes = config.node_codes_file
    if not template_file_gens.exists():
        raise FileNotFoundError(f"gens_template not found: {template_file_gens}")
    if not template_file_nodes.exists():
        raise FileNotFoundError(
            f"nodeCodes file not found for strgrid='{config.processing.strgrid}': {template_file_nodes}"
        )

    logging.info("Loading templates...")
    df_gens_template = pd.read_csv(template_file_gens, delimiter=";")
    df_node_codes    = pd.read_excel(template_file_nodes, sheet_name="Sheet1")
    node_info_lookup = build_node_info_lookup(df_node_codes)

    # Collect all unique years from the year coordinate of the NC files
    nexus_years = []
    for nc_path in nc_files:
        with xr.open_dataset(nc_path, decode_timedelta=False) as ds_tmp:
            nexus_years.extend(int(y) for y in ds_tmp.coords["year"].values)
    nexus_years = sorted(set(nexus_years))
    logging.info(f"Nexus-E years to process: {nexus_years}")

    year_config = _build_year_config(
        config.costs.data_dir,
        nexus_years=tuple(nexus_years),
        scenario=config.costs.cost_scenario,
    )

    # --- End-year mapping ---
    year_pairs_list = _build_year_pairs(nexus_years, {})
    year_pairs_map  = {start: (start, end) for start, end in year_pairs_list}
    logging.info(f"Year ranges: {year_pairs_list}")

    # --- Template values ---
    template_values = extract_template_values(df_gens_template)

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
