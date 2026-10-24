"""
Column name mapping and db-format transformation for gens.csv and profiles.csv.

Copied from nexus-e-framework/nexus_e/core_modules/upload_res_data/column_map.py
and rename_csv_columns.py. Update here if the DB schema changes.

Only columns that differ from their DB column name appear in GENS_RENAME /
PROFILES_RENAME. Columns already correctly named (e.g. 'idProfile', 'HedgeRatio')
are omitted from the rename dicts.

Pmin is NOT in GENS_RENAME — it is handled separately by _resolve_pmin because
the source column name varies ('Pmin (MW)' vs 'Pmin_database (MW)').
"""

import unicodedata

import pandas as pd

# ---------------------------------------------------------------------------
# Rename mappings  (historic upload column names -> DB column names)
# ---------------------------------------------------------------------------

GENS_RENAME: dict[str, str] = {
    # Gendata columns
    "Gen_ID":                                           "GenName",
    "UnitType":                                         "GenType",
    "SubType":                                          "Technology",
    "UnitType_2":                                       "UnitType",
    "NodeCode":                                         "SwissgridNodeCode",
    "NodeId":                                           "BusName",
    "Candidate Unit":                                   "CandidateUnit",
    "start_year":                                       "StartYr",
    "end_year (50yrNucl)":                              "EndYr",
    "P_gen_max in 2015 (MW)":                           "Pmax",
    "Emax Jared":                                       "Emax",
    "Emin":                                             "Emin",
    "E_ini (fraction)":                                 "E_ini",
    "Qmax":                                             "Qmax",
    "Qmin":                                             "Qmin",
    "eta_dis (fraction)":                               "eta_dis",
    "eta_ch (fraction)":                                "eta_ch",
    "Ramp Rate Up (MW/hr)":                             "RU",
    "Ramp Rate Down (MW/hr)":                           "RD",
    "Ramp Rate Up StartUp (MW/hr)":                     "RU_start",
    "Ramp Rate Down ShutDown (MW/hr)":                  "RD_shutd",
    "Min Up Time (hr)":                                 "UT",
    "Min Down Time (hr)":                               "DT",
    "Initial Pgen at T0 (MW)":                          "Pini",
    "Initial Up/Down Time at T0 (hr)":                  "Tini",
    "Lifetime (yr)":                                    "Lifetime",
    # GenConfiguration columns
    "Status":                                           "status",
    "non Fuel VOM (Euro/MWh)":                          "VOM_Cost",
    "Fixed O&M Costs (Euro/MW/yr)":                     "FOM_Cost",
    "Investment Cost (Euro/MWel/yr)":                   "InvCost",
    "Investment Cost for Energy (Euro/MWh-el/yr)":      "InvCost_E",
    "Investment Cost for Charging (Euro/MWe/yr)":       "InvCost_Charge",
    "StartUp Cost (Euro/MW/start)":                     "StartCost",
    "2018 Total Variable Cost (Euro/MWh-el)":           "TotVarCost",
    "Fuel Type":                                        "FuelType",
    "CO2 Price Indicator":                              "CO2Type",
    "Efficiency/HeatRate (MWh elec / MWh heat)":        "GenEffic",
    "CO2 Emission Rate (ton CO2 / MWh elec)":           "CO2Rate",
    "Mean Error Forecast 24h":                          "meanErrorForecast24h",
    "Sigma Error Forecast 24 hr":                       "sigmaErrorForecast24h",
}

PROFILES_RENAME: dict[str, str] = {
    "Profile Number": "idProfile",
    "Name":           "name",
}

# Ordered list of DB gens columns; determines CSV column order after rename.
# 'Pmin' is always present after _resolve_pmin resolves it.
UPLOADED_GENS_COLS: list[str] = [
    "GenNum", "GenName", "GenType", "Technology", "UnitType",
    "AfemNodeNum", "SwissgridNodeCode", "BusName", "Country", "Canton", "CantonCode",
    "StartYr", "EndYr", "CandidateUnit", "status", "idProfile",
    "Pmax", "Pmin", "Emax", "Emin", "E_ini", "eta_dis", "eta_ch",
    "RU", "RD", "RU_start", "RD_shutd", "UT", "DT", "Pini", "Tini", "Qmax", "Qmin",
    "VOM_Cost", "FOM_Cost", "InvCost", "InvCost_E", "InvCost_Charge",
    "StartCost", "TotVarCost", "Lifetime",
    "meanErrorForecast24h", "sigmaErrorForecast24h", "HedgeRatio",
    "FuelType", "CO2Type", "GenEffic", "CO2Rate",
]

# Dropped unconditionally — legacy or intermediate columns superseded by DB column names.
ALWAYS_DROP_GENS_COLS: list[str] = [
    "Indicator Generator in both 2025 & 2017",
    "Indicator Generator is REMOVED sometime after 2017",
    "Indicator Generator is ADDED sometime after 2017",
    "2015 AFEM VarCost at Pmax (Euro/MWh)",
    "2020 AFEM VarCost at Pmax (Euro/MWh)",
    "Want Fuel Cost (Euro/MWhe)",
    "2018 Fuel Price (Euro/MWh ht)",
    "2020 Fuel Price (Euro/MWh ht)",
    "2030 Fuel Price (Euro/MWh ht)",
    "2040 Fuel Price (Euro/MWh ht)",
    "2050 Fuel Price (Euro/MWh ht)",
    "2015 CO2 price (Euro/tonne)",
    "2020 CO2 price (Euro/tonne)",
    "2030 CO2 price (Euro/tonne)",
    "2040 CO2 price (Euro/tonne)",
    "2050 CO2 price (Euro/tonne)",
    "2018 Fuel Cost (Euro/MWh el)",
    "2020 Fuel Cost (Euro/MWh el)",
    "2030 Fuel Cost (Euro/MWh el)",
    "2040 Fuel Cost (Euro/MWh el)",
    "2050 Fuel Cost (Euro/MWh el)",
    "2018 CO2 cost (Euro/MWh el)",
    "2020 CO2 cost (Euro/MWh el)",
    "2030 CO2 cost (Euro/MWh el)",
    "2040 CO2 cost (Euro/MWh el)",
    "2050 CO2 cost (Euro/MWh el)",
    "2020 Total Variable Cost (Euro/MWh-el)",
    "2030 Total Variable Cost (Euro/MWh-el)",
    "2040 Total Variable Cost (Euro/MWh-el)",
    "2050 Total Variable Cost (Euro/MWh-el)",
    "2018 HedgeRatio",
    "2020 HedgeRatio",
    "2030 HedgeRatio",
    "2040 HedgeRatio",
    "2050 HedgeRatio",
    "CO2 Capture Rate (ton CO2 / MWh elec)",
    "VOM lookup",
    "IC lookup",
    "NodeName",
]

# ---------------------------------------------------------------------------
# String sanitization
# ---------------------------------------------------------------------------

_GERMAN_TRANSLITERATION = {
    "ä": "ae", "ö": "oe", "ü": "ue", "ß": "ss",
    "Ä": "Ae", "Ö": "Oe", "Ü": "Ue",
}


def _strip_special_chars(value: object) -> object:
    """Return a text with umlauts written out (ä -> ae), accents removed and other non-ASCII dropped; other values unchanged."""
    if not isinstance(value, str):
        return value
    for char, repl in _GERMAN_TRANSLITERATION.items():
        value = value.replace(char, repl)
    value = unicodedata.normalize("NFKD", value)
    value = "".join(c for c in value if not unicodedata.combining(c))
    return value.encode("ascii", errors="ignore").decode("ascii")


def _sanitize_special_chars(df: pd.DataFrame) -> pd.DataFrame:
    """Return a copy with _strip_special_chars applied to every text column."""
    df = df.copy()
    for col in df.select_dtypes(include="object").columns:
        df[col] = df[col].map(_strip_special_chars)
    return df


# ---------------------------------------------------------------------------
# Pmin resolution
# ---------------------------------------------------------------------------

def _resolve_pmin(df: pd.DataFrame) -> pd.DataFrame:
    """Resolve which Pmin source column becomes 'Pmin'.

    - If 'Pmin' is already present and neither raw candidate is → return as-is.
    - If neither candidate nor 'Pmin' is present → raise ValueError.
    - If both candidates have non-zero data → raise ValueError (ambiguous).
    - Otherwise → the one with non-zero data wins; defaults to 'Pmin (MW)' if neither has data.
    """
    candidates = [c for c in ("Pmin (MW)", "Pmin_database (MW)") if c in df.columns]
    if not candidates:
        if "Pmin" in df.columns:
            return df
        raise ValueError(
            "Neither 'Pmin (MW)' nor 'Pmin_database (MW)' found - cannot resolve 'Pmin'. "
            "Add a Pmin column to the gens template."
        )

    def _has_data(col: str) -> bool:
        """Return True if the column has at least one value that is neither missing nor 0."""
        return bool(((df[col].notna()) & (df[col] != 0)).any())

    with_data = [c for c in candidates if _has_data(c)]
    if len(with_data) > 1:
        raise ValueError(
            f"Multiple Pmin source columns contain non-zero data ({with_data}) - "
            "keep only one of them in the gens template."
        )

    pmin_col = with_data[0] if with_data else (
        "Pmin (MW)" if "Pmin (MW)" in candidates else candidates[0]
    )
    df = df.copy()
    df[pmin_col] = df[pmin_col].fillna(0)
    df = df.rename(columns={pmin_col: "Pmin"})
    for leftover in candidates:
        if leftover != pmin_col and leftover in df.columns:
            df = df.drop(columns=[leftover])
    return df


# ---------------------------------------------------------------------------
# Public transformation functions
# ---------------------------------------------------------------------------

def apply_db_format_gens(df: pd.DataFrame) -> pd.DataFrame:
    """Transform a gens DataFrame from historic-upload-format to db-format.

    Steps: column rename -> Pmin resolution -> drop legacy columns ->
    string sanitization -> reorder (UPLOADED_GENS_COLS first, extras-with-data
    after) -> insert separator between the two groups when extras exist ->
    drop empty columns.

    Returns a new DataFrame ready for direct upload to Nexus-e.
    """
    uploaded_set = set(UPLOADED_GENS_COLS)

    df = df.rename(columns=GENS_RENAME)
    df = _resolve_pmin(df)

    # Drop redundant 'name' if it is a copy of GenName
    if "name" in df.columns and "GenName" in df.columns and df["name"].equals(df["GenName"]):
        df = df.drop(columns=["name"])

    df = df.drop(columns=[c for c in ALWAYS_DROP_GENS_COLS if c in df.columns])
    df = _sanitize_special_chars(df)

    uploaded_present = [c for c in UPLOADED_GENS_COLS if c in df.columns]
    non_uploaded = [c for c in df.columns if c not in uploaded_set]
    extras_with_data = [c for c in non_uploaded if df[c].notna().any()]

    df = df[uploaded_present + extras_with_data].copy()

    if uploaded_present and extras_with_data:
        sep_pos = len(uploaded_present)
        df.insert(sep_pos, "", pd.NA)
        df.insert(sep_pos + 1, "cols right not uploaded ->", pd.NA)

    return df


def apply_db_format_profiles(df: pd.DataFrame) -> pd.DataFrame:
    """Transform a profiles DataFrame from historic-upload-format to db-format.

    Applies column rename (Profile Number -> idProfile, Name -> name) and
    string sanitization. Column order and row count are preserved.
    """
    df = df.rename(columns=PROFILES_RENAME)
    df = _sanitize_special_chars(df)
    return df
