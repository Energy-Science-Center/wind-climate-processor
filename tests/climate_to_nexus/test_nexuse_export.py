from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from climate_to_nexus.nexuse_export import (
    _build_year_config,
    _build_year_pairs,
    _calculate_annualized_costs,
    _get_nexus_years,
    generate_new_gens_rows,
    generate_new_profiles_from_nc,
)

# Annuity factor for 5 % WACC and 30 years: 0.05 * 1.05**30 / (1.05**30 - 1)
ANNUITY_5_PERCENT_30_YEARS = 0.0650514


def _write_cost_data(folder: Path, fom_percent: float | None, fom_absolute: float | None,
                     unit: str = "CHF/kWe") -> None:
    pd.DataFrame({
        "Technology": ["WindOn"], "Size": [None], "Year": [2030], "Unit": [unit],
        "Variant": ["Reference"], "Investment_cost": [1000.0],
    }).to_csv(folder / "investment_costs.csv", index=False)
    pd.DataFrame({"Technology": ["WindOn"], "WACC": [0.05], "Lifetime": [30]}).to_csv(
        folder / "annualization_parameters.csv", index=False)
    pd.DataFrame({
        "Technology": ["WindOn"], "Year": [2030], "percentage_per_investmentCost": [fom_percent],
        "annualized_costs [EUR/kW/Year]": [fom_absolute],
    }).to_csv(folder / "FOM_costs.csv", index=False)
    pd.DataFrame({"From": ["CHF"], "To": ["EUR"], "ConversionFactor": [1.1]}).to_csv(
        folder / "currency_conversion.csv", index=False)


class TestCalculateAnnualizedCosts:
    def test_chf_cost_is_converted_and_annualised(self):
        # Arrange
        investment = pd.DataFrame({"Technology": ["WindOn"], "Size": [None], "Year": [2030],
                                   "Unit": ["CHF/kWe"], "Investment_cost": [1000.0]})
        annualisation = pd.DataFrame({"Technology": ["WindOn"], "WACC": [0.05], "Lifetime": [30]})

        # Act
        result = _calculate_annualized_costs(investment, annualisation, {("CHF", "EUR"): 1.1})

        # Assert
        assert result.loc[0, "Investment_cost_EUR"] == pytest.approx(1100.0)
        assert result.loc[0, "annualization_factor"] == pytest.approx(ANNUITY_5_PERCENT_30_YEARS, rel=1e-6)
        assert result.loc[0, "annualized_cost"] == pytest.approx(1100.0 * ANNUITY_5_PERCENT_30_YEARS, rel=1e-6)


class TestBuildYearConfig:
    def test_costs_per_mw_with_fom_as_percentage_of_investment(self, tmp_path):
        # Arrange: 1000 CHF/kW = 1100 EUR/kW = 1.1e6 EUR/MW; FOM 2 % of that per year
        _write_cost_data(tmp_path, fom_percent=2.0, fom_absolute=None)

        # Act
        year_config = _build_year_config(tmp_path, nexus_years=(2030,), scenario="Reference")

        # Assert
        costs = year_config[2030]
        assert costs["Investment Cost (Euro/MWel/yr)"] == pytest.approx(1.1e6 * ANNUITY_5_PERCENT_30_YEARS, rel=1e-6)
        assert costs["Fixed O&M Costs (Euro/MW/yr)"] == pytest.approx(22000.0)
        assert costs["Lifetime (yr)"] == 30.0

    def test_absolute_fom_is_converted_to_mw(self, tmp_path):
        # Arrange
        _write_cost_data(tmp_path, fom_percent=None, fom_absolute=15.0)

        # Act
        year_config = _build_year_config(tmp_path, nexus_years=(2030,), scenario="Reference")

        # Assert: 15 EUR/kW/yr = 15,000 EUR/MW/yr
        assert year_config[2030]["Fixed O&M Costs (Euro/MW/yr)"] == pytest.approx(15000.0)

    @pytest.mark.parametrize("fom_percent, fom_absolute", [(2.0, 15.0), (None, None)])
    def test_fom_must_be_given_exactly_once(self, tmp_path, fom_percent, fom_absolute):
        # Arrange
        _write_cost_data(tmp_path, fom_percent=fom_percent, fom_absolute=fom_absolute)

        # Act & Assert
        with pytest.raises(ValueError):
            _build_year_config(tmp_path, nexus_years=(2030,), scenario="Reference")

    def test_cost_not_per_kw_raises(self, tmp_path):
        # Arrange
        _write_cost_data(tmp_path, fom_percent=2.0, fom_absolute=None, unit="CHF/MWe")

        # Act & Assert
        with pytest.raises(ValueError):
            _build_year_config(tmp_path, nexus_years=(2030,), scenario="Reference")

    def test_missing_year_raises(self, tmp_path):
        # Arrange
        _write_cost_data(tmp_path, fom_percent=2.0, fom_absolute=None)

        # Act & Assert
        with pytest.raises(ValueError):
            _build_year_config(tmp_path, nexus_years=(2040,), scenario="Reference")


def _node_dataset(profile_cf: float, n_hours: int = 8760) -> xr.Dataset:
    # Two nodes x two bins; only (N1, cat1) has capacity (2 turbines of 2.35 MW)
    capacity = np.array([[4.7, 0.0], [np.nan, 0.0]])
    profiles = np.full((2, 1, n_hours, 2), profile_cf)
    return xr.Dataset(
        {"P": (["node", "bin"], capacity),
         "hourly_profile": (["node", "year", "time", "bin"], profiles)},
        coords={"node": ["N1", "N2"], "bin": ["cat1", "cat2"], "year": [2030], "time": np.arange(n_hours)},
    )


class TestGenerateNewProfilesFromNc:
    def test_one_row_per_node_and_bin_with_capacity_scaled_to_mwh(self):
        # Arrange
        dataset = _node_dataset(profile_cf=0.5)

        # Act
        profiles, next_id = generate_new_profiles_from_nc(dataset, starting_id=1, nexus_year=2030)

        # Assert
        assert len(profiles) == 1
        row = profiles.iloc[0]
        assert row["Name"] == "CH_RES_Wind_Cd1_cat1_N1"
        assert row[1] == pytest.approx(2.35)          # 0.5 CF x 4.7 MW in one hour = 2.35 MWh
        assert row["SUM"] == pytest.approx(2.35 * 8760)
        assert next_id == 2

    @pytest.mark.parametrize("profile_cf", [np.nan, 0.0])
    def test_capacity_with_missing_or_all_zero_profile_raises(self, profile_cf):
        # Arrange: (N1, cat1) has 4.7 MW but no usable profile
        dataset = _node_dataset(profile_cf=profile_cf)

        # Act & Assert
        with pytest.raises(ValueError):
            generate_new_profiles_from_nc(dataset, starting_id=1, nexus_year=2030)

    def test_profile_not_8760_hours_raises(self):
        # Arrange
        dataset = _node_dataset(profile_cf=0.5, n_hours=8784)

        # Act & Assert
        with pytest.raises(ValueError):
            generate_new_profiles_from_nc(dataset, starting_id=1, nexus_year=2030)


class TestGenerateNewGensRows:
    def test_one_gens_row_per_profile_linked_by_profile_number(self):
        # Arrange
        profiles = pd.DataFrame({"Profile Number": [7], "Name": ["CH_RES_Wind_Cd1_cat1_N1"],
                                 "node": ["N1"], "year": [2030], "P": [4.7]})
        node_lookup = {"N1": {"AfemNodeNum": 1, "NodeCode": "C1", "NodeName": "Node 1",
                              "Canton": "Aargau", "CantonCode": "AG"}}
        year_config = {2030: {"Fixed O&M Costs (Euro/MW/yr)": 1.0, "IC lookup": "WindOn",
                              "Investment Cost (Euro/MWel/yr)": 2.0, "Lifetime (yr)": 30.0}}

        # Act
        gens = generate_new_gens_rows(profiles, node_lookup, {"Country": "CH"}, year_config, {2030: (2030, 2039)})

        # Assert
        row = gens.iloc[0]
        assert row["Gen_ID"] == "CH_RES_Wind_Cd1_cat1_N1"
        assert row["idProfile"] == 7
        assert (row["start_year"], row["end_year (50yrNucl)"]) == (2030, 2039)
        assert row["P_gen_max in 2015 (MW)"] == 4.7
        assert row["Country"] == "CH"

    def test_node_missing_in_node_codes_raises(self):
        # Arrange
        profiles = pd.DataFrame({"Profile Number": [1], "Name": ["any_name"], "node": ["any_unknown_node"],
                                 "year": [2030], "P": [4.7]})

        # Act & Assert
        with pytest.raises(ValueError):
            generate_new_gens_rows(profiles, {}, {}, {}, {2030: (2030, 2039)})


class TestBuildYearPairs:
    def test_default_end_year_is_start_plus_nine(self):
        # Act
        pairs = _build_year_pairs([2040, 2030, 2030], {})

        # Assert
        assert pairs == [(2030, 2039), (2040, 2049)]

    def test_configured_end_year_is_used(self):
        # Act
        pairs = _build_year_pairs([2050], {"2050": 2100})

        # Assert
        assert pairs == [(2050, 2100)]


class TestGetNexusYears:
    def test_years_of_all_files_are_merged_and_sorted(self, tmp_path):
        # Arrange
        for name, years in [("a.nc", [2050, 2030]), ("b.nc", [2040, 2030])]:
            xr.Dataset(coords={"year": years}).to_netcdf(tmp_path / name)

        # Act
        nexus_years = _get_nexus_years([tmp_path / "a.nc", tmp_path / "b.nc"])

        # Assert
        assert nexus_years == [2030, 2040, 2050]
