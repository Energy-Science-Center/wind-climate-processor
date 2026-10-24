import dataclasses
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from climate_to_nexus.config import get_config
from climate_to_nexus.node_aggregation import NodeDictClimate, get_node_nc_files
from tests.climate_to_nexus.test_config import PLAYLIST

# turbine_capacity_mw of the test playlist (MW)
TURBINE_MW = 2.35


@pytest.fixture
def processor() -> NodeDictClimate:
    # The Voronoi shapefile is only read when a GeoJSON has no node column; these tests never read one.
    return NodeDictClimate(get_config(PLAYLIST), voronoi_shp=Path("any_unused.shp"))


class TestAssignCfBins:
    def test_a_value_on_an_edge_belongs_to_the_lower_bin(self, processor):
        # Arrange: rule of nexus-e wind_constants.get_cf_category
        mean_cf = np.array([0.0, 0.1, 0.15, 0.1501, 0.2499, 0.3, 0.3001, 1.0])

        # Act
        bins = processor._assign_cf_bins(mean_cf)

        # Assert
        assert list(bins) == ["cat5", "cat5", "cat5", "cat4", "cat3", "cat2", "cat1", "cat1"]

    @pytest.mark.parametrize("mean_cf", [np.nan, 1.01, -0.01])
    def test_missing_or_out_of_range_capacity_factor_gets_no_bin(self, processor, mean_cf):
        # Arrange
        values = np.array([mean_cf])

        # Act
        bins = processor._assign_cf_bins(values)

        # Assert
        assert pd.isna(bins[0])


class TestAggregateByNodeCfBin:
    @staticmethod
    def _record(node_id: str | None, cf: float) -> dict:
        return {"turbine_id": 0, "node_id": node_id, "profile": np.full(8760, cf)}

    def test_turbines_of_one_node_and_bin_are_averaged_and_summed(self, processor):
        # Arrange
        records = [self._record("N1", 0.2), self._record("N1", 0.4)]
        cf_bins = pd.Categorical(["cat2", "cat2"])

        # Act
        result = processor._aggregate_by_node_cf_bin(records, cf_bins)

        # Assert
        group = result[("N1", "cat2")]
        assert group["N"] == 2
        assert group["P"] == pytest.approx(2 * TURBINE_MW)
        assert group["CF_mean"] == pytest.approx(0.3)
        assert group["E_ann"] == pytest.approx(0.3 * 8760 * 2 * TURBINE_MW / 1000)  # GWh
        np.testing.assert_allclose(group["hourly_profile"], 0.3)

    @pytest.mark.parametrize("node_id, cf_bin", [(None, "cat2"), ("N1", np.nan)])
    def test_turbine_without_node_or_bin_raises(self, processor, node_id, cf_bin):
        # Arrange
        records = [self._record("N1", 0.2), self._record(node_id, 0.4)]
        cf_bins = pd.Categorical(["cat2", cf_bin])

        # Act & Assert
        with pytest.raises(ValueError):
            processor._aggregate_by_node_cf_bin(records, cf_bins)

    def test_one_all_nan_turbine_makes_the_group_profile_nan(self, processor):
        # Arrange: documents the averaging only; _extract_year_profiles raises on such a turbine first
        records = [self._record("N1", 0.2), self._record("N1", np.nan)]
        cf_bins = pd.Categorical(["cat2", "cat2"])

        # Act
        result = processor._aggregate_by_node_cf_bin(records, cf_bins)

        # Assert
        assert np.isnan(result[("N1", "cat2")]["hourly_profile"]).all()


class TestGetNodeNcFiles:
    def test_only_files_of_the_listed_masks_are_returned(self, tmp_path):
        # Arrange: mask "30bio" must not select "30bio_30land", whose name starts the same
        config = get_config(PLAYLIST)
        config = dataclasses.replace(
            config,
            processing=dataclasses.replace(config.processing, placement_masks=("30bio",)),
            paths=dataclasses.replace(config.paths, node_nc_dir=tmp_path),
        )
        config.node_nc_output_dir.mkdir(parents=True)
        for name in ["node_profiles_30bio_rcp26.nc", "node_profiles_30bio_rcp85.nc",
                     "node_profiles_30bio_30land_rcp26.nc"]:
            (config.node_nc_output_dir / name).write_bytes(b"")

        # Act
        nc_files = get_node_nc_files(config)

        # Assert
        assert [nc_file.name for nc_file in nc_files] == ["node_profiles_30bio_rcp26.nc", "node_profiles_30bio_rcp85.nc"]


def _hourly_capacity_factors(years: list[int]) -> xr.DataArray:
    time = pd.date_range(f"{years[0]}-01-01", f"{years[-1]}-12-31T23:00", freq="h")
    time = time[np.isin(time.year, years)]
    return xr.DataArray(np.full((len(time), 1, 1), 0.3), coords={"time": time, "lat": [47.0], "lon": [8.0]},
                        dims=["time", "lat", "lon"])


class TestGetYearMap:
    def test_climate_year_without_capacity_factors_raises(self, processor):
        # Arrange: rcp26 maps 2050 to climate year 2052, which is missing
        capacity_factors = _hourly_capacity_factors([2030, 2039])

        # Act / Assert
        with pytest.raises(ValueError, match="2052"):
            processor._get_year_map("rcp26", capacity_factors)


class TestLoadClimateYears:
    def test_leap_year_is_cut_to_8760_hours(self, processor):
        # Arrange: 2032 is a leap year
        capacity_factors = _hourly_capacity_factors([2032])

        # Act
        cf_by_climate_year = processor._load_climate_years(capacity_factors, {2030: 2032})

        # Assert
        assert cf_by_climate_year[2032].shape == (8760, 1, 1)


class TestBuildNodeProfilesDataset:
    def test_groups_are_placed_by_node_year_and_bin_and_missing_ones_are_nan(self, processor):
        # Arrange: N1 has cat2 turbines in both years, N2 cat5 in 2050 only
        def group(n: int, cf: float) -> dict:
            return {"N": float(n), "P": n * TURBINE_MW, "CF_mean": cf, "E_ann": 1.0,
                    "hourly_profile": np.full(8760, cf)}
        year_results = {2050: {("N1", "cat2"): group(2, 0.25), ("N2", "cat5"): group(1, 0.1)},
                        2030: {("N1", "cat2"): group(2, 0.3)}}

        # Act
        ds = processor._build_node_profiles_dataset(year_results, "mask", "rcp26")

        # Assert
        assert list(ds["node"].values) == ["N1", "N2"]
        assert list(ds["year"].values) == [2030, 2050]
        assert ds["CF_mean"].sel(node="N1", year=2030, bin="cat2").item() == pytest.approx(0.3)
        assert ds["CF_mean"].sel(node="N1", year=2050, bin="cat2").item() == pytest.approx(0.25)
        assert ds["P"].sel(node="N2", bin="cat5").item() == pytest.approx(TURBINE_MW)
        assert np.isnan(ds["CF_mean"].sel(node="N2", year=2030, bin="cat5").item())
        assert ds.sizes["time"] == 8760
