from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from climate_to_nexus.config import get_config
from climate_to_nexus.node_aggregation import NodeDictClimate
from tests.climate_to_nexus.test_config import PLAYLIST

# turbine_capacity_mw of the test playlist (MW)
TURBINE_MW = 2.35


@pytest.fixture
def processor() -> NodeDictClimate:
    # The Voronoi shapefile is only read when a GeoJSON has no node column; these tests never read one.
    return NodeDictClimate(get_config(PLAYLIST), voronoi_shp=Path("any_unused.shp"))


class TestAssignCfBins:
    def test_bins_follow_the_edges_with_the_lower_edge_included(self, processor):
        # Arrange
        mean_cf = np.array([0.0, 0.1, 0.15, 0.2499, 0.3, 0.99])

        # Act
        bins = processor._assign_cf_bins(mean_cf)

        # Assert
        assert list(bins) == ["cat5", "cat5", "cat4", "cat3", "cat1", "cat1"]

    @pytest.mark.parametrize("mean_cf", [np.nan, 1.0])
    def test_missing_or_full_capacity_factor_gets_no_bin(self, processor, mean_cf):
        # Arrange: 1.0 is the upper edge, which is excluded with the lower-edge-included rule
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
