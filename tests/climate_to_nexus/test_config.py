import copy
from pathlib import Path

import pytest

from climate_to_nexus.config import get_config

# A complete playlist as parsed from TOML; tests change one value at a time.
PLAYLIST = {
    "run": {"observations": False, "downscaling": True, "downscaling_validation": False,
            "capacity_factors": True, "turbine_placement": True, "node_aggregation": True,
            "nexuse_export": True},
    "processing": {"rcps": ["rcp26", "rcp85"], "reference_years": [2016, 2035], "n_percentiles": 99,
                   "turbine_type": "E-92/2350", "turbine_capacity_mw": 2.35, "strgrid": "strgrid2040",
                   "single_mask": False, "placement_cf_threshold": 0.12, "placement_min_distance_m": 500,
                   "windtopo_full_year": True, "recompute_cached_files": False},
    "paths": {name: f"data/{name}" for name in [
        "strgrid_dir", "placement_masks_dir", "gens_template", "municipalities_shp", "climate_3h_11km_dir",
        "wind_historical_tif_dir", "windtopo_mask", "wind_historical_nc_dir", "downscaling_validation_dir",
        "wind_downscaled_dir", "wind_capacity_factor_dir", "capacity_factor_mean_tif_dir",
        "turbine_placement_validation_dir", "node_nc_validation_dir", "turbine_placement_geojson_dir",
        "node_nc_dir", "nexuse_csv_dir", "analysis_output_dir"]},
    "performance": {"dask_threads": 36},
    "costs": {"data_dir": "cost_data", "cost_scenario": "Reference"},
    "year_map": {"rcp26": {"2030": 2030, "2040": 2039, "2050": 2052},
                 "rcp85": {"2030": 2032, "2040": 2039, "2050": 2051}},
}


def _playlist(**changes) -> dict:
    """Return a copy of PLAYLIST with {(section, key): value} changes; value None deletes the key."""
    playlist = copy.deepcopy(PLAYLIST)
    for (section, key), value in changes.get("values", {}).items():
        if value is None:
            del playlist[section][key]
        else:
            playlist.setdefault(section, {})[key] = value
    return playlist


class TestGetConfig:
    def test_complete_playlist_gives_typed_settings(self):
        # Act
        config = get_config(_playlist())

        # Assert
        assert config.processing.rcps == ["rcp26", "rcp85"]
        assert config.paths.node_nc_dir == Path("data/node_nc_dir")
        assert config.year_map["rcp85"] == {2030: 2032, 2040: 2039, 2050: 2051}
        assert config.processing.placement_masks == ()

    def test_strgrid_paths_are_derived_from_the_version(self):
        # Act
        config = get_config(_playlist())

        # Assert
        assert config.node_codes_file == Path("data/strgrid_dir/strgrid2040/nodeCodes_strgrid2040.xlsx")
        assert config.voronoi_shp_dir == Path("data/strgrid_dir/strgrid2040/strgird2040_shp")
        assert config.node_nc_output_dir == Path("data/node_nc_dir/strgrid2040")

    def test_year_source_override_replaces_only_existing_nexus_years(self):
        # Arrange
        playlist = _playlist()
        playlist["year_source_override"] = {"rcp26": {"2050": 2030, "2060": 2040}}

        # Act
        year_map = get_config(playlist).get_year_map("rcp26")

        # Assert
        assert year_map == {2030: 2030, 2040: 2039, 2050: 2030}

    def test_climate_years_are_sorted_and_include_the_override(self):
        # Arrange
        playlist = _playlist()
        playlist["year_source_override"] = {"rcp26": {"2050": 2041}}

        # Act
        climate_years = get_config(playlist).get_climate_years("rcp26")

        # Assert
        assert climate_years == [2030, 2039, 2041]

    @pytest.mark.parametrize("section, key", [("processing", "scenarios"), ("paths", "gensTemplate"),
                                              ("run", "wind_node_nc")])
    def test_old_or_unknown_key_raises(self, section, key):
        # Arrange: old key names from before the renaming
        playlist = _playlist(values={(section, key): "any_value"})

        # Act & Assert
        with pytest.raises(ValueError):
            get_config(playlist)

    def test_missing_key_raises(self):
        # Arrange
        playlist = _playlist(values={("processing", "turbine_capacity_mw"): None})

        # Act & Assert
        with pytest.raises(ValueError):
            get_config(playlist)

    def test_rcp_without_year_map_raises(self):
        # Arrange
        playlist = _playlist(values={("processing", "rcps"): ["rcp26", "rcp45"]})

        # Act & Assert
        with pytest.raises(ValueError):
            get_config(playlist)

    def test_sections_of_other_tools_are_ignored(self):
        # Arrange
        playlist = _playlist()
        playlist["small_dataset"] = {"lat": [47.4, 47.6]}

        # Act
        config = get_config(playlist)

        # Assert
        assert config.processing.strgrid == "strgrid2040"
