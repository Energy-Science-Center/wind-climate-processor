import copy
from pathlib import Path

import pytest

from climate_to_nexus.config import get_config

# A complete playlist as parsed from TOML; tests change one value at a time.
PLAYLIST = {
    "run": {"observations": False, "downscaling": True, "downscaling_validation": False,
            "capacity_factors": True, "turbine_placement": True, "node_aggregation": True,
            "nexuse_export": True},
    "processing": {"climate_model": "CNRM-ALADIN63", "rcps": ["rcp26", "rcp85"], "reference_years": [2016, 2035], "n_percentiles": 99,
                   "turbine_type": "E-92/2350", "turbine_capacity_mw": 2.35, "strgrid": "strgrid2040",
                   "single_mask": False, "placement_cf_threshold": 0.12, "placement_min_distance_m": 500, "cf_cap": 0.30,
                   "windtopo_full_year": True, "recompute_cached_files": False},
    "paths": {name: f"data/{name}" for name in [
        "strgrid_dir", "placement_masks_dir", "gens_template", "municipalities_shp", "climate_3h_11km_dir",
        "wind_historical_tif_dir", "windtopo_mask", "dem_dir", "elevation_tif", "cf_cap_scale_tif", "wind_historical_nc_dir", "downscaling_validation_dir",
        "wind_downscaled_dir", "wind_capacity_factor_dir", "capacity_factor_mean_tif_dir",
        "turbine_placement_validation_dir", "node_nc_validation_dir", "turbine_placement_geojson_dir",
        "node_nc_dir", "nexuse_csv_dir"]},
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
        assert config.voronoi_shp_dir == Path("data/strgrid_dir/strgrid2040/strgrid2040_shp")
        assert config.node_nc_output_dir == Path("data/node_nc_dir/CNRM-ALADIN63/strgrid2040")

    def test_model_dependent_outputs_get_a_subfolder_of_the_climate_model(self):
        # Act
        config = get_config(_playlist())

        # Assert
        assert config.wind_downscaled_output_dir == Path("data/wind_downscaled_dir/CNRM-ALADIN63")
        assert config.capacity_factor_year_dir == Path("data/wind_capacity_factor_dir/CNRM-ALADIN63/temp")
        assert config.turbine_placement_geojson_output_dir == Path("data/turbine_placement_geojson_dir/CNRM-ALADIN63")
        assert config.nexuse_csv_output_dir == Path("data/nexuse_csv_dir/CNRM-ALADIN63/strgrid2040")

    def test_climate_file_is_found_by_model_and_rcp(self, tmp_path):
        # Arrange: two models with a file per RCP
        for name in ["wind100m_AAA-RCM1_GCM-X_r1i1p1_rcp26.nc", "wind100m_AAA-RCM1_GCM-X_r1i1p1_rcp85.nc",
                     "wind100m_BBB-RCM2_GCM-Y_r1i1p1_rcp26.nc"]:
            (tmp_path / name).touch()
        config = get_config(_playlist(values={("processing", "climate_model"): "BBB-RCM2",
                                              ("paths", "climate_3h_11km_dir"): str(tmp_path)}))

        # Act & Assert
        assert config.get_climate_file("rcp26").name == "wind100m_BBB-RCM2_GCM-Y_r1i1p1_rcp26.nc"
        with pytest.raises(FileNotFoundError):
            config.get_climate_file("rcp85")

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

    @pytest.mark.parametrize("cf_cap", [0.25, 0.2])
    def test_cf_cap_not_above_threshold_raises(self, cf_cap):
        # Arrange
        playlist = _playlist(values={("processing", "cf_cap"): cf_cap})

        # Act & Assert
        with pytest.raises(ValueError, match="cf_cap"):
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
