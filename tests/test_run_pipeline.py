import dataclasses
from pathlib import Path

from climate_to_nexus.config import get_config
from run_pipeline import get_legacy_overrides, get_single_mask_config
from tests.climate_to_nexus.test_config import PLAYLIST


class TestGetSingleMaskConfig:
    def test_first_mask_in_alphabetical_order_is_chosen(self, tmp_path):
        # Arrange
        for name in ["b_mask.tif", "a_mask.tif"]:
            (tmp_path / name).write_bytes(b"")
        config = get_config(PLAYLIST)
        config = dataclasses.replace(
            config,
            processing=dataclasses.replace(config.processing, single_mask=True),
            paths=dataclasses.replace(config.paths, placement_masks_dir=tmp_path),
        )

        # Act
        result = get_single_mask_config(config)

        # Assert
        assert result.processing.placement_masks == ("a_mask",)

    def test_without_single_mask_the_config_is_unchanged(self):
        # Arrange
        config = get_config(PLAYLIST)

        # Act
        result = get_single_mask_config(config)

        # Assert
        assert result is config


class TestGetLegacyOverrides:
    def test_old_key_names_are_restored_for_the_stages(self):
        # Act
        overrides = get_legacy_overrides(get_config(PLAYLIST))

        # Assert
        assert overrides["processing"]["scenarios"] == ["rcp26", "rcp85"]
        assert overrides["processing"]["simh_years"] == [2016, 2035]
        assert overrides["paths"]["gensTemplate"] == str(Path("data/gens_template"))
        assert overrides["year_map"]["rcp85"] == {"2030": 2032, "2040": 2039, "2050": 2051}
