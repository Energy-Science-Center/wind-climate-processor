import dataclasses

import pytest

from climate_to_nexus.config import get_config
from run_pipeline import get_single_mask_config, run_stages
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

    def test_single_mask_without_masks_raises(self, tmp_path):
        # Arrange: an empty mask folder
        config = get_config(PLAYLIST)
        config = dataclasses.replace(
            config,
            processing=dataclasses.replace(config.processing, single_mask=True),
            paths=dataclasses.replace(config.paths, placement_masks_dir=tmp_path),
        )

        # Act & Assert
        with pytest.raises(FileNotFoundError):
            get_single_mask_config(config)


class TestRunStages:
    def test_run_stops_at_the_first_failed_stage(self):
        # Arrange: the test playlist runs downscaling, capacity_factors, turbine_placement, ...
        config = get_config(PLAYLIST)
        called = []

        def failing_stage(_config):
            called.append("downscaling")
            raise RuntimeError("any failure")

        stages = {
            "observations": lambda _config: called.append("observations"),   # switched off in [run]
            "downscaling": failing_stage,
            "capacity_factors": lambda _config: called.append("capacity_factors"),
        }

        # Act
        failed_stage = run_stages(config, stages)

        # Assert
        assert failed_stage == "downscaling"
        assert called == ["downscaling"]

    def test_successful_run_returns_none(self):
        # Arrange
        config = get_config(PLAYLIST)
        stages = {"downscaling": lambda _config: None, "capacity_factors": lambda _config: None}

        # Act & Assert
        assert run_stages(config, stages) is None
