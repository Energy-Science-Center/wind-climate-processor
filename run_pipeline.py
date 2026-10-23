"""
Pipeline runner: Stage 0 (observations) to Stage 5 (Nexus-E export).

Controlled by a playlist TOML (default modules_playlist/run_pipeline.toml), read once into
climate_to_nexus.config.PipelineConfig:
  [run]  — which stages to execute (true/false)
  other sections — settings passed to every stage

Run:  python run_pipeline.py [--config path/to/playlist.toml]
"""

import argparse
import dataclasses
import logging
import sys
import traceback
from collections.abc import Callable
from pathlib import Path

from climate_to_nexus.config import PipelineConfig, read_config
from climate_to_nexus.power_curves import check_turbine_capacity

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[logging.StreamHandler(sys.stdout)],
)
log = logging.getLogger(__name__)


DEFAULT_CONFIG_PATH = Path(__file__).parent / "modules_playlist" / "run_pipeline.toml"

def get_single_mask_config(config: PipelineConfig) -> PipelineConfig:
    """Return the config with placement_masks set to the first mask when single_mask is on.

    All stages then use exactly the same single mask.
    """
    if not config.processing.single_mask or config.processing.placement_masks:
        return config
    masks_dir = config.paths.placement_masks_dir
    tif_files = sorted(list(masks_dir.glob("*.tif")) + list(masks_dir.glob("*.tiff")))
    if not tif_files:
        raise FileNotFoundError(f"single_mask=true but no .tif files found in: {masks_dir}")
    first_mask = tif_files[0].stem
    log.info(f"single_mask=true -> placement_masks=['{first_mask}']")
    return dataclasses.replace(
        config, processing=dataclasses.replace(config.processing, placement_masks=(first_mask,))
    )


def run_step(name: str, fn: Callable[[], None]) -> bool:
    """Run one pipeline step. Returns True on success, False on failure."""
    log.info("")
    log.info("=" * 70)
    log.info(f"STEP START: {name}")
    log.info("=" * 70)
    try:
        fn()
    except Exception as e:
        log.error("=" * 70)
        log.error(f"STEP FAILED: {name}")
        log.error(f"  {type(e).__name__}: {e}")
        log.error("Full traceback:")
        for line in traceback.format_exc().splitlines():
            log.error(f"  {line}")
        log.error("=" * 70)
        return False
    log.info("=" * 70)
    log.info(f"STEP DONE: {name}")
    log.info("=" * 70)
    return True


def run_stages(config: PipelineConfig, stages: dict[str, Callable[[PipelineConfig], None]]) -> str | None:
    """Run the stages switched on in [run], in the given order; return the first failed stage, or None.

    Every stage reads the outputs of the earlier ones, so the run stops at the first failure.
    """
    for name, stage_main in stages.items():
        if not getattr(config.run, name):
            continue
        if not run_step(name, lambda stage=stage_main: stage(config)):
            return name
    return None


if __name__ == "__main__":
    from climate_to_nexus import (
        capacity_factors,
        downscaling,
        downscaling_validation,
        nexuse_export,
        node_aggregation,
        observations,
        turbine_placement,
    )

    parser = argparse.ArgumentParser(description="Run the climate-to-Nexus-E wind pipeline.")
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG_PATH,
                        help="Playlist TOML (default: modules_playlist/run_pipeline.toml)")
    args = parser.parse_args()
    log.info(f"Config: {args.config}")

    config = get_single_mask_config(read_config(args.config))
    check_turbine_capacity(config.processing.turbine_type, config.processing.turbine_capacity_mw)

    # In pipeline order; the names are the [run] flags.
    stages = {
        "observations": observations.main,
        "downscaling": downscaling.main,
        "downscaling_validation": downscaling_validation.main,
        "capacity_factors": capacity_factors.main,
        "turbine_placement": turbine_placement.main,
        "node_aggregation": node_aggregation.main,
        "nexuse_export": nexuse_export.main,
    }
    failed_stage = run_stages(config, stages)
    if failed_stage:
        log.error(f"PIPELINE STOPPED — stage '{failed_stage}' failed; later stages were not run")
        sys.exit(1)

    log.info("")
    log.info("=" * 70)
    log.info("PIPELINE COMPLETE — all steps succeeded")
    log.info("=" * 70)
