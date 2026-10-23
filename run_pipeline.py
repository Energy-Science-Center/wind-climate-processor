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

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[logging.StreamHandler(sys.stdout)],
)
log = logging.getLogger(__name__)


DEFAULT_CONFIG_PATH = Path(__file__).parent / "modules_playlist" / "run_pipeline.toml"

# Stages whose main() takes the PipelineConfig; the others still read get_legacy_overrides().
STAGES_TAKING_CONFIG = {"observations", "downscaling", "downscaling_validation",
                        "capacity_factors", "turbine_placement", "node_aggregation",
                        "nexuse_export"}

# A stage is skipped (and counted as failed) when its prerequisite failed in this run.
STAGE_PREREQUISITES = {
    "downscaling":       "observations",
    "capacity_factors":  "downscaling",
    "node_aggregation":  "turbine_placement",
    "nexuse_export":     "node_aggregation",
}


def get_single_mask_config(config: PipelineConfig) -> PipelineConfig:
    """Return the config with placement_masks set to the first mask when single_mask is on.

    All stages then use exactly the same single mask.
    """
    if not config.processing.single_mask or config.processing.placement_masks:
        return config
    masks_dir = config.paths.placement_masks_dir
    tif_files = sorted(list(masks_dir.glob("*.tif")) + list(masks_dir.glob("*.tiff")))
    if not tif_files:
        log.warning(f"single_mask=true but no .tif files found in: {masks_dir}")
        return config
    first_mask = tif_files[0].stem
    log.info(f"single_mask=true -> placement_masks=['{first_mask}']")
    return dataclasses.replace(
        config, processing=dataclasses.replace(config.processing, placement_masks=(first_mask,))
    )


def get_legacy_overrides(config: PipelineConfig) -> dict:
    """Return the settings in the dict layout the stages still read (removed once every stage takes the config)."""
    processing = config.processing
    paths = {field.name: str(value) for field in dataclasses.fields(config.paths)
             if (value := getattr(config.paths, field.name)) is not None}
    paths["gensTemplate"] = paths.pop("gens_template")
    paths["wind_topo_mask"] = paths.pop("windtopo_mask")
    legacy_processing = {
        "scenarios": list(processing.rcps),
        "simh_years": list(processing.reference_years),
        "n_percentiles": processing.n_percentiles,
        "turbine_type": processing.turbine_type,
        "turbine_capacity_MW": processing.turbine_capacity_mw,
        "strgrid": processing.strgrid,
        "single_mask": processing.single_mask,
        "CF_threshold": processing.placement_cf_threshold,
        "distance_threshold_m": processing.placement_min_distance_m,
        "windtopo_full_year": processing.windtopo_full_year,
        "downscaling_method": "pooled_percentile_qdm",
    }
    if processing.placement_masks:
        legacy_processing["placement_masks"] = list(processing.placement_masks)
    return {
        "processing": legacy_processing,
        "paths": paths,
        "performance": dataclasses.asdict(config.performance),
        "costs": {"data_dir": str(config.costs.data_dir), "cost_scenario": config.costs.cost_scenario},
        "year_map": {rcp: {str(nexus_year): climate_year for nexus_year, climate_year in years.items()}
                     for rcp, years in config.year_map.items()},
        "year_source_override": {rcp: {str(nexus_year): climate_year for nexus_year, climate_year in years.items()}
                                 for rcp, years in config.year_source_override.items()},
    }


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
    overrides = get_legacy_overrides(config)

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
    failed_steps = []
    for name, stage_main in stages.items():
        if not getattr(config.run, name):
            continue
        prerequisite = STAGE_PREREQUISITES.get(name)
        if prerequisite in failed_steps:
            log.error(f"Skipping {name} — prerequisite '{prerequisite}' failed")
            failed_steps.append(name)
        elif not run_step(name, (lambda stage=stage_main: stage(config)) if name in STAGES_TAKING_CONFIG
                          else (lambda stage=stage_main: stage(overrides=overrides))):
            failed_steps.append(name)

    log.info("")
    log.info("=" * 70)
    if failed_steps:
        log.error(f"PIPELINE FINISHED WITH ERRORS — failed steps: {', '.join(failed_steps)}")
    else:
        log.info("PIPELINE COMPLETE — all steps succeeded")
    log.info("=" * 70)
