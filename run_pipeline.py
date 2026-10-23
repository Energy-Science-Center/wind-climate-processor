"""
Pipeline runner: wind_turbine_placement → wind_node_nc → export_nexuse_files

Controlled by modules_playlist/run_pipeline.toml:
  [run]      — which steps to execute (true/false)
  [processing] / [paths] — shared overrides applied on top of each module's own TOML

Run:  python run_pipeline.py [--config path/to/playlist.toml]
"""

import argparse
import logging
import sys
import traceback
from pathlib import Path

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[logging.StreamHandler(sys.stdout)],
)
log = logging.getLogger(__name__)


DEFAULT_CONFIG_PATH = Path(__file__).parent / "modules_playlist" / "run_pipeline.toml"


def _load_pipeline_config(path: Path) -> dict:
    with open(path, "rb") as f:
        return tomllib.load(f)


def _resolve_single_mask(overrides: dict) -> None:
    """
    If processing.single_mask=True and placement_masks is not already set,
    find the first .tif in placement_masks_dir and write it as
    processing.placement_masks = [stem].

    This ensures wind_turbine_placement, wind_node_nc, and export_nexuse_files
    all operate on exactly the same single mask throughout the pipeline.
    """
    if not overrides.get("processing", {}).get("single_mask", False):
        return
    if overrides.get("processing", {}).get("placement_masks"):
        return  # placement_masks already set explicitly — nothing to do

    masks_dir = Path(overrides.get("paths", {}).get("placement_masks_dir", ""))
    if not masks_dir or not masks_dir.exists():
        log.warning(f"single_mask=true but placement_masks_dir not found: {masks_dir}")
        return

    tif_files = sorted(list(masks_dir.glob("*.tif")) + list(masks_dir.glob("*.tiff")))
    if not tif_files:
        log.warning(f"single_mask=true but no .tif files found in: {masks_dir}")
        return

    first_mask = tif_files[0].stem
    log.info(f"single_mask=true → resolved to placement_masks=['{first_mask}']")
    overrides.setdefault("processing", {})["placement_masks"] = [first_mask]


def _deep_merge(base: dict, overrides: dict) -> dict:
    """Recursively merge overrides into base (in-place). Returns base."""
    for k, v in overrides.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_merge(base[k], v)
        else:
            base[k] = v
    return base


def run_step(name: str, fn, overrides: dict) -> bool:
    """Run one pipeline step. Returns True on success, False on failure."""
    log.info("")
    log.info("=" * 70)
    log.info(f"STEP START: {name}")
    log.info("=" * 70)
    try:
        fn(overrides=overrides)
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


# Steps that depend on earlier steps completing successfully.
# If a prerequisite failed, the dependent step is skipped automatically.
_STEP_DEPS: dict = {
    "downscale_wind":      "windtopo_nc",
    "compute_wind_power":  "downscale_wind",
    "wind_node_nc":        "wind_turbine_placement",
    "export_nexuse_files": "wind_node_nc",
}


if __name__ == "__main__":
    import windtopo_nc_mean
    import wind_bias_correction
    import validate_downscaling
    import wind_capacity_factors
    import wind_turbine_placement
    import wind_node_nc
    import export_nexuse_files

    parser = argparse.ArgumentParser(description="Run the climate-to-Nexus-E wind pipeline.")
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG_PATH,
                        help="Playlist TOML (default: modules_playlist/run_pipeline.toml)")
    args = parser.parse_args()
    log.info(f"Config: {args.config}")

    pipeline_cfg = _load_pipeline_config(args.config)
    run_flags = pipeline_cfg.pop("run", {})
    overrides  = pipeline_cfg   # remaining sections are passed as overrides

    _resolve_single_mask(overrides)

    failed_steps = []

    if run_flags.get("windtopo_nc", False):
        if not run_step("windtopo_nc", windtopo_nc_mean.main, overrides):
            failed_steps.append("windtopo_nc")

    if run_flags.get("downscale_wind", False):
        dep = _STEP_DEPS["downscale_wind"]
        if dep in failed_steps:
            log.error(f"Skipping downscale_wind — prerequisite '{dep}' failed")
            failed_steps.append("downscale_wind")
        elif not run_step("downscale_wind", wind_bias_correction.main, overrides):
            failed_steps.append("downscale_wind")

    if run_flags.get("validate_downscaling", False):
        if not run_step("validate_downscaling", validate_downscaling.main, overrides):
            failed_steps.append("validate_downscaling")

    if run_flags.get("compute_wind_power", False):
        dep = _STEP_DEPS["compute_wind_power"]
        if dep in failed_steps:
            log.error(f"Skipping compute_wind_power — prerequisite '{dep}' failed")
            failed_steps.append("compute_wind_power")
        elif not run_step("compute_wind_power", wind_capacity_factors.main, overrides):
            failed_steps.append("compute_wind_power")

    if run_flags.get("wind_turbine_placement", False):
        if not run_step("wind_turbine_placement", wind_turbine_placement.main, overrides):
            failed_steps.append("wind_turbine_placement")

    if run_flags.get("wind_node_nc", False):
        dep = _STEP_DEPS["wind_node_nc"]
        if dep in failed_steps:
            log.error(f"Skipping wind_node_nc — prerequisite '{dep}' failed")
            failed_steps.append("wind_node_nc")
        elif not run_step("wind_node_nc", wind_node_nc.main, overrides):
            failed_steps.append("wind_node_nc")

    if run_flags.get("export_nexuse_files", False):
        dep = _STEP_DEPS["export_nexuse_files"]
        if dep in failed_steps:
            log.error(f"Skipping export_nexuse_files — prerequisite '{dep}' failed")
            failed_steps.append("export_nexuse_files")
        elif not run_step("export_nexuse_files", export_nexuse_files.main, overrides):
            failed_steps.append("export_nexuse_files")

    log.info("")
    log.info("=" * 70)
    if failed_steps:
        log.error(f"PIPELINE FINISHED WITH ERRORS — failed steps: {', '.join(failed_steps)}")
    else:
        log.info("PIPELINE COMPLETE — all steps succeeded")
    log.info("=" * 70)
