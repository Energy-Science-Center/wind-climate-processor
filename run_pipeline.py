"""
Pipeline runner: wind_turbine_placement → wind_node_nc → export_nexuse_files

Controlled by modules_playlist/run_pipeline.toml:
  [run]      — which steps to execute (true/false)
  [processing] / [paths] — shared overrides applied on top of each module's own TOML

Run:  python run_pipeline.py
"""

import logging
import sys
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


def _load_pipeline_config() -> dict:
    path = Path(__file__).parent / "modules_playlist" / "run_pipeline.toml"
    with open(path, "rb") as f:
        return tomllib.load(f)


def _deep_merge(base: dict, overrides: dict) -> dict:
    """Recursively merge overrides into base (in-place). Returns base."""
    for k, v in overrides.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_merge(base[k], v)
        else:
            base[k] = v
    return base


def run_step(name: str, fn, overrides: dict) -> None:
    log.info("")
    log.info("=" * 70)
    log.info(f"STEP: {name}")
    log.info("=" * 70)
    fn(overrides=overrides)
    log.info(f"STEP DONE: {name}")


if __name__ == "__main__":
    import wind_turbine_placement
    import wind_node_nc
    import export_nexuse_files

    pipeline_cfg = _load_pipeline_config()
    run_flags = pipeline_cfg.pop("run", {})
    overrides  = pipeline_cfg   # remaining sections are passed as overrides

    if run_flags.get("wind_turbine_placement", False):
        run_step("wind_turbine_placement", wind_turbine_placement.main, overrides)

    if run_flags.get("wind_node_nc", False):
        run_step("wind_node_nc", wind_node_nc.main, overrides)

    if run_flags.get("export_nexuse_files", False):
        run_step("export_nexuse_files", export_nexuse_files.main, overrides)

    log.info("")
    log.info("=" * 70)
    log.info("PIPELINE COMPLETE")
    log.info("=" * 70)
