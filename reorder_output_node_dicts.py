import os
import shutil
import logging
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")

# 2) Mapping of RCPs and years (not a function)
YEAR_MAP = {
    "rcp26": {
        2030: 2030,
        2039: 2040,
        2050: 2050,
    },
    "rcp85": {
        2030: 2030,
        2042: 2040, 
        2048: 2050,
    },
}


def create_folder_structure(base_dir: str | Path) -> None:
    """
    1) Create folder structure:
       base/rcp26/bio_current/public00, etc.
    """
    base_dir = Path(base_dir)
    rcps = ["rcp26", "rcp85"]
    bios = ["current", "target"]
    publics = ["00", "06"]

    for rcp in rcps:
        for bio in bios:
            for pub in publics:
                path = base_dir / rcp / f"bio_{bio}" / f"public{pub}"
                path.mkdir(parents=True, exist_ok=True)
                logging.info("Ensured folder exists: %s", path)


def _parse_original_filename(path: Path):
    """
    From e.g. node_dict_climate_target_rcp26_2039_pa06.pkl
    -> bio='target', rcp='rcp26', year=2039, public='06'
    """
    stem = path.stem  # without .pkl
    parts = stem.split("_")

    # Expected: ['node', 'dict', 'climate', 'target', 'rcp26', '2039', 'pa06']
    bio = parts[3]
    rcp = parts[4]        # 'rcp26' / 'rcp85'
    year = int(parts[5])
    public = parts[6].replace("pa", "")  # 'pa06' -> '06'

    return bio, rcp, year, public


def rename_and_move_node_dicts(base_dir: str | Path,
                               delete_original: bool = False):
    """
    3) Rename files and store in the right folder.
    4) Optionally delete originals.
    5) Return list of (src, dst) for summary.
    """
    base_dir = Path(base_dir)
    pattern = "node_dict_climate_*_rcp*_*.pkl"
    files = list(base_dir.glob(pattern))

    if not files:
        logging.info("No files matching pattern '%s' found in %s", pattern, base_dir)
        return []

    summary = []

    for src in files:
        logging.info("Processing file: %s", src.name)

        try:
            bio, rcp, year_orig, public = _parse_original_filename(src)
        except Exception as e:
            logging.warning("Skipping file (cannot parse): %s (%s)", src.name, e)
            continue

        # Map to target year
        if rcp not in YEAR_MAP or year_orig not in YEAR_MAP[rcp]:
            logging.warning(
                "No year mapping for %s, year %s. Skipping %s",
                rcp, year_orig, src.name,
            )
            continue

        year_target = YEAR_MAP[rcp][year_orig]
        logging.info("Year mapping: %s (%s) -> %s", rcp, year_orig, year_target)

        # Build target folder and filename
        target_dir = base_dir / rcp / f"bio_{bio}" / f"public{public}"
        target_dir.mkdir(parents=True, exist_ok=True)

        dst = target_dir / f"node_dict_{year_target}.pkl"

        # Copy/move
        shutil.copy2(src, dst)
        logging.info("Stored as: %s", dst)

        if delete_original:
            src.unlink()
            logging.info("Deleted original file: %s", src)

        summary.append((src, dst))

    # 5) Easy-to-read summary
    logging.info("=== Summary of file moves/renames ===")
    for src, dst in summary:
        logging.info("  %s  ->  %s", src.name, dst)

    return summary


if __name__ == "__main__":
    BASE_DIR = Path("data/3_final_files/wind/wind_node_dict_incr_climate")  # adjust as needed

    create_folder_structure(BASE_DIR)
    rename_and_move_node_dicts(BASE_DIR, delete_original=False)