import logging
import pickle
from pathlib import Path

import numpy as np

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
    base_dir = Path(base_dir)
    rcps = ["rcp26", "rcp85"]
    bios = ["current", "target"]
    publics = ["00", "06"]

    for rcp in rcps:
        for bio in bios:
            for pub in publics:
                path = base_dir / "node_dicts" / rcp / f"bio_{bio}" / f"public{pub}"
                path.mkdir(parents=True, exist_ok=True)
                logging.info("Ensured folder exists: %s", path)


def _parse_original_filename(path: Path):
    """
    node_dict_climate_target_rcp26_2039_pa06.pkl
    -> bio='target', rcp='rcp26', year=2039, public='06'
    """
    stem = path.stem
    parts = stem.split("_")
    bio = parts[3]
    rcp = parts[4]
    year = int(parts[5])
    public = parts[6].replace("pa", "")
    return bio, rcp, year, public


def aggregate_node_dict(node_dict: dict) -> dict:
    """
    Input:
      node_dict[node][cf_bin][opti] = {...}

    Output:
      node_dict_agg[node][cf_bin] = {...}  (no opti level)
    """
    new_node_dict = {}

    for node_name, cf_bins in node_dict.items():
        new_node_dict[node_name] = {}

        for cf_bin, opti_dict in cf_bins.items():
            if "annual_opti" in opti_dict and "winter_opti" in opti_dict:
                entries = [opti_dict["annual_opti"], opti_dict["winter_opti"]]
                # logging.info(
                #     "Node %s, cf_bin %s: merged annual_opti + winter_opti",
                #     node_name,
                #     cf_bin,
                # )
            elif "sum" in opti_dict:
                entries = [opti_dict["sum"]]
            else:
                entries = list(opti_dict.values())
                # logging.info(
                #     "Node %s, cf_bin %s: merged %d opti entries (fallback)",
                #     node_name,
                #     cf_bin,
                #     len(entries),
                # )

            N_total = sum(e.get("N", 0.0) for e in entries)
            E_ann_total = sum(e.get("E_ann", 0.0) for e in entries)
            E_win_total = sum(e.get("E_win", 0.0) for e in entries)
            P_total = sum(e.get("P", 0.0) for e in entries)

            weights = [e.get("P", 0.0) for e in entries]
            w_sum = sum(weights)

            if w_sum > 0:
                cf_mean = sum(e["cf_mean"] * w for e, w in zip(entries, weights)) / w_sum
                profiles = [np.asarray(e["np_profile"]) for e in entries]
                np_profile_agg = sum(p * w for p, w in zip(profiles, weights)) / w_sum
            else:
                cf_mean = entries[0]["cf_mean"] if entries else 0.0
                np_profile_agg = (
                    np.asarray(entries[0]["np_profile"]) if entries else np.array([])
                )

            new_node_dict[node_name][cf_bin] = {
                "N": float(N_total),
                "E_ann": float(E_ann_total),
                "E_win": float(E_win_total),
                "P": float(P_total),
                "cf_mean": float(cf_mean),
                "np_profile": np_profile_agg,
            }

    return new_node_dict


# NEW: add year dimension
def insert_year_layer(node_dict_all_years: dict, year: int, node_dict_agg: dict) -> dict:
    """
    Target structure:
      node_dict_all_years[year][node_name][cf_bin] = {...}
    """
    if year in node_dict_all_years:
        logging.warning("Overwriting year %s in combined node_dict", year)
    node_dict_all_years[year] = node_dict_agg
    return node_dict_all_years


def rename_and_move_node_dicts(base_dir: str | Path,
                               delete_original: bool = False):
    """
    For each (rcp, bio, public):
      - load all matching files
      - aggregate over opti
      - add year layer: node_dict[year][node][cf_bin]
      - store ONE file per folder: node_dict.pkl
    """
    base_dir = Path(base_dir)
    pattern = "node_dict_climate_*_rcp*_*.pkl"
    files = list(base_dir.glob(pattern))

    if not files:
        logging.info("No files matching pattern '%s' found in %s", pattern, base_dir)
        return []

    # group by (rcp, bio, public)
    grouped = {}
    for src in files:
        try:
            bio, rcp, year_orig, public = _parse_original_filename(src)
        except Exception as e:
            logging.warning("Skipping file (cannot parse): %s (%s)", src.name, e)
            continue

        if rcp not in YEAR_MAP or year_orig not in YEAR_MAP[rcp]:
            logging.warning(
                "No year mapping for %s, year %s. Skipping %s",
                rcp, year_orig, src.name,
            )
            continue

        year_target = YEAR_MAP[rcp][year_orig]
        key = (rcp, bio, public)
        grouped.setdefault(key, []).append((src, year_orig, year_target))

    summary = []

    for (rcp, bio, public), file_infos in grouped.items():
        logging.info(
            "Processing group rcp=%s, bio=%s, public=%s with %d files",
            rcp, bio, public, len(file_infos),
        )
        # skip rcp85
        if rcp == "rcp85":
            logging.info("  Skipping rcp85 group.")
            continue

        node_dict_all_years = {}

        for src, year_orig, year_target in sorted(file_infos, key=lambda x: x[2]):
            logging.info("  File %s: %s -> %s", src.name, year_orig, year_target)

            with open(src, "rb") as f:
                node_dict = pickle.load(f)

            node_dict_agg = aggregate_node_dict(node_dict)
            node_dict_all_years = insert_year_layer(node_dict_all_years, year_target, node_dict_agg)

            if delete_original:
                src.unlink()
                logging.info("  Deleted original file: %s", src)

            summary.append((src, (rcp, bio, public), year_orig, year_target))

        # store one combined file per folder
        target_dir = base_dir / "node_dicts" / rcp / f"bio_{bio}" / f"public{public}"
        target_dir.mkdir(parents=True, exist_ok=True)
        dst = target_dir / "node_dict.pkl"

        with open(dst, "wb") as f:
            pickle.dump(node_dict_all_years, f, protocol=pickle.HIGHEST_PROTOCOL)
        logging.info("Stored combined node_dict (all years) as: %s", dst)

    logging.info("=== Summary of file regrouping/renaming ===")
    for src, (rcp, bio, public), year_orig, year_target in summary:
        logging.info(
            "  %s  |  (%s, %s, %s)  |  %s -> %s  -> node_dict.pkl",
            src.name, rcp, bio, public, year_orig, year_target,
        )
    

    return summary


if __name__ == "__main__":


    base = "data/3_final_files/wind/wind_node_dict_incr_climate"
    create_folder_structure(base)
    summary = rename_and_move_node_dicts(base, delete_original=False)
