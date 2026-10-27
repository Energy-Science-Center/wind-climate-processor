"""Compare the outputs of a small pipeline run with stored reference outputs.

Files are matched by their path relative to the two folders; a date (YYYY-MM-DD) in a file name is
ignored. Values are compared per file type (NetCDF, GeoTIFF, CSV, GeoJSON, Excel); other files
(figures, logs) are only checked for presence. Exit code 1 if anything differs or is missing.

Run from the repository root:
    python -m tools.compare_small_outputs data/small/reference/<commit> data/small/output
    [--rename old_text=new_text ...] [--rename-variable old_name=new_name ...] [--rtol 0]
"""

import argparse
import logging
import re
import sys
from dataclasses import dataclass
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import xarray as xr

log = logging.getLogger(__name__)

DATE_PATTERN = re.compile(r"\d{4}-\d{2}-\d{2}")
DATASET_ATTRS_IGNORED = {"created"}  # time stamp of the run


@dataclass(frozen=True)
class FileComparison:
    """Result for one file: relative path and the differences found (empty if identical)."""

    relative_path: str
    differences: list[str]


def get_comparison_key(relative_path: Path, renames: list[tuple[str, str]]) -> str:
    """Return the matching key of a file: renames applied, dates replaced, forward slashes."""
    key = relative_path.as_posix()
    for old_text, new_text in renames:
        key = key.replace(old_text, new_text)
    return DATE_PATTERN.sub("<date>", key)


def get_files_by_key(folder: Path, renames: list[tuple[str, str]]) -> dict[str, Path]:
    """Return every file below folder, keyed by its comparison key."""
    return {
        get_comparison_key(path.relative_to(folder), renames): path
        for path in sorted(folder.rglob("*")) if path.is_file()
    }


def get_array_differences(name: str, reference: np.ndarray, new: np.ndarray, rtol: float) -> list[str]:
    """Return a description of the difference between two arrays, or an empty list."""
    if reference.shape != new.shape:
        return [f"{name}: shape {reference.shape} -> {new.shape}"]
    if reference.dtype.kind in "fc" or new.dtype.kind in "fc":
        equal = np.isclose(reference, new, rtol=rtol, atol=0.0, equal_nan=True)
    else:
        equal = reference == new
    if equal.all():
        return []
    n_different = int((~equal).sum())
    message = f"{name}: {n_different} of {equal.size} values differ"
    if reference.dtype.kind in "fc":
        max_abs = float(np.nanmax(np.abs(reference.astype(float) - new.astype(float))))
        message += f" (max abs difference {max_abs:.6g})"
    return [message]


def compare_netcdf(reference_path: Path, new_path: Path, rtol: float, variable_renames: dict[str, str]) -> list[str]:
    """Compare variables, coordinates and dataset attributes of two NetCDF files.

    variable_renames maps reference variable names to their new names.
    """
    with xr.open_dataset(reference_path, decode_timedelta=False) as reference_file, \
            xr.open_dataset(new_path, decode_timedelta=False) as new:
        reference = reference_file.rename(
            {old: new_name for old, new_name in variable_renames.items() if old in reference_file.variables})
        differences = []
        if set(reference.variables) != set(new.variables):
            differences.append(f"variables {sorted(reference.variables)} -> {sorted(new.variables)}")
        for name in sorted(set(reference.variables) & set(new.variables)):
            if reference[name].dims != new[name].dims:
                differences.append(f"{name}: dims {reference[name].dims} -> {new[name].dims}")
                continue
            differences += get_array_differences(name, reference[name].values, new[name].values, rtol)
        for attr in sorted((set(reference.attrs) | set(new.attrs)) - DATASET_ATTRS_IGNORED):
            if str(reference.attrs.get(attr)) != str(new.attrs.get(attr)):
                differences.append(f"attribute {attr}: {reference.attrs.get(attr)} -> {new.attrs.get(attr)}")
        return differences


def compare_geotiff(reference_path: Path, new_path: Path, rtol: float) -> list[str]:
    """Compare grid (CRS, transform) and band values of two GeoTIFFs."""
    with rasterio.open(reference_path) as reference, rasterio.open(new_path) as new:
        differences = []
        if reference.crs != new.crs:
            differences.append(f"crs {reference.crs} -> {new.crs}")
        if reference.transform != new.transform:
            differences.append(f"transform {tuple(reference.transform)} -> {tuple(new.transform)}")
        differences += get_array_differences("bands", reference.read(), new.read(), rtol)
        return differences


def compare_tables(reference: pd.DataFrame, new: pd.DataFrame, rtol: float, name: str = "table") -> list[str]:
    """Compare columns and values of two tables (numeric columns with tolerance)."""
    if list(reference.columns) != list(new.columns):
        return [f"{name}: columns differ ({len(reference.columns)} -> {len(new.columns)}): "
                f"removed {sorted(set(map(str, reference.columns)) - set(map(str, new.columns)))[:10]}, "
                f"added {sorted(set(map(str, new.columns)) - set(map(str, reference.columns)))[:10]}"]
    if len(reference) != len(new):
        return [f"{name}: rows {len(reference)} -> {len(new)}"]
    differences = []
    for column in reference.columns:
        reference_values = reference[column].to_numpy()
        new_values = new[column].to_numpy()
        if pd.api.types.is_numeric_dtype(reference[column]) and pd.api.types.is_numeric_dtype(new[column]):
            differences += get_array_differences(f"{name}[{column}]", reference_values.astype(float),
                                                 new_values.astype(float), rtol)
        elif not reference[column].astype(str).equals(new[column].astype(str)):
            differences.append(f"{name}[{column}]: text values differ")
    return differences


def compare_geojson(reference_path: Path, new_path: Path, rtol: float) -> list[str]:
    """Compare attribute columns and point coordinates of two GeoJSON files."""
    reference = gpd.read_file(reference_path)
    new = gpd.read_file(new_path)
    differences = compare_tables(pd.DataFrame(reference.drop(columns="geometry")),
                                 pd.DataFrame(new.drop(columns="geometry")), rtol, "attributes")
    if len(reference) == len(new):
        differences += get_array_differences("x", reference.geometry.x.to_numpy(), new.geometry.x.to_numpy(), rtol)
        differences += get_array_differences("y", reference.geometry.y.to_numpy(), new.geometry.y.to_numpy(), rtol)
    return differences


def compare_excel(reference_path: Path, new_path: Path, rtol: float) -> list[str]:
    """Compare every sheet of two Excel files."""
    reference = pd.read_excel(reference_path, sheet_name=None)
    new = pd.read_excel(new_path, sheet_name=None)
    if list(reference) != list(new):
        return [f"sheets {list(reference)} -> {list(new)}"]
    differences = []
    for sheet in reference:
        differences += compare_tables(reference[sheet], new[sheet], rtol, f"sheet {sheet}")
    return differences


def compare_file(reference_path: Path, new_path: Path, rtol: float, variable_renames: dict[str, str]) -> list[str]:
    """Compare two files of the same type; files of other types only need to exist."""
    suffix = reference_path.suffix.lower()
    if suffix == ".nc":
        return compare_netcdf(reference_path, new_path, rtol, variable_renames)
    if suffix in (".tif", ".tiff"):
        return compare_geotiff(reference_path, new_path, rtol)
    if suffix == ".csv":
        return compare_tables(pd.read_csv(reference_path), pd.read_csv(new_path), rtol)
    if suffix == ".geojson":
        return compare_geojson(reference_path, new_path, rtol)
    if suffix == ".xlsx":
        return compare_excel(reference_path, new_path, rtol)
    return []


def compare_folders(reference_dir: Path, new_dir: Path, renames: list[tuple[str, str]],
                    rtol: float, variable_renames: dict[str, str]) -> list[FileComparison]:
    """Compare all files of two output folders; missing and extra files count as differences."""
    reference_files = get_files_by_key(reference_dir, renames)
    new_files = get_files_by_key(new_dir, [])
    results = []
    for key in sorted(set(reference_files) | set(new_files)):
        if key not in new_files:
            results.append(FileComparison(key, ["missing in the new run"]))
        elif key not in reference_files:
            results.append(FileComparison(key, ["not in the reference"]))
        else:
            results.append(FileComparison(key, compare_file(reference_files[key], new_files[key], rtol,
                                                                variable_renames)))
    return results


def log_results(results: list[FileComparison]) -> None:
    """Log one line per identical file and the differences of every other file."""
    for result in results:
        if result.differences:
            log.error(f"DIFFERS  {result.relative_path}")
            for difference in result.differences:
                log.error(f"         {difference}")
        else:
            log.info(f"same     {result.relative_path}")
    n_different = sum(bool(result.differences) for result in results)
    log.info(f"{len(results) - n_different} of {len(results)} files identical")


def parse_rename(text: str) -> tuple[str, str]:
    """Parse 'old_text=new_text' into a pair."""
    old_text, separator, new_text = text.partition("=")
    if not separator:
        raise argparse.ArgumentTypeError(f"Expected old_text=new_text, got '{text}'")
    return old_text, new_text


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s - %(message)s")
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reference_dir", type=Path)
    parser.add_argument("new_dir", type=Path)
    parser.add_argument("--rename", type=parse_rename, action="append", default=[],
                        help="Text in reference paths replaced before matching, e.g. node_dict_=node_profiles_")
    parser.add_argument("--rename-variable", type=parse_rename, action="append", default=[],
                        help="NetCDF variable of the reference renamed before comparing, e.g. wind100m=wind_speed_100m")
    parser.add_argument("--rtol", type=float, default=0.0, help="Relative tolerance for numbers (default exact)")
    args = parser.parse_args()
    results = compare_folders(args.reference_dir, args.new_dir, args.rename, args.rtol, dict(args.rename_variable))
    log_results(results)
    sys.exit(1 if any(result.differences for result in results) else 0)


if __name__ == "__main__":
    main()
