from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from tools.compare_small_outputs import compare_folders, get_array_differences, get_comparison_key


class TestGetComparisonKey:
    def test_date_in_file_name_is_ignored(self):
        # Act
        key = get_comparison_key(Path("validation/summary_all_datasets_2026-10-23.xlsx"), [])

        # Assert
        assert key == "validation/summary_all_datasets_<date>.xlsx"

    def test_rename_is_applied_before_matching(self):
        # Act
        key = get_comparison_key(Path("wind_node_nc/node_dict_base_rcp26.nc"), [("node_dict_", "node_profiles_")])

        # Assert
        assert key == "wind_node_nc/node_profiles_base_rcp26.nc"


class TestGetArrayDifferences:
    def test_equal_arrays_with_nan_give_no_difference(self):
        # Act
        differences = get_array_differences("x", np.array([1.0, np.nan]), np.array([1.0, np.nan]), rtol=0.0)

        # Assert
        assert differences == []

    def test_changed_value_is_reported(self):
        # Act
        differences = get_array_differences("x", np.array([1.0, 2.0]), np.array([1.0, 2.5]), rtol=0.0)

        # Assert
        assert differences == ["x: 1 of 2 values differ (max abs difference 0.5)"]

    def test_change_within_tolerance_is_accepted(self):
        # Act
        differences = get_array_differences("x", np.array([100.0]), np.array([100.001]), rtol=1e-4)

        # Assert
        assert differences == []


class TestCompareFolders:
    @staticmethod
    def _write_outputs(folder: Path, profile_value: float, date: str) -> None:
        (folder / "nc").mkdir(parents=True)
        xr.Dataset({"P": ("node", [profile_value])}, coords={"node": ["N1"]}).to_netcdf(folder / "nc" / "node.nc")
        pd.DataFrame({"name": ["a"], "value": [1.0]}).to_csv(folder / f"summary_{date}.csv", index=False)

    def test_identical_outputs_of_two_days_match(self, tmp_path):
        # Arrange
        self._write_outputs(tmp_path / "reference", 4.7, "2026-10-01")
        self._write_outputs(tmp_path / "new", 4.7, "2026-10-23")

        # Act
        results = compare_folders(tmp_path / "reference", tmp_path / "new", [], rtol=0.0, variable_renames={})

        # Assert
        assert [result.differences for result in results] == [[], []]

    def test_changed_value_and_missing_file_are_found(self, tmp_path):
        # Arrange
        self._write_outputs(tmp_path / "reference", 4.7, "2026-10-01")
        self._write_outputs(tmp_path / "new", 9.4, "2026-10-23")
        (tmp_path / "new" / f"summary_2026-10-23.csv").unlink()

        # Act
        results = compare_folders(tmp_path / "reference", tmp_path / "new", [], rtol=0.0, variable_renames={})

        # Assert
        differences = {result.relative_path: result.differences for result in results}
        assert differences["nc/node.nc"] == ["P: 1 of 1 values differ (max abs difference 4.7)"]
        assert differences["summary_<date>.csv"] == ["missing in the new run"]

    def test_renamed_variable_is_matched(self, tmp_path):
        # Arrange: the reference calls the variable P, the new run capacity
        (tmp_path / "reference").mkdir()
        (tmp_path / "new").mkdir()
        xr.Dataset({"P": ("node", [4.7])}).to_netcdf(tmp_path / "reference" / "node.nc")
        xr.Dataset({"capacity": ("node", [4.7])}).to_netcdf(tmp_path / "new" / "node.nc")

        # Act
        results = compare_folders(tmp_path / "reference", tmp_path / "new", [], rtol=0.0,
                                  variable_renames={"P": "capacity"})

        # Assert
        assert results[0].differences == []
