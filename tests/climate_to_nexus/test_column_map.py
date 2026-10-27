import pandas as pd
import pytest

from climate_to_nexus.column_map import _resolve_pmin, apply_db_format_gens


class TestResolvePmin:
    def test_only_column_with_data_becomes_pmin(self):
        # Arrange
        gens = pd.DataFrame({"Pmin (MW)": [0, 0], "Pmin_database (MW)": [1.5, 2.0]})

        # Act
        result = _resolve_pmin(gens)

        # Assert
        assert list(result.columns) == ["Pmin"]
        assert list(result["Pmin"]) == [1.5, 2.0]

    def test_without_data_the_first_candidate_becomes_pmin_filled_with_zero(self):
        # Arrange
        gens = pd.DataFrame({"Pmin (MW)": [None, 0.0], "Pmin_database (MW)": [0.0, 0.0]})

        # Act
        result = _resolve_pmin(gens)

        # Assert
        assert list(result.columns) == ["Pmin"]
        assert list(result["Pmin"]) == [0.0, 0.0]

    def test_existing_pmin_is_kept(self):
        # Arrange
        gens = pd.DataFrame({"Pmin": [3.0]})

        # Act
        result = _resolve_pmin(gens)

        # Assert
        assert list(result["Pmin"]) == [3.0]

    def test_two_columns_with_data_raise(self):
        # Arrange
        gens = pd.DataFrame({"Pmin (MW)": [1.0], "Pmin_database (MW)": [2.0]})

        # Act & Assert
        with pytest.raises(ValueError):
            _resolve_pmin(gens)

    def test_no_pmin_column_raises(self):
        # Arrange
        gens = pd.DataFrame({"any_other_column": [1.0]})

        # Act & Assert
        with pytest.raises(ValueError):
            _resolve_pmin(gens)


class TestApplyDbFormatGens:
    def test_database_columns_first_then_separator_then_extra_columns_with_data(self):
        # Arrange
        gens = pd.DataFrame({
            "any_extra_column": ["x"],
            "P_gen_max in 2015 (MW)": [4.7],
            "Gen_ID": ["CH_RES_Wind_Cd1_cat2_N1"],
            "Pmin (MW)": [0.0],
            "empty_extra_column": [None],
            "IC lookup": ["WindOn"],  # always dropped
        })

        # Act
        result = apply_db_format_gens(gens)

        # Assert
        assert list(result.columns) == ["GenName", "Pmax", "Pmin", "", "cols right not uploaded ->",
                                        "any_extra_column"]
        assert result.loc[0, "Pmax"] == 4.7

    def test_umlauts_are_written_out(self):
        # Arrange
        gens = pd.DataFrame({"Gen_ID": ["Zürich"], "Pmin (MW)": [0.0]})

        # Act
        result = apply_db_format_gens(gens)

        # Assert
        assert result.loc[0, "GenName"] == "Zuerich"
