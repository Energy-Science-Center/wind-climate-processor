import numpy as np

from climate_to_nexus.turbine_placement import WindTurbinePlacement


class TestPlaceTurbinesGreedy:
    def test_highest_capacity_factor_first_and_minimum_distance_kept(self):
        # Arrange: coordinates in metres; the first two cells are 100 m apart
        cells = np.array([[0.0, 0.0], [100.0, 0.0], [1000.0, 0.0]])
        cf_values = np.array([0.3, 0.5, 0.2])

        # Act
        placed = WindTurbinePlacement._place_turbines_greedy(cells, cf_values, min_distance=500.0)

        # Assert
        assert placed == [(100.0, 0.0, 0.5), (1000.0, 0.0, 0.2)]

    def test_cells_exactly_at_the_minimum_distance_are_accepted(self):
        # Arrange
        cells = np.array([[0.0, 0.0], [500.0, 0.0]])
        cf_values = np.array([0.4, 0.3])

        # Act
        placed = WindTurbinePlacement._place_turbines_greedy(cells, cf_values, min_distance=500.0)

        # Assert
        assert len(placed) == 2

    def test_no_cells_give_no_turbines(self):
        # Act
        placed = WindTurbinePlacement._place_turbines_greedy(np.empty((0, 2)), np.empty(0), 500.0)

        # Assert
        assert placed == []
