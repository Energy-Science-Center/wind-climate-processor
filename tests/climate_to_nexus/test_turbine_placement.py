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

    def test_close_sites_in_neighbouring_cells_are_rejected(self):
        # Arrange: the two sites are 499 m apart but on both sides of a 500 m cell border (x = 0)
        cells = np.array([[-1.0, 0.0], [498.0, 0.0], [1500.0, 0.0]])
        cf_values = np.array([0.5, 0.4, 0.3])

        # Act
        placed = WindTurbinePlacement._place_turbines_greedy(cells, cf_values, min_distance=500.0)

        # Assert
        assert placed == [(-1.0, 0.0, 0.5), (1500.0, 0.0, 0.3)]

    def test_diagonal_neighbour_within_the_distance_is_rejected(self):
        # Arrange: 300 m east and 300 m north of the first site: 424 m away, diagonal cell
        cells = np.array([[490.0, 490.0], [790.0, 790.0]])
        cf_values = np.array([0.5, 0.4])

        # Act
        placed = WindTurbinePlacement._place_turbines_greedy(cells, cf_values, min_distance=500.0)

        # Assert
        assert placed == [(490.0, 490.0, 0.5)]
