from climate_to_nexus.capacity_factors import get_nc_encoding


class TestGetNcEncoding:
    def test_large_grid_uses_the_default_chunks(self):
        # Act
        encoding = get_nc_encoding({"time": 8760, "lat": 852, "lon": 1319})

        # Assert
        assert encoding["chunksizes"] == (2920, 128, 128)

    def test_chunks_are_clipped_to_a_small_grid(self):
        # Act
        encoding = get_nc_encoding({"time": 8760, "lat": 84, "lon": 72})

        # Assert
        assert encoding["chunksizes"] == (2920, 84, 72)
