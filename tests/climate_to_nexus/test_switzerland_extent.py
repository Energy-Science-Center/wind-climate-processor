import numpy as np
import pytest
import rasterio
import xarray as xr
from rasterio.transform import from_origin

from climate_to_nexus.switzerland_extent import LatLonBounds, check_same_grid, crop_to_bounds, read_windtopo_bounds


def _grid(lats: list[float], lons: list[float]) -> xr.DataArray:
    return xr.DataArray(np.zeros((len(lats), len(lons))), coords={"lat": lats, "lon": lons}, dims=["lat", "lon"])


BOUNDS = LatLonBounds(lat_min=46.0, lat_max=47.0, lon_min=7.0, lon_max=8.0)


class TestCropToBounds:
    @pytest.mark.parametrize("lats", [[45.5, 46.0, 46.5, 47.0, 47.5], [47.5, 47.0, 46.5, 46.0, 45.5]])
    def test_points_inside_the_bounds_are_kept_for_both_latitude_orders(self, lats):
        # Arrange
        grid = _grid(lats, [6.5, 7.0, 7.5, 8.0, 8.5])

        # Act
        cropped = crop_to_bounds(grid, BOUNDS)

        # Assert
        assert sorted(cropped.lat.values) == [46.0, 46.5, 47.0]
        assert list(cropped.lon.values) == [7.0, 7.5, 8.0]


class TestCheckSameGrid:
    def test_same_coordinates_pass(self):
        # Arrange
        grid = _grid([46.0, 46.5], [7.0, 7.5])

        # Act & Assert: no exception
        check_same_grid(grid, grid.copy(), "test")

    @pytest.mark.parametrize("other_lats, other_lons", [
        ([46.5, 46.0], [7.0, 7.5]),           # latitude in the other order
        ([46.0, 46.5, 47.0], [7.0, 7.5]),     # one more row
        ([46.0, 46.5], [7.0, 7.6]),           # shifted longitude
    ])
    def test_different_coordinates_raise(self, other_lats, other_lons):
        # Arrange
        grid = _grid([46.0, 46.5], [7.0, 7.5])

        # Act & Assert
        with pytest.raises(ValueError):
            check_same_grid(grid, _grid(other_lats, other_lons), "test")


class TestReadWindtopoBounds:
    def test_extent_of_the_tif_plus_the_buffer(self, tmp_path):
        # Arrange: 10 x 20 pixels of 0.1 degree from lon 7.0 / lat 47.0 to the south-east; buffer 0.1 degree
        path = tmp_path / "mask.tif"
        with rasterio.open(path, "w", driver="GTiff", height=10, width=20, count=1, dtype="float32",
                           crs="EPSG:4326", transform=from_origin(7.0, 47.0, 0.1, 0.1)) as target:
            target.write(np.ones((1, 10, 20), dtype="float32"))

        # Act
        bounds = read_windtopo_bounds(path)

        # Assert
        assert bounds.lat_min == pytest.approx(45.9)
        assert bounds.lat_max == pytest.approx(47.1)
        assert bounds.lon_min == pytest.approx(6.9)
        assert bounds.lon_max == pytest.approx(9.1)
