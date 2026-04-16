from unittest.mock import MagicMock

import pytest
from shapely.geometry import MultiPolygon, box

from urban_footprint.observation import ObservationArea


def test_observation_area_creation(sample_polygon):
    obs = ObservationArea(polygon=sample_polygon, name="test")
    assert obs.name == "test"
    assert obs.geometry is not None


def test_observation_area_multipolygon():
    poly1 = box(0, 0, 100, 100)
    poly2 = box(200, 200, 300, 300)
    multi = MultiPolygon([poly1, poly2])
    obs = ObservationArea(polygon=multi, name="test_multi")
    # Should take only the first polygon
    assert obs.geometry.geom_type == "Polygon"


def test_observation_area_rejects_invalid_polygon():
    mock_poly = MagicMock()
    mock_poly.is_valid = False
    with pytest.raises(ValueError, match="Invalid polygon"):
        ObservationArea(polygon=mock_poly, name="invalid")
