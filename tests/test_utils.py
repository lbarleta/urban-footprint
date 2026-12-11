import pytest
from shapely.geometry import box

from urban_footprint.utils import buffer_to_area_factor


def test_buffer_to_area_factor_hits_target():
    geom = box(0, 0, 100, 100)
    out = buffer_to_area_factor(geom, 1.25)
    assert out.contains(geom)
    assert abs(out.area / geom.area - 1.25) < 1e-3


def test_buffer_to_area_factor_rejects_shrinking():
    with pytest.raises(ValueError):
        buffer_to_area_factor(box(0, 0, 1, 1), 0.8)
