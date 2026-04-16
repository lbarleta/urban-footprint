import numpy as np
import pytest

from urban_footprint.constants import NODATA
from urban_footprint.footprint.base import BaseFootprint
from urban_footprint.footprint.nyu import NyuFootprint, _mean_func


def test_base_footprint_is_abstract():
    with pytest.raises(TypeError):
        BaseFootprint("test", None, None)


def test_custom_footprint_must_implement_compute():
    class IncompleteFootprint(BaseFootprint):
        pass

    with pytest.raises(TypeError):
        IncompleteFootprint("test", None, None)


def test_custom_footprint_implementation():
    """Demonstrates extending with a custom methodology."""

    class SimpleFootprint(BaseFootprint):
        def compute(self):
            self.footprint = "computed"

    fp = SimpleFootprint("test", np.zeros((1, 5, 5)), {})
    fp.compute()
    assert fp.footprint == "computed"


def test_nyu_footprint_instantiation(sample_raster_data, sample_raster_meta):
    fp = NyuFootprint("test_city", sample_raster_data, sample_raster_meta)
    assert fp.name == "test_city"
    assert fp.footprint is None
    assert fp.metrics == {}
    assert isinstance(fp, BaseFootprint)


def test_nyu_footprint_config_override(sample_raster_data, sample_raster_meta):
    fp = NyuFootprint(
        "test_city",
        sample_raster_data,
        sample_raster_meta,
        radius=1000,
        dist_fringe=50,
    )
    assert fp.radius == 1000
    assert fp.dist_fringe == 50
    # untouched defaults still come from class attributes
    assert fp.area_captured == NyuFootprint.AREA_CAPTURED


def test_nyu_mean_func_excludes_nodata():
    values = np.array([1.0, 0.0, 255.0, 1.0])
    result = _mean_func(values)
    assert abs(result - np.mean([1.0, 0.0, 1.0])) < 1e-6


def test_nyu_mean_func_all_nodata():
    values = np.array([255.0, 255.0])
    assert _mean_func(values) == NODATA
