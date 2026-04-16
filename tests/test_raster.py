import numpy as np
import pytest
from shapely.geometry import box

from urban_footprint.constants import NODATA
from urban_footprint.datasources import BaseRaster, GHSLRaster

# ---- static helpers ---------------------------------------------------------


def test_reclassify_basic():
    raster = np.array([[[1, 2, 3, 4]]])
    reclass = {0: [1, 2], 1: [3, 4]}
    result = BaseRaster.reclassify(raster, reclass)
    np.testing.assert_array_equal(result, np.array([[[0, 0, 1, 1]]]))


def test_reclassify_preserves_nodata():
    raster = np.array([[[1, NODATA, 3]]])
    result = BaseRaster.reclassify(raster, {0: [1], 1: [3]})
    assert result[0, 0, 1] == NODATA


def test_reclassify_minmax_basic():
    raster = np.array([[0.1, 0.3, 0.6, 0.9]])
    minmax = {
        1: {"min": 0, "max": 0.25},
        2: {"min": 0.25, "max": 0.5},
        3: {"min": 0.5, "max": 1},
    }
    result = BaseRaster.reclassify_minmax(raster, minmax)
    np.testing.assert_array_equal(result, np.array([[1, 2, 3, 3]]))


# ---- abstract contract ------------------------------------------------------


def test_base_raster_is_abstract(ghsl_raster_path):
    with pytest.raises(TypeError):
        BaseRaster(ghsl_raster_path)


def test_custom_single_layer_raster(ghsl_raster_path):
    """A non-temporal source returns a one-entry dict from prepare()."""

    class SingleLayerRaster(BaseRaster):
        LABEL = "snapshot"

        def prepare(self, clipped_array):
            return {self.LABEL: clipped_array}

    r = SingleLayerRaster(ghsl_raster_path)
    arr, _ = r.clip(box(5000, 5000, 35000, 35000), buffer=0)
    out = r.prepare(arr)
    assert list(out.keys()) == ["snapshot"]
    assert out["snapshot"].ndim == 3


# ---- GHSL implementation ----------------------------------------------------


def test_ghsl_prepare_splits_epochs(ghsl_raster_path):
    r = GHSLRaster(ghsl_raster_path)
    arr, _ = r.clip(box(5000, 5000, 35000, 35000), buffer=0)
    out = r.prepare(arr)
    # default reclassification covers four epochs
    assert set(out.keys()) == {1975, 1990, 2000, 2014}
    # each output is binary built/not-built (plus nodata at the clip mask edges)
    for layer in out.values():
        assert set(np.unique(layer)).issubset({0, 1, NODATA})


def test_ghsl_reclassification_override(ghsl_raster_path):
    custom = {2000: {"built": [4, 5, 6], "not_built": [2, 3]}}
    r = GHSLRaster(ghsl_raster_path, reclassification=custom)
    arr, _ = r.clip(box(5000, 5000, 35000, 35000), buffer=0)
    out = r.prepare(arr)
    assert list(out.keys()) == [2000]
