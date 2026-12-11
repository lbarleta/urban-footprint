import numpy as np
import pytest
import rasterio
from rasterio.transform import from_bounds
from shapely.geometry import box

from urban_footprint.constants import NODATA
from urban_footprint.datasources import BaseRaster, GHSBuiltS, GHSLRaster
from urban_footprint.datasources.ghsl import _tiles_for_bounds
from urban_footprint.observation import ObservationArea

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


# ---- clip with observation area in a different CRS ---------------------------


def test_clip_reprojects_observation_area(ghsl_raster_path):
    # raster is EPSG:3857; observation area in WGS84 degrees
    obs_wgs84 = ObservationArea(box(0.05, 0.05, 0.3, 0.3), name="t", crs="EPSG:4326")
    r = GHSLRaster(ghsl_raster_path)
    arr, meta = r.clip(obs_wgs84, buffer=0)
    assert arr.shape[1] > 0 and arr.shape[2] > 0
    assert meta["crs"] == rasterio.crs.CRS.from_epsg(3857)


# ---- GHS-BUILT-S (R2023A) -----------------------------------------------------


def test_tiles_for_bounds_single_tile():
    # well inside tile R4_C11: x in [-8041000, -7041000], y in [5e6, 6e6]
    assert _tiles_for_bounds((-7_900_000, 5_100_000, -7_800_000, 5_200_000)) == [(4, 11)]


def test_tiles_for_bounds_spanning_tile_seam():
    # straddles the C11/C12 boundary at x = -7,041,000
    tiles = _tiles_for_bounds((-7_100_000, 5_100_000, -6_900_000, 5_200_000))
    assert tiles == [(4, 11), (4, 12)]


@pytest.fixture
def built_s_path(tmp_path):
    """Synthetic 2-band GHS-BUILT-S style raster (uint16 m2 built per cell)."""
    size, extent = 20, 2000  # 100 m resolution
    data = np.zeros((2, size, size), dtype=np.uint16)
    data[0, 8:12, 8:12] = 5000   # epoch A: half-built core
    data[1, 5:15, 5:15] = 9000   # epoch B: larger, denser
    data[:, 0, 0] = 65535        # nodata corner
    meta = {
        "driver": "GTiff", "dtype": "uint16", "width": size, "height": size,
        "count": 2, "crs": "ESRI:54009", "nodata": 65535,
        "transform": from_bounds(0, 0, extent, extent, size, size),
    }
    path = tmp_path / "built_s.tif"
    with rasterio.open(path, "w", **meta) as dst:
        dst.write(data)
    return path


def test_ghs_built_s_prepare_thresholds_epochs(built_s_path):
    r = GHSBuiltS(built_s_path, epochs=(2000, 2020))
    arr, _ = r.clip(box(0, 0, 2000, 2000), buffer=0)
    out = r.prepare(arr)
    assert set(out.keys()) == {2000, 2020}
    # default threshold 0.2 * 10000 m2 = 2000 m2 -> both cores are built
    assert out[2000].sum() - NODATA == 16  # 4x4 core (minus nodata corner)
    assert set(np.unique(out[2020])).issubset({0, 1, NODATA})
    # nodata preserved through thresholding
    assert out[2000][0, 0, 0] == NODATA


def test_ghs_built_s_band_count_mismatch(built_s_path):
    with pytest.raises(ValueError, match="epochs"):
        GHSBuiltS(built_s_path, epochs=(2000,))
