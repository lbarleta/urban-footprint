
import geopandas as gpd
import numpy as np
import pytest
import rasterio
from rasterio.transform import from_bounds
from shapely.geometry import Polygon, box

from urban_footprint.constants import STANDARD_CRS
from urban_footprint.io import RasterData, VectorData, load_raster, load_vector

# ---- raster ----------------------------------------------------------------


def _write_raster(path, crs):
    meta = {
        "driver": "GTiff", "dtype": "uint8", "width": 4, "height": 4, "count": 1,
        "crs": crs, "transform": from_bounds(0, 0, 1, 1, 4, 4),
    }
    with rasterio.open(path, "w", **meta) as dst:
        dst.write(np.zeros((1, 4, 4), dtype=np.uint8))


def test_load_raster_from_path(ghsl_raster_path):
    src = load_raster(ghsl_raster_path)
    assert isinstance(src, RasterData)
    assert src.crs == STANDARD_CRS
    assert src.path == ghsl_raster_path


def test_load_raster_passthrough(ghsl_raster_path):
    src = load_raster(ghsl_raster_path)
    assert load_raster(src) is src


def test_raster_data_open_is_context_managed(ghsl_raster_path):
    src = load_raster(ghsl_raster_path)
    with src.open() as ds:
        assert not ds.closed
        assert ds.meta["width"] == 40
    assert ds.closed


def test_load_raster_missing_file():
    with pytest.raises(FileNotFoundError):
        load_raster("/nonexistent/file.tif")


def test_load_raster_rejects_missing_crs(tmp_path):
    path = tmp_path / "nocrs.tif"
    _write_raster(path, crs=None)
    with pytest.raises(ValueError, match="no CRS"):
        load_raster(path)


def test_load_raster_rejects_geographic_crs(tmp_path):
    path = tmp_path / "wgs84.tif"
    _write_raster(path, crs="EPSG:4326")
    with pytest.raises(ValueError, match="geographic"):
        load_raster(path)


def test_load_raster_accepts_any_projected_crs(tmp_path):
    path = tmp_path / "mollweide.tif"
    _write_raster(path, crs="ESRI:54009")
    src = load_raster(path)
    assert src.crs.is_projected


# ---- vector ----------------------------------------------------------------


def test_load_vector_from_file(tmp_path):
    path = tmp_path / "area.geojson"
    gpd.GeoDataFrame(geometry=[box(0, 0, 1, 1)], crs="EPSG:4326").to_file(path)
    src = load_vector(path)
    assert isinstance(src, VectorData)
    assert len(src) == 1


def test_load_vector_from_geodataframe():
    gdf = gpd.GeoDataFrame(geometry=[box(0, 0, 1, 1)], crs="EPSG:3857")
    src = load_vector(gdf)
    assert src.gdf is gdf


def test_load_vector_from_shapely_with_crs():
    src = load_vector(box(0, 0, 1, 1), crs="EPSG:3857")
    assert src.crs == STANDARD_CRS


def test_load_vector_passthrough():
    src = load_vector(box(0, 0, 1, 1), crs="EPSG:3857")
    assert load_vector(src) is src


def test_load_vector_missing_file():
    with pytest.raises(FileNotFoundError):
        load_vector("/nonexistent/file.geojson")


def test_load_vector_rejects_missing_crs():
    gdf = gpd.GeoDataFrame(geometry=[box(0, 0, 1, 1)])
    with pytest.raises(ValueError, match="no CRS"):
        load_vector(gdf)


def test_load_vector_rejects_invalid_crs():
    with pytest.raises(ValueError, match="invalid CRS"):
        load_vector(box(0, 0, 1, 1), crs="not-a-crs")


def test_load_vector_rejects_invalid_geometry():
    bowtie = Polygon([(0, 0), (1, 1), (1, 0), (0, 1), (0, 0)])  # self-intersecting
    with pytest.raises(ValueError, match="invalid geometries"):
        load_vector(bowtie, crs="EPSG:3857")


def test_vector_data_reproject():
    src = load_vector(box(0, 0, 1, 1), crs="EPSG:4326")
    out = src.reproject(STANDARD_CRS)
    assert out.crs == STANDARD_CRS
    assert out.gdf.geometry.iloc[0].bounds[2] > 100  # degrees -> meters


def test_vector_data_reproject_noop():
    src = load_vector(box(0, 0, 1, 1), crs="EPSG:3857")
    assert src.reproject("EPSG:3857") is src
