import io
import json
import math
import urllib.request

import geopandas as gpd
import numpy as np
from shapely.geometry import MultiPolygon, box

from urban_footprint.io import VectorData
from urban_footprint.observation import ObservationArea


def test_observation_area_from_shapely(sample_polygon):
    obs = ObservationArea(sample_polygon, name="test", crs="EPSG:3857")
    assert obs.name == "test"
    assert obs.geometry.equals(sample_polygon)


def test_observation_area_from_vector_data():
    vd = VectorData(gpd.GeoDataFrame(geometry=[box(0, 0, 1, 1)], crs="EPSG:3857"))
    obs = ObservationArea(vd, name="test")
    assert obs.geometry.bounds == (0, 0, 1, 1)


def test_observation_area_keeps_native_crs():
    gdf = gpd.GeoDataFrame(geometry=[box(0, 0, 1, 1)], crs="EPSG:4326")
    obs = ObservationArea(gdf, name="test")
    assert obs.crs.to_epsg() == 4326
    assert obs.geometry.bounds[2] == 1  # untouched degrees


def test_geometry_in_reprojects():
    gdf = gpd.GeoDataFrame(geometry=[box(0, 0, 1, 1)], crs="EPSG:4326")
    obs = ObservationArea(gdf, name="test")
    out = obs.geometry_in("EPSG:3857")
    assert out.bounds[2] > 100  # degrees -> meters
    assert obs.geometry_in("EPSG:4326") is obs.geometry  # no-op


def test_observation_area_selects_largest_multipolygon_part():
    multi = MultiPolygon([box(0, 0, 10, 10), box(200, 200, 300, 300)])
    obs = ObservationArea(multi, name="test", crs="EPSG:3857")
    assert obs.geometry.geom_type == "Polygon"
    assert obs.geometry.bounds == (200, 200, 300, 300)


def test_observation_area_selects_feature_by_index():
    gdf = gpd.GeoDataFrame(
        geometry=[box(0, 0, 1, 1), box(10, 10, 20, 20)], crs="EPSG:3857",
    )
    obs = ObservationArea(gdf, name="test", index=1)
    assert obs.geometry.bounds == (10, 10, 20, 20)


def test_from_point_radius_is_metric():
    obs = ObservationArea.from_point(-103.35, 20.67, radius=10_000)
    area = obs.geometry.area  # AEQD is already in meters
    assert np.isclose(area, math.pi * 10_000**2, rtol=0.01)
    # transforms cleanly to another CRS
    assert obs.geometry_in("EPSG:3857").is_valid


def test_from_place_parses_nominatim_polygon(monkeypatch):
    payload = [{
        "display_name": "Testville",
        "geojson": {
            "type": "Polygon",
            "coordinates": [[[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]]],
        },
    }]

    class FakeResponse(io.BytesIO):
        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    monkeypatch.setattr(
        urllib.request, "urlopen",
        lambda request, timeout=None: FakeResponse(json.dumps(payload).encode()),
    )
    obs = ObservationArea.from_place("Testville")
    assert obs.crs.to_epsg() == 4326
    assert obs.geometry.bounds == (0, 0, 1, 1)
