import geopandas as gpd
from shapely.geometry import MultiPolygon, box

from urban_footprint.constants import STANDARD_CRS
from urban_footprint.io import VectorData
from urban_footprint.observation import ObservationArea


def test_observation_area_from_shapely(sample_polygon):
    obs = ObservationArea(sample_polygon, name="test")
    assert obs.name == "test"
    assert obs.geometry.equals(sample_polygon)
    assert obs.crs == STANDARD_CRS


def test_observation_area_from_vector_data():
    vd = VectorData(gpd.GeoDataFrame(geometry=[box(0, 0, 1, 1)], crs="EPSG:3857"))
    obs = ObservationArea(vd, name="test")
    assert obs.geometry.bounds == (0, 0, 1, 1)


def test_observation_area_reprojects_by_default():
    gdf = gpd.GeoDataFrame(geometry=[box(0, 0, 1, 1)], crs="EPSG:4326")
    obs = ObservationArea(gdf, name="test")
    assert obs.crs == STANDARD_CRS
    assert obs.geometry.bounds[2] > 100  # degrees -> meters


def test_observation_area_reproject_disabled():
    gdf = gpd.GeoDataFrame(geometry=[box(0, 0, 1, 1)], crs="EPSG:4326")
    obs = ObservationArea(gdf, name="test", reproject=False)
    assert obs.crs != STANDARD_CRS
    assert obs.geometry.bounds[2] == 1


def test_observation_area_selects_first_multipolygon_part():
    multi = MultiPolygon([box(0, 0, 100, 100), box(200, 200, 300, 300)])
    obs = ObservationArea(multi, name="test")
    assert obs.geometry.geom_type == "Polygon"


def test_observation_area_selects_feature_by_index():
    gdf = gpd.GeoDataFrame(
        geometry=[box(0, 0, 1, 1), box(10, 10, 20, 20)], crs="EPSG:3857",
    )
    obs = ObservationArea(gdf, name="test", index=1)
    assert obs.geometry.bounds == (10, 10, 20, 20)
