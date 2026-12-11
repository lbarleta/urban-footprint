import geopandas as gpd
import pytest
from shapely.geometry import box

from urban_footprint.utils import buffer_to_area_factor, save_geometry_to_vector


def test_buffer_to_area_factor_hits_target():
    geom = box(0, 0, 100, 100)
    out = buffer_to_area_factor(geom, 1.25)
    assert out.contains(geom)
    assert abs(out.area / geom.area - 1.25) < 1e-3


def test_buffer_to_area_factor_rejects_shrinking():
    with pytest.raises(ValueError):
        buffer_to_area_factor(box(0, 0, 1, 1), 0.8)


def test_save_geojson_reprojects_to_wgs84(tmp_path):
    # Mollweide coords near Guadalajara (~-103.3°, 20.7°)
    geom = box(-9_950_000, 2_520_000, -9_940_000, 2_530_000)
    path = tmp_path / "footprint.geojson"
    save_geometry_to_vector(geom, "ESRI:54009", path)
    gdf = gpd.read_file(path)
    lon, lat = gdf.geometry.iloc[0].centroid.x, gdf.geometry.iloc[0].centroid.y
    assert -180 <= lon <= 180 and -90 <= lat <= 90
    assert abs(lon - (-103.3)) < 2 and abs(lat - 20.7) < 2
