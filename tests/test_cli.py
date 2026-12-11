from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
import rasterio
from rasterio.transform import from_bounds
from shapely.geometry import box

from urban_footprint.cli import _slugify, build_parser, run


@pytest.fixture
def built_s_raster(tmp_path):
    size, extent = 40, 4_000
    data = np.zeros((1, size, size), dtype=np.uint16)
    data[0, 10:30, 10:30] = 8_000
    path = tmp_path / "built.tif"
    with rasterio.open(
        path, "w",
        driver="GTiff", dtype="uint16", width=size, height=size, count=1,
        crs="ESRI:54009", nodata=65535,
        transform=from_bounds(0, 0, extent, extent, size, size),
    ) as dst:
        dst.write(data)
    return path


def test_slugify():
    assert _slugify("Guadalajara, Mexico") == "guadalajara_mexico"
    assert _slugify("point_20.6700_-103.3500") == "point_20_6700_103_3500"
    assert _slugify("São Paulo / BR") == "s_o_paulo_br"
    assert _slugify("  ") == "footprint"


def test_parser_requires_area():
    with pytest.raises(SystemExit):
        build_parser().parse_args([])


def test_parser_place_and_epochs():
    args = build_parser().parse_args(
        ["--place", "Guadalajara, Mexico", "--epochs", "1990,2020", "--out", "/tmp"]
    )
    assert args.place == "Guadalajara, Mexico"
    assert args.epochs == (1990, 2020)
    assert args.out == Path("/tmp")


def test_parser_point():
    # '=' form is required when longitude is negative (argparse would
    # otherwise treat -103.35 as an unknown option)
    args = build_parser().parse_args(["--point=-103.35,20.67", "--radius", "10000"])
    assert args.point == (-103.35, 20.67)
    assert args.radius == 10_000


def test_run_with_local_raster(built_s_raster, tmp_path):
    area = tmp_path / "area.geojson"
    gpd.GeoDataFrame(
        geometry=[box(500, 500, 3500, 3500)], crs="ESRI:54009",
    ).to_file(area)

    out = tmp_path / "out"
    rc = run([
        "--area", str(area),
        "--raster", str(built_s_raster),
        "--epochs", "2020",
        "--name", "demo",
        "--out", str(out),
    ])
    assert rc == 0
    result = gpd.read_file(out / "demo_2020.geojson")
    assert "class" in result.columns
    assert set(result["class"]).issubset({"urban", "suburban", "fringe", "captured"})
    assert result.crs.to_epsg() == 4326
