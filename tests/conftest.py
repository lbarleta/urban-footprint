from __future__ import annotations

import sys
from pathlib import Path


def pytest_configure() -> None:
    # Allow `pytest` to import the package without requiring an editable install.
    repo_root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(repo_root / "src"))

import tempfile

import numpy as np
import pytest
import rasterio
from rasterio.transform import from_bounds
from shapely.geometry import box


@pytest.fixture
def sample_raster_data():
    """A small 20x20 binary raster with some built-up pixels."""
    data = np.zeros((1, 20, 20), dtype=np.uint8)
    data[0, 5:15, 5:15] = 1  # built-up center
    return data


@pytest.fixture
def sample_raster_meta():
    """Metadata for a 20x20 raster at 1km resolution."""
    return {
        "driver": "GTiff",
        "dtype": "uint8",
        "width": 20,
        "height": 20,
        "count": 1,
        "crs": "EPSG:3857",
        "transform": from_bounds(0, 0, 20000, 20000, 20, 20),
        "nodata": 255,
    }


@pytest.fixture
def sample_polygon():
    """A simple box polygon in EPSG:3857."""
    return box(2000, 2000, 18000, 18000)


@pytest.fixture
def ghsl_raster_path():
    """Path to a small synthetic GHSL-style multi-epoch GeoTIFF."""
    size, extent = 40, 40_000
    data = np.full((1, size, size), fill_value=2, dtype=np.uint8)
    data[0, 14:26, 14:26] = 6  # core: built by 1975
    data[0, 10:30, 10:30][data[0, 10:30, 10:30] == 2] = 5  # ring: built by 1990
    data[0, 6:34, 6:34][data[0, 6:34, 6:34] == 2] = 3  # periphery: built by 2014

    meta = {
        "driver": "GTiff",
        "dtype": "uint8",
        "width": size,
        "height": size,
        "count": 1,
        "crs": "EPSG:3857",
        "transform": from_bounds(0, 0, extent, extent, size, size),
        "nodata": 255,
    }
    tmp = tempfile.NamedTemporaryFile(suffix=".tif", delete=False)
    with rasterio.open(tmp.name, "w", **meta) as dst:
        dst.write(data)
    return tmp.name
