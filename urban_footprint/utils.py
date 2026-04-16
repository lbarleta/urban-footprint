"""Output helpers for raster and vector data."""

import geopandas as gpd
import numpy as np
import rasterio


def save_raster(raster_data, raster_metadata, file):
    """Save a numpy array as a GeoTIFF raster file."""
    raster_data = np.array([raster_data]) if raster_data.ndim == 2 else raster_data
    with rasterio.open(file, "w", **raster_metadata) as dst:
        dst.write(raster_data)


def save_geometry_to_vector(geometry, crs, file):
    """Save a shapely geometry to a vector file (e.g., GeoJSON)."""
    gpd.GeoSeries.from_wkt(
        [geometry.wkt], name="geometry", crs=crs
    ).to_frame().to_file(file)
