"""Output and geometry helpers."""

from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
from scipy.optimize import brentq


def buffer_to_area_factor(geometry, factor, rtol=1e-6):
    """Buffer a geometry so its area becomes ``factor`` times the original area.

    Searches for the buffer distance whose resulting area matches the target
    using Brent's root-finding method. Only growth is supported.

    Args:
        geometry: A shapely polygonal geometry with nonzero area.
        factor: Target area as a multiple of the original area (>= 1).
        rtol: Relative tolerance on the buffer distance.

    Returns:
        The buffered shapely geometry.
    """
    if factor < 1:
        raise ValueError(f"factor must be >= 1, got {factor}")

    target = geometry.area * factor

    # Bracket the solution: start from a distance proportional to the
    # geometry's extent and double it until the buffered area overshoots.
    minx, miny, maxx, maxy = geometry.bounds
    upper = 0.1 * ((maxx - minx) + (maxy - miny)) or 1.0
    while geometry.buffer(upper).area < target:
        upper *= 2

    distance = brentq(
        lambda d: geometry.buffer(d).area - target, 0.0, upper, rtol=rtol
    )
    return geometry.buffer(distance)


def save_raster(raster_data, raster_metadata, file):
    """Save a numpy array as a GeoTIFF raster file."""
    raster_data = np.array([raster_data]) if raster_data.ndim == 2 else raster_data
    with rasterio.open(file, "w", **raster_metadata) as dst:
        dst.write(raster_data)


def save_vector(gdf, file):
    """Save a GeoDataFrame to a vector file.

    GeoJSON / JSON outputs are always reprojected to WGS84 (EPSG:4326),
    matching the GeoJSON spec. Other formats keep the GeoDataFrame CRS.
    """
    out = gdf
    if Path(file).suffix.lower() in {".geojson", ".json"}:
        out = gdf.to_crs("EPSG:4326")
    out.to_file(file)


def save_geometry_to_vector(geometry, crs, file):
    """Save a shapely geometry to a vector file.

    Convenience wrapper around :func:`save_vector` for a single geometry.
    """
    save_vector(gpd.GeoDataFrame(geometry=[geometry], crs=crs), file)
