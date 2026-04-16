"""Observation area definition and raster preprocessing."""

import logging

import pyproj
from shapely.ops import transform

from .constants import STANDARD_BUFFER, STANDARD_CRS

logger = logging.getLogger(__name__)


class ObservationArea:
    """Defines a geographic observation area and preprocesses raster data within it.

    Args:
        polygon: A shapely Polygon or MultiPolygon geometry.
        name: Name identifier for the observation area.
        orig_crs: Original CRS of the polygon (if different from STANDARD_CRS).
    """

    def __init__(self, polygon, name, orig_crs=None):
        self.name = name
        self.raster_data = None
        self.raster_meta = None
        self.processed_rasters = None

        logger.info("Loading observation area...")

        if not polygon.is_valid:
            raise ValueError("Invalid polygon geometry.")

        # Handle MultiPolygon by taking the first polygon
        if polygon.geom_type == "MultiPolygon":
            if len(polygon.geoms) > 1:
                logger.warning("MultiPolygon detected — using only the first Polygon.")
            polygon = polygon.geoms[0]

        # Reproject if needed
        if orig_crs and orig_crs != STANDARD_CRS:
            logger.info("Reprojecting to standard CRS...")
            project = pyproj.Transformer.from_proj(orig_crs, STANDARD_CRS)
            self.geometry = transform(project.transform, polygon)
        else:
            self.geometry = polygon

        logger.info("Observation area loaded successfully.")

    def process_raster(self, raster, buffer=STANDARD_BUFFER):
        """Clip the raster to this observation area and run source-specific preprocessing.

        Delegates clipping to ``raster.clip()`` and preprocessing to
        ``raster.prepare()``, so source-specific logic stays on the raster class.

        Args:
            raster: A ``BaseRaster`` subclass instance.
            buffer: Buffer distance in meters around the observation area.
        """
        self.raster_data, self.raster_meta = raster.clip(self.geometry, buffer=buffer)
        self.processed_rasters = raster.prepare(self.raster_data)
        logger.info("Raster pre-processed.")
