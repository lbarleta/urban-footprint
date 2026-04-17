"""Observation area definition."""

import logging

from .constants import STANDARD_CRS
from .io import load_vector

logger = logging.getLogger(__name__)


class ObservationArea:
    """A geographic area of interest over which to compute urban footprints.

    The constructor accepts anything :func:`urban_footprint.io.load_vector`
    understands — a file path, a ``GeoDataFrame`` / ``GeoSeries``, a bare
    shapely geometry, or an already-wrapped ``VectorData``. File handling,
    CRS checks and geometry-validity checks live in ``io``; this class only
    performs domain-level manipulation:

    - optionally reprojecting the vector to ``STANDARD_CRS``, and
    - selecting a single polygon from the (possibly multi-feature /
      multi-part) input.

    Raster clipping and preparation are invoked directly on the raster
    source (``BaseRaster.clip`` / ``BaseRaster.prepare``), not here.

    Args:
        source: Vector input — see :func:`load_vector`.
        name: Identifier for the observation area.
        crs: CRS to assign when ``source`` carries none (e.g., a bare
            shapely geometry). Defaults to ``STANDARD_CRS``.
        reproject: If True (default), reproject the vector to
            ``STANDARD_CRS`` before extracting the geometry.
        index: When the source contains multiple features, positional index
            of the one to use.

    Attributes:
        name (str): Identifier.
        crs (pyproj.CRS): CRS of :attr:`geometry`.
        geometry (shapely.Polygon): The selected polygon.
    """

    def __init__(self, source, name, *, crs=STANDARD_CRS, reproject=True, index=0):
        self.name = name

        vector = load_vector(source, crs=crs)
        if reproject:
            vector = vector.reproject(STANDARD_CRS)

        self.crs = vector.crs
        self.geometry = self._select_polygon(vector, index)
        logger.info("Observation area %r loaded.", name)

    @staticmethod
    def _select_polygon(vector, index):
        """Reduce a multi-feature / multi-part vector to a single Polygon."""
        if len(vector) > 1:
            logger.warning(
                "Vector source has %d features — using feature at index %d.",
                len(vector), index,
            )
        geom = vector.gdf.geometry.iloc[index]
        if geom.geom_type == "MultiPolygon":
            if len(geom.geoms) > 1:
                logger.warning("MultiPolygon detected — using only the first part.")
            geom = geom.geoms[0]
        return geom
