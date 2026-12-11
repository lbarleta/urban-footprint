"""Observation area definition."""

import json
import logging
import urllib.parse
import urllib.request

import pyproj
import shapely.geometry
import shapely.ops

from .io import load_vector

logger = logging.getLogger(__name__)

NOMINATIM_URL = "https://nominatim.openstreetmap.org/search"
USER_AGENT = "urban-footprint/0.1 (https://github.com/lbarleta/urban-footprint)"


class ObservationArea:
    """A geographic area of interest over which to compute urban footprints.

    The constructor accepts anything :func:`urban_footprint.io.load_vector`
    understands — a file path, a ``GeoDataFrame`` / ``GeoSeries``, a bare
    shapely geometry, or an already-wrapped ``VectorData``. The geometry is
    kept in its native CRS; raster sources reproject it on demand (via
    :meth:`geometry_in`) when clipping, so the raster's CRS is always the
    working CRS of the analysis.

    Alternative constructors:

    - :meth:`from_point` — a circle of ``radius`` meters around a lon/lat.
    - :meth:`from_place` — geocode a place name via OSM Nominatim.

    Args:
        source: Vector input — see :func:`load_vector`.
        name: Identifier for the observation area.
        crs: CRS to assign when ``source`` carries none (e.g., a bare
            shapely geometry).
        index: When the source contains multiple features, positional index
            of the one to use.

    Attributes:
        name (str): Identifier.
        crs (pyproj.CRS): CRS of :attr:`geometry`.
        geometry (shapely.Polygon): The selected polygon, in :attr:`crs`.
    """

    def __init__(self, source, name, *, crs=None, index=0):
        self.name = name

        vector = load_vector(source, crs=crs)
        self.crs = vector.crs
        self.geometry = self._select_polygon(vector, index)
        logger.info("Observation area %r loaded.", name)

    @classmethod
    def from_point(cls, lon, lat, radius=10_000, name=None):
        """Create a circular observation area around a lon/lat point.

        The circle is built in an azimuthal equidistant projection centered
        on the point, so ``radius`` is accurate in meters at any latitude.

        Args:
            lon: Longitude in decimal degrees (WGS84).
            lat: Latitude in decimal degrees (WGS84).
            radius: Circle radius in meters.
            name: Identifier; defaults to the coordinates.
        """
        aeqd = pyproj.CRS.from_proj4(
            f"+proj=aeqd +lat_0={lat} +lon_0={lon} +x_0=0 +y_0=0 "
            "+datum=WGS84 +units=m"
        )
        circle = shapely.geometry.Point(0, 0).buffer(radius)
        return cls(circle, name or f"point_{lat:.4f}_{lon:.4f}", crs=aeqd)

    @classmethod
    def from_place(cls, query, name=None, timeout=30):
        """Create an observation area by geocoding a place name.

        Queries OSM Nominatim for the place boundary polygon. Requires
        network access; results are in EPSG:4326 and reprojected on demand
        when clipping.

        Args:
            query: Free-text place query, e.g. ``"Guadalajara, Mexico"``.
            name: Identifier; defaults to ``query``.
            timeout: HTTP timeout in seconds.

        Raises:
            ValueError: No result, or the result has no polygon boundary
                (use :meth:`from_point` instead).
        """
        params = urllib.parse.urlencode(
            {"q": query, "format": "jsonv2", "polygon_geojson": 1, "limit": 1}
        )
        request = urllib.request.Request(
            f"{NOMINATIM_URL}?{params}", headers={"User-Agent": USER_AGENT}
        )
        logger.info("Geocoding %r via Nominatim...", query)
        with urllib.request.urlopen(request, timeout=timeout) as response:
            results = json.load(response)

        if not results:
            raise ValueError(f"Nominatim returned no result for {query!r}.")
        geometry = shapely.geometry.shape(results[0]["geojson"])
        if geometry.geom_type not in ("Polygon", "MultiPolygon"):
            raise ValueError(
                f"Nominatim returned a {geometry.geom_type} boundary for "
                f"{query!r}; use ObservationArea.from_point() instead."
            )
        logger.info("Resolved %r to %s.", query, results[0].get("display_name"))
        return cls(geometry, name or query, crs="EPSG:4326")

    def geometry_in(self, crs):
        """Return :attr:`geometry` transformed to ``crs`` (no-op if same)."""
        target = pyproj.CRS.from_user_input(crs)
        if self.crs == target:
            return self.geometry
        transformer = pyproj.Transformer.from_crs(self.crs, target, always_xy=True)
        return shapely.ops.transform(transformer.transform, self.geometry)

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
                logger.warning("MultiPolygon detected — using the largest part.")
            geom = max(geom.geoms, key=lambda g: g.area)
        return geom
