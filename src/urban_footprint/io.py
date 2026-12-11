"""Centralized ingestion of external geospatial data from static files.

Single entry point for bringing raster and vector data into the package.
Responsibilities are intentionally narrow:

- **File handling** — resolve paths and open files via rasterio / geopandas.
- **Basic validation** — a CRS is defined and parseable (projected, for
  rasters); vector geometries are present and valid.
- **Normalization** — wrap the result in :class:`RasterData` /
  :class:`VectorData` so downstream code has a uniform interface regardless
  of how the data was supplied.

Domain-level manipulation (reprojection, feature selection, clipping) lives
in :mod:`urban_footprint.observation` and :mod:`urban_footprint.datasources`.
"""

from __future__ import annotations

import logging
import os
from contextlib import contextmanager
from dataclasses import dataclass, field

import geopandas as gpd
import pyproj
import rasterio
from shapely.geometry.base import BaseGeometry

logger = logging.getLogger(__name__)


# ---- dataclasses -----------------------------------------------------------


@dataclass(frozen=True)
class RasterData:
    """A validated raster data source.

    Holds only the file path and CRS. Pixel data and full metadata are read
    on demand via :meth:`open`, which yields a rasterio dataset and closes it
    on context exit — ``rasterio.open`` is lazy, so this never loads the
    whole array into memory.
    """

    path: str
    crs: pyproj.CRS

    @contextmanager
    def open(self):
        """Context-managed rasterio dataset handle."""
        with rasterio.open(self.path) as dataset:
            yield dataset


@dataclass(frozen=True)
class VectorData:
    """A validated vector data source.

    Wraps a :class:`geopandas.GeoDataFrame` whose CRS and geometries have
    been validated.
    """

    gdf: gpd.GeoDataFrame = field(repr=False)

    @property
    def crs(self) -> pyproj.CRS:
        return self.gdf.crs

    def __len__(self) -> int:
        return len(self.gdf)

    def reproject(self, crs: pyproj.CRS) -> "VectorData":
        """Return a new ``VectorData`` reprojected to ``crs`` (no-op if already there)."""
        target = pyproj.CRS.from_user_input(crs)
        if self.crs == target:
            return self
        logger.info("Reprojecting vector data from %s to %s.", self.crs, target)
        return VectorData(self.gdf.to_crs(target))


# ---- public loaders --------------------------------------------------------


def load_raster(source) -> RasterData:
    """Load and validate a raster data source.

    Args:
        source: A filesystem path (``str`` / ``os.PathLike``) to a raster
            readable by rasterio, or an already-wrapped :class:`RasterData`.

    Returns:
        RasterData: Validated source. The file handle is not retained.

    Raises:
        FileNotFoundError: Path does not exist.
        ValueError: CRS is missing, unparseable, or geographic (lat/lon).
            Methods operate on metric distances and areas, so the raster
            must be in a projected CRS; its CRS becomes the working CRS
            of the analysis.
    """
    if isinstance(source, RasterData):
        return source

    path = _resolve_path(source, kind="Raster")
    logger.info("Loading raster dataset from %s...", path)
    with rasterio.open(path) as dataset:
        crs = dataset.crs

    parsed = _validate_crs(crs, kind="Raster")
    if parsed.is_geographic:
        raise ValueError(
            f"Raster CRS {parsed.to_authority()} is geographic (degrees). "
            "Methods rely on metric distances/areas; provide a raster in a "
            "projected CRS (e.g., Mollweide, UTM)."
        )
    logger.info("Raster loaded successfully.")
    return RasterData(path=path, crs=parsed)


def load_vector(source, crs=None) -> VectorData:
    """Load and validate a vector data source.

    Args:
        source: A filesystem path (``str`` / ``os.PathLike``) to a vector
            file readable by geopandas/fiona, a ``GeoDataFrame`` /
            ``GeoSeries``, a bare shapely geometry (requires ``crs``), or an
            already-wrapped :class:`VectorData`.
        crs: CRS to assign when ``source`` carries none. Ignored otherwise.

    Returns:
        VectorData: Validated source in its native CRS.

    Raises:
        FileNotFoundError: Path does not exist.
        ValueError: CRS is missing/unparseable, no features, or one or more
            geometries are invalid.
    """
    if isinstance(source, VectorData):
        return source

    gdf = _coerce_to_geodataframe(source)
    parsed = _validate_crs(
        gdf.crs if gdf.crs is not None else crs,
        kind="Vector",
    )
    if gdf.crs is None:
        gdf = gdf.set_crs(parsed)
    _validate_geometries(gdf)
    logger.info("Vector data loaded successfully.")
    return VectorData(gdf)


# ---- internal helpers ------------------------------------------------------


def _resolve_path(source, kind: str) -> str:
    path = os.fspath(source)
    if not os.path.exists(path):
        raise FileNotFoundError(f"{kind} file not found: {path}")
    return path


def _coerce_to_geodataframe(source) -> gpd.GeoDataFrame:
    if isinstance(source, gpd.GeoDataFrame):
        return source
    if isinstance(source, gpd.GeoSeries):
        return source.to_frame(name="geometry")
    if isinstance(source, BaseGeometry):
        return gpd.GeoDataFrame(geometry=[source])
    path = _resolve_path(source, kind="Vector")
    logger.info("Loading vector dataset from %s...", path)
    return gpd.read_file(path)


def _validate_crs(crs, *, kind: str) -> pyproj.CRS:
    if crs is None:
        raise ValueError(f"{kind} data has no CRS defined.")
    try:
        return pyproj.CRS.from_user_input(crs)
    except pyproj.exceptions.CRSError as e:
        raise ValueError(f"{kind} data has an invalid CRS: {crs!r}.") from e


def _validate_geometries(gdf: gpd.GeoDataFrame) -> None:
    if gdf.empty:
        raise ValueError("Vector data contains no features.")
    invalid = ~gdf.geometry.is_valid
    if invalid.any():
        idx = gdf.index[invalid].tolist()
        raise ValueError(f"Vector data contains invalid geometries at index {idx}.")
