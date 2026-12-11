"""Abstract base class for raster data sources."""

import logging
from abc import ABC, abstractmethod

import numpy as np
import rasterio.mask
import shapely.geometry

from ..constants import NODATA, STANDARD_BUFFER
from ..io import load_raster

logger = logging.getLogger(__name__)


class BaseRaster(ABC):
    """Abstract base class for raster data sources.

    Handles loading (via :func:`urban_footprint.io.load_raster`) and clipping.
    Subclasses implement ``prepare()`` to apply source-specific preprocessing
    (reclassification, splitting multi-epoch bands, normalization, etc.) and
    produce one or more labeled arrays ready for footprint computation.

    The ``prepare()`` contract is intentionally agnostic about temporal
    structure: sources with a temporal dimension (e.g., GHSL multi-epoch
    built-up grids) return one entry per epoch; single-layer sources
    return a one-entry dict. Downstream code always iterates over
    ``processed_rasters.items()`` regardless.

    To add a new data source, subclass and implement ``prepare()``::

        class NighttimeLightRaster(BaseRaster):
            YEAR = 2020

            def prepare(self, clipped_array):
                # single-epoch source -> one-entry dict
                return {self.YEAR: clipped_array}

    Args:
        source: Anything accepted by :func:`load_raster` — a path to a
            raster file or an already-validated ``RasterSource``.
    """

    #: Nodata fill value used when clipping/reclassifying. Override per-source
    #: if the underlying dataset uses a different sentinel.
    NODATA = NODATA

    def __init__(self, source):
        self.source = load_raster(source)

    def clip(self, geometry, buffer=STANDARD_BUFFER):
        """Clip the raster to a geometry (with optional buffer in meters).

        Accepts an :class:`~urban_footprint.observation.ObservationArea`
        (reprojected to the raster CRS automatically) or a bare shapely
        geometry, which is assumed to already be in the raster CRS. The
        buffer is applied in the raster CRS, in meters.

        Opens the underlying file for the duration of the mask operation
        only — no dataset handle is held between calls.

        Returns:
            tuple[ndarray, dict]: (clipped array of shape (bands, h, w),
            rasterio-style metadata dict).
        """
        if hasattr(geometry, "geometry_in"):  # ObservationArea
            geometry = geometry.geometry_in(self.source.crs)
        with self.source.open() as dataset:
            out_image, out_transform = rasterio.mask.mask(
                dataset,
                [shapely.geometry.mapping(geometry.buffer(buffer))],
                crop=True,
                nodata=self.NODATA,
            )
            out_meta = dict(dataset.meta)
        out_meta.update({
            "driver": "GTiff",
            "height": out_image.shape[1],
            "width": out_image.shape[2],
            "transform": out_transform,
            "nodata": self.NODATA,
        })
        return out_image, out_meta

    @abstractmethod
    def prepare(self, clipped_array):
        """Source-specific preprocessing.

        Args:
            clipped_array: Result of ``clip()`` — a numpy array of shape
                (bands, height, width).

        Returns:
            dict[Any, ndarray]: Mapping from a label (year, band name, etc.)
            to a prepared array ready for footprint computation. Sources
            without a temporal/multi-band dimension must still return a
            single-entry dict.
        """
        ...

    @staticmethod
    def reclassify(raster, reclass_dict, nodata=NODATA):
        """Reclassify raster values according to ``{new: [old, ...]}``."""
        reclassified = np.full_like(raster, fill_value=nodata)
        for new_val, old_vals in reclass_dict.items():
            for i in old_vals:
                reclassified = np.where(raster == i, new_val, reclassified)
        return reclassified

    @staticmethod
    def reclassify_minmax(raster, minmax_dict, fill_val=NODATA):
        """Reclassify raster values according to ``{new: {'min': x, 'max': y}}`` ranges."""
        reclassified = np.full_like(raster, fill_value=fill_val)
        for new_val, old_vals in minmax_dict.items():
            cond1 = raster >= old_vals["min"] if old_vals["min"] == 0 else raster > old_vals["min"]
            cond2 = raster <= old_vals["max"]
            reclassified = np.where(cond1 & cond2, new_val, reclassified)
        return reclassified.astype(int)
