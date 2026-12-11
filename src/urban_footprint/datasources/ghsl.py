"""Global Human Settlement Layer (GHSL) Built-Up raster sources.

Two generations of the GHSL built-up product are supported:

- :class:`GHSLRaster` — legacy GHS-BUILT R2018A multi-epoch encoding
  (one band, pixel value = epoch first built), loaded from a local file.
- :class:`GHSBuiltS` — current GHS-BUILT-S R2023A built-up surface grids
  (m² of built-up per cell, one band per epoch). Can be loaded from a
  local file or fetched directly from the JRC open-data server with
  :meth:`GHSBuiltS.from_area`.
"""

import hashlib
import logging
import os
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import rasterio
import rasterio.merge

from ..constants import NODATA
from .base import BaseRaster

logger = logging.getLogger(__name__)

#: CRS of all JRC-distributed GHSL Mollweide products.
MOLLWEIDE = "ESRI:54009"

# JRC tile schema for Mollweide products: a uniform grid of
# 1,000,000 m tiles with origin (upper-left) at (-18,041,000, 9,000,000).
# Rows count down from the top (R1..R18), columns left to right (C1..C36).
# Tiles over ocean are not published (HTTP 404), and tiles at the data
# edge are cropped, so candidate tiles are nominated from this grid but
# stitched using each tile's own geotransform.
_TILE_SIZE = 1_000_000
_GRID_X0 = -18_041_000
_GRID_Y0 = 9_000_000
_N_ROWS, _N_COLS = 18, 36

_TILE_NAME = "GHS_BUILT_S_E{epoch}_GLOBE_R2023A_54009_{res}_V1_0_R{row}_C{col}"
_TILE_URL = (
    "https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GHSL/"
    "GHS_BUILT_S_GLOBE_R2023A/GHS_BUILT_S_E{epoch}_GLOBE_R2023A_54009_{res}/"
    "V1-0/tiles/{name}.zip"
)

DEFAULT_CACHE_DIR = os.path.expanduser("~/.cache/urban-footprint")


def _tiles_for_bounds(bounds):
    """Nominate (row, col) tiles intersecting ``bounds`` (Mollweide meters)."""
    minx, miny, maxx, maxy = bounds
    first_col = int((minx - _GRID_X0) // _TILE_SIZE) + 1
    last_col = int((maxx - _GRID_X0) // _TILE_SIZE) + 1
    first_row = int((_GRID_Y0 - maxy) // _TILE_SIZE) + 1
    last_row = int((_GRID_Y0 - miny) // _TILE_SIZE) + 1
    return [
        (row, col)
        for row in range(max(first_row, 1), min(last_row, _N_ROWS) + 1)
        for col in range(max(first_col, 1), min(last_col, _N_COLS) + 1)
    ]


def _fetch_tile(epoch, resolution, row, col, cache_dir):
    """Download one tile zip into ``cache_dir`` (if not cached).

    Returns a rasterio-readable ``zip://`` path, or ``None`` when the tile
    is not published (ocean).
    """
    name = _TILE_NAME.format(epoch=epoch, res=resolution, row=row, col=col)
    zip_path = cache_dir / f"{name}.zip"
    if not zip_path.exists():
        url = _TILE_URL.format(epoch=epoch, res=resolution, name=name)
        logger.info("Downloading %s...", url)
        request = urllib.request.Request(url)
        try:
            with urllib.request.urlopen(request) as response:
                partial = zip_path.with_suffix(".part")
                with open(partial, "wb") as f:
                    while chunk := response.read(1 << 20):
                        f.write(chunk)
                os.replace(partial, zip_path)
        except urllib.error.HTTPError as e:
            if e.code == 404:
                logger.info("Tile R%d_C%d not published (ocean) — skipped.", row, col)
                return None
            raise
    return f"zip://{zip_path}!{name}.tif"


class GHSLRaster(BaseRaster):
    """GHS-BUILT multi-epoch raster data.

    Pixel values encode the epoch in which a cell was first built up, so a
    single band carries multiple snapshots in time. ``prepare()`` splits this
    into one binary built/not-built array per epoch.

    The default ``RECLASSIFICATION`` matches GHS-BUILT-LAU2STAT R2022A. Override
    it via the ``reclassification`` constructor argument or by subclassing.

    Reference:
        Corbane, C. et al. *GHS Built-Up Grid, Derived from Landsat,
        Multitemporal (1975-1990-2000-2014), R2018A.* JRC, 2018.
    """

    #: Default mapping of epoch -> pixel values for built / not-built.
    RECLASSIFICATION = {
        1975: {"built": [6], "not_built": [2, 3, 4, 5]},
        1990: {"built": [5, 6], "not_built": [2, 3, 4]},
        2000: {"built": [4, 5, 6], "not_built": [2, 3]},
        2014: {"built": [3, 4, 5, 6], "not_built": [2]},
    }

    def __init__(self, source, reclassification=None):
        super().__init__(source)
        self.reclassification = reclassification or self.RECLASSIFICATION

    def prepare(self, clipped_array):
        result = {}
        for year, classes in self.reclassification.items():
            reclass = {
                0: classes["not_built"],
                1: classes["built"],
            }
            result[year] = self.reclassify(clipped_array, reclass, self.NODATA)
        return result


class GHSBuiltS(BaseRaster):
    """GHS-BUILT-S R2023A built-up surface grids (Pesaresi & Politis 2023).

    Pixel values are m² of built-up surface per cell; one band per epoch.
    ``prepare()`` thresholds each band into a binary built/not-built array.

    Use :meth:`from_area` to fetch the data for an observation area
    directly from the JRC open-data server (cached locally), or pass a
    local multi-band GeoTIFF plus the matching ``epochs`` sequence.

    Reference:
        Pesaresi, M.; Politis, P. *GHS-BUILT-S R2023A — GHS built-up
        surface grid, derived from Sentinel2 composite and Landsat,
        multitemporal (1975-2030).* JRC, 2023.
        doi:10.2905/9F06F36F-4B11-47EC-ABB0-4F8B7B1D72EA
    """

    #: Nodata sentinel of the JRC uint16 grids.
    NODATA = 65535

    #: Fraction of a cell's area that must be built for the cell to count
    #: as built-up in the binary layers produced by ``prepare()``.
    BUILT_THRESHOLD = 0.2

    #: Epochs fetched by default (data exists 1975-2030 in 5-year steps).
    DEFAULT_EPOCHS = (1975, 1990, 2005, 2020)

    def __init__(self, source, epochs=DEFAULT_EPOCHS, threshold=None):
        super().__init__(source)
        self.epochs = tuple(epochs)
        self.threshold = threshold or self.BUILT_THRESHOLD
        with self.source.open() as dataset:
            if dataset.count != len(self.epochs):
                raise ValueError(
                    f"Raster has {dataset.count} band(s) but {len(self.epochs)} "
                    "epochs were given; pass epochs matching the bands."
                )
            self._pixel_area = abs(dataset.res[0] * dataset.res[1])

    @classmethod
    def from_area(
        cls,
        area,
        epochs=DEFAULT_EPOCHS,
        resolution=100,
        buffer=10_000,
        threshold=None,
        cache_dir=None,
    ):
        """Fetch GHS-BUILT-S data covering an observation area from the JRC.

        Nominates every tile intersecting the area's bounds plus a generous
        ``buffer`` (so moving-window methods never see a tile seam), downloads
        the missing ones into the cache, and mosaics them into a single
        multi-band GeoTIFF (one band per epoch, Mollweide). Both tiles and
        the mosaic are cached, so repeat calls are offline and instant.

        Args:
            area: An :class:`~urban_footprint.observation.ObservationArea`.
            epochs: Epochs to fetch (5-year steps between 1975 and 2030).
            resolution: Grid resolution in meters (100 or 1000).
            buffer: Margin in meters added around the area's bounds.
            threshold: See :attr:`BUILT_THRESHOLD`.
            cache_dir: Cache location (default ``~/.cache/urban-footprint``).
        """
        cache_dir = Path(cache_dir or DEFAULT_CACHE_DIR)
        cache_dir.mkdir(parents=True, exist_ok=True)

        bounds = area.geometry_in(MOLLWEIDE).buffer(buffer).bounds
        key = hashlib.sha256(
            repr((tuple(round(b) for b in bounds), tuple(epochs), resolution)).encode()
        ).hexdigest()[:12]
        mosaic_path = cache_dir / f"ghs_built_s_{key}.tif"

        if not mosaic_path.exists():
            bands, meta = [], None
            for epoch in epochs:
                tile_paths = [
                    path
                    for row, col in _tiles_for_bounds(bounds)
                    if (path := _fetch_tile(epoch, resolution, row, col, cache_dir))
                ]
                if not tile_paths:
                    raise ValueError(
                        f"No GHS-BUILT-S tiles published for bounds {bounds}."
                    )
                datasets = [rasterio.open(p) for p in tile_paths]
                try:
                    mosaic, transform = rasterio.merge.merge(
                        datasets, bounds=bounds, nodata=cls.NODATA
                    )
                    if meta is None:
                        meta = dict(datasets[0].meta)
                        meta.update(
                            transform=transform,
                            height=mosaic.shape[1],
                            width=mosaic.shape[2],
                            count=len(epochs),
                            nodata=cls.NODATA,
                            driver="GTiff",
                        )
                finally:
                    for dataset in datasets:
                        dataset.close()
                bands.append(mosaic[0])
                logger.info("Epoch %s mosaicked from %d tile(s).", epoch, len(tile_paths))

            with rasterio.open(mosaic_path, "w", **meta) as dst:
                dst.write(np.stack(bands))
            logger.info("Cached mosaic at %s.", mosaic_path)

        return cls(mosaic_path, epochs=epochs, threshold=threshold)

    def prepare(self, clipped_array):
        """Threshold each epoch band into a binary built/not-built array.

        Output arrays are uint8 with the package-wide ``NODATA`` (255)
        sentinel, as expected by the footprint methods.
        """
        cutoff = self.threshold * self._pixel_area
        result = {}
        for i, epoch in enumerate(self.epochs):
            band = clipped_array[i]
            binary = (band >= cutoff).astype("uint8")
            binary[band == self.NODATA] = NODATA
            result[epoch] = binary[np.newaxis]
        return result
