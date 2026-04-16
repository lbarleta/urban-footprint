"""Global Human Settlement Layer (GHSL) Built-Up raster source."""

from .base import BaseRaster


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

    def __init__(self, file_path, reclassification=None):
        super().__init__(file_path)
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
