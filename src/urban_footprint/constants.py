"""Package-wide constants.

Only values that are genuinely cross-cutting live here. Source- and
method-specific defaults are class attributes on the relevant
``BaseRaster`` / ``BaseFootprint`` subclasses.
"""

import pyproj

STANDARD_BUFFER = 5000  # meters
STANDARD_CRS = pyproj.CRS("epsg:3857")
NODATA = 255
