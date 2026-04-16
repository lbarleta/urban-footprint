"""Abstract base class for urban footprint extraction methods."""

from abc import ABC, abstractmethod


class BaseFootprint(ABC):
    """Abstract base class for urban footprint extraction methods.

    Subclasses must implement the ``compute()`` method, which should
    set ``self.footprint`` to a shapely geometry representing the
    urban footprint (or ``None`` if no footprint was found).

    To add a new methodology, subclass this and implement ``compute()``::

        class NighttimeFootprint(BaseFootprint):
            def compute(self):
                # your methodology here
                self.footprint = resulting_polygon

    Args:
        name: Name identifier.
        raster_data: Preprocessed raster array (numpy ndarray).
        raster_meta: Raster metadata dictionary (rasterio format).
    """

    def __init__(self, name, raster_data, raster_meta):
        self.name = name
        self.raster_data = raster_data
        self.raster_meta = raster_meta
        self.footprint = None
        self.metrics = {}

    @abstractmethod
    def compute(self):
        """Run the footprint computation.

        Must set ``self.footprint`` to a shapely geometry or ``None``.
        """
        ...

    def calculate_metrics(self):
        """Calculate metrics for the computed footprint.

        Override in subclasses for methodology-specific metrics.
        Does nothing by default.
        """
        pass
