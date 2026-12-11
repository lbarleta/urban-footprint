"""NYU Urban Extent methodology (Angel et al. 2016).

Implements the methodology from the Atlas of Urban Expansion for
delineating urban extent based on built-up area density within a
walking-distance circle.
"""

import logging

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio.features
import shapely.geometry
from scipy.ndimage import generic_filter
from shapely.geometry import Polygon

from ..constants import NODATA
from ..datasources import BaseRaster
from ..utils import buffer_to_area_factor
from .base import BaseFootprint

logger = logging.getLogger(__name__)

# Module-level counter for progress reporting in generic_filter callback
_filter_counter = 0


def _mean_func(values, nodata=NODATA):
    """Mean of an array excluding nodata values (callback for generic_filter)."""
    global _filter_counter

    filtered = np.delete(values, np.where(values == nodata))
    unique = np.unique(filtered)

    _filter_counter += 1
    if _filter_counter % 100000 == 0:
        logger.info("Processed %s pixels", f"{_filter_counter:,}")

    return nodata if len(unique) == 0 else np.mean(filtered)


class NyuFootprint(BaseFootprint):
    """Urban footprint using the NYU Urban Extent method.

    All method parameters are exposed as class attributes (defaults) and
    constructor keyword arguments (per-instance overrides).

    Reference:
        Angel, S.; Blei, A.M.; Parent, J.; Lamsom-Hall, P.;
        Galarza Sanchez, N. "Atlas of Urban Expansion — The 2016 Edition,
        Volume 1: Areas and Densities." NYU Urban Expansion Program,
        UN-Habitat, and the Lincoln Institute of Land Policy, 2016.
    """

    #: Walking-distance circle radius in meters used for the moving window.
    RADIUS = 564

    #: Urbanization-level bins (share of built pixels in the walking circle).
    URBAN_CLASSES = {
        1: {"min": 0, "max": 0.25, "label": "rural"},
        2: {"min": 0.25, "max": 0.5, "label": "suburban"},
        3: {"min": 0.5, "max": 1, "label": "urban"},
    }

    #: Distance in meters defining fringe open space around urban/suburban areas.
    DIST_FRINGE = 100

    #: Maximum size in hectares for a hole to count as captured open space.
    AREA_CAPTURED = 200

    #: Area-proportional buffer factor for the cluster inclusion rule.
    BUFFER_PROP = 1.25

    def __init__(
        self,
        name,
        raster_data,
        raster_meta,
        radius=None,
        urban_classes=None,
        dist_fringe=None,
        area_captured=None,
        buffer_prop=None,
    ):
        super().__init__(name, raster_data, raster_meta)
        self.radius = radius or self.RADIUS
        self.urban_classes = urban_classes or self.URBAN_CLASSES
        self.dist_fringe = dist_fringe or self.DIST_FRINGE
        self.area_captured = area_captured or self.AREA_CAPTURED
        self.buffer_prop = buffer_prop or self.BUFFER_PROP

        self.urbanization_level = None
        self.urban_bands = None
        self.fringe = None
        self.captured = None
        self.final = None

    def compute(self):
        """Run the full NYU Urban Extent method."""
        self.standard_method()

    def standard_method(self):
        """Execute the standard NYU pipeline step by step."""
        self.calculate_urban_level()
        self.categorize_urban_level()
        self.rectify_open_spaces()
        self.rectify_components()

        self.final = pd.concat([
            self.urban_bands,
            self.captured,
            self.fringe,
        ])

        if self.footprint:
            self.calculate_metrics()

    def calculate_urban_level(self):
        """Calculate urbanization level using a circular moving window."""
        global _filter_counter

        raster_resolution = self.raster_meta["transform"][0]
        actual_radius = round(self.radius / raster_resolution)

        logger.info(
            "Actual radius is %d meters (requested %d), given raster resolution.",
            int(actual_radius * raster_resolution),
            self.radius,
        )

        # Build circular kernel
        kernel = np.zeros((2 * actual_radius + 1, 2 * actual_radius + 1))
        y, x = np.ogrid[-actual_radius:actual_radius + 1, -actual_radius:actual_radius + 1]
        mask = x ** 2 + y ** 2 <= actual_radius ** 2
        kernel[mask] = 1

        pixel_count = self.raster_data.shape[1] * self.raster_data.shape[2]
        logger.info(
            "Processing %s pixels. This may take several minutes.",
            f"{pixel_count:,}",
        )

        _filter_counter = 0
        self.urbanization_level = generic_filter(
            self.raster_data[0].astype(float),
            _mean_func,
            footprint=kernel,
        )

    def categorize_urban_level(self):
        """Reclassify urbanization levels into rural/suburban/urban bands."""
        reclassified = BaseRaster.reclassify_minmax(self.urbanization_level, self.urban_classes)

        # Polygonize raster
        features = list(rasterio.features.shapes(
            reclassified,
            mask=reclassified != NODATA,
            transform=self.raster_meta["transform"],
        ))
        collection = [
            (self.urban_classes[f[1]]["label"], shapely.geometry.shape(f[0]))
            for f in features
        ]

        self.urban_bands = gpd.GeoDataFrame(
            collection,
            columns=["class", "geometry"],
            crs=self.raster_meta["crs"],
        )
        self.urban_bands.set_index("class", inplace=True)

        # Exclude 'rural' as it doesn't define a particular urban shape
        if "rural" in self.urban_bands.index:
            self.urban_bands.drop("rural", inplace=True)

    def rectify_open_spaces(self):
        """Identify fringe and captured open spaces."""
        dissolved = self.urban_bands.dissolve()

        # Fringe open spaces
        fringe = (
            dissolved
            .buffer(self.dist_fringe, single_sided=True)
            .difference(dissolved)
        )
        fringe = fringe[~fringe.is_empty].to_frame(name="geometry")
        fringe["class"] = "fringe"
        fringe.set_index("class", inplace=True)
        self.fringe = fringe.explode(index_parts=False).geometry.to_frame()

        # Captured open spaces (small holes)
        holes = dissolved.explode(index_parts=False).interiors.to_list()
        captured = gpd.GeoDataFrame(
            [("captured", Polygon(item)) for sublist in holes for item in sublist],
            columns=["class", "geometry"],
            crs=self.raster_meta["crs"],
        )
        captured = captured[captured.area / 10000 <= self.area_captured]
        captured.set_index("class", inplace=True)
        self.captured = captured[captured.area / 10000 <= self.area_captured]

    def rectify_components(self):
        """Identify the main urban cluster using buffer-inclusion rule."""
        components = (
            pd.concat([self.urban_bands, self.fringe, self.captured])
            .dissolve()
            .explode(index_parts=False)
            .reset_index(drop=True)
        )

        # Buffer each component proportionally to its area
        buffered = components.geometry.apply(
            buffer_to_area_factor, args=[self.buffer_prop]
        )

        if len(components) > 0:
            self.footprint = (
                components[
                    buffered.intersects(
                        components.at[components.area.idxmax(), "geometry"]
                    )
                ].unary_union
            )

    def bands(self):
        """Classified urban / suburban / fringe / captured polygons in the footprint.

        Returns a GeoDataFrame with a ``class`` column, dissolved per class and
        limited to features that intersect the main urban cluster. Call after
        :meth:`compute`.
        """
        if self.footprint is None or self.final is None:
            raise ValueError("bands() requires a successful compute() first.")
        gdf = self.final.reset_index()
        gdf = gdf[gdf.intersects(self.footprint)]
        return gdf.dissolve(by="class").reset_index()[["class", "geometry"]]

    def calculate_metrics(self):
        """Calculate area metrics for the computed footprint."""
        overlap = self.urban_bands[
            self.urban_bands.intersects(self.footprint)
        ].reset_index()

        self.metrics["urban_area_ha"] = round(
            overlap[overlap["class"] == "urban"].area.sum() / 10000, 2
        )
        self.metrics["suburban_area_ha"] = round(
            overlap[overlap["class"] == "suburban"].area.sum() / 10000, 2
        )
        self.metrics["centroid"] = self.footprint.centroid
