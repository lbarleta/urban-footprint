"""Batch processing script.

Example usage (update paths before running):
    python run.py
"""

import logging
import pickle
from pathlib import Path

import geopandas as gpd
from slugify import slugify

from urban_footprint import GHSLRaster, NyuFootprint, ObservationArea
from urban_footprint.utils import save_geometry_to_vector

logging.basicConfig(level=logging.INFO)

if __name__ == "__main__":

    ############
    # Settings #
    ############

    base_dir = Path("/")

    # Path to GHS_BUILT raster (must be in EPSG:3857)
    ghs_file = base_dir / "ghs_built_3857.tif"

    # Path to vector file with observation areas
    obs_file = base_dir / "observations_3857.geojson"

    ####################
    # Batch Processing #
    ####################

    ghs_raster = GHSLRaster(ghs_file)
    observations = gpd.read_file(obs_file)

    for i, obs in observations.iterrows():
        city_name = slugify(obs["NAME_MAIN"])
        city_dir = base_dir / "output" / city_name
        city_dir.mkdir(parents=True, exist_ok=True)

        logging.info("Starting %s", obs["NAME_MAIN"])

        obs_area = ObservationArea(polygon=obs.geometry, name=city_name)
        obs_area.process_raster(ghs_raster)

        nyu_footprint = {}
        for label, layer in obs_area.processed_rasters.items():
            nyu_footprint[label] = NyuFootprint(
                name=obs_area.name,
                raster_data=layer,
                raster_meta=obs_area.raster_meta,
            )
            nyu_footprint[label].compute()

            if nyu_footprint[label].footprint:
                save_geometry_to_vector(
                    nyu_footprint[label].footprint,
                    nyu_footprint[label].raster_meta["crs"],
                    city_dir / f"{city_name}_footprint_{label}.geojson",
                )

        with open(city_dir / f"{city_name}_footprint.pkl", "wb") as output:
            pickle.dump(nyu_footprint, output, protocol=pickle.HIGHEST_PROTOCOL)

    logging.info("Done.")
