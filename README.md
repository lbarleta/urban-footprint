# urban-footprint

In development: 0.1.0-dev

Python package to generate vector data for contiguously urbanized areas from
satellite-derived rasters. Human settlements often extend beyond
administrative boundaries, so this library uses raster inputs (e.g., built-up
area grids, nighttime lights) to delineate the actual physical extent of cities.

Currently ships with support for the **GHSL** built-up data sources —
`GHSBuiltS` (GHS-BUILT-S R2023A, fetched on demand from the JRC) and
`GHSLRaster` (legacy R2018A local files) — and the **NYU Urban Extent**
methodology (`NyuFootprint`, Angel et al. 2016). Both are extensible: add new
data sources by subclassing `BaseRaster`, and new methodologies by
subclassing `BaseFootprint`.

Sections of the underlying code have been used in Barleta et al. (2020) and
Carrillo & Pérez (2024).

## Installation

Requires Python 3.10+.

```bash
# 1. Clone the repository
git clone <repo-url>
cd urban-footprint

# 2. Create and activate a virtual environment
python -m venv .venv
source .venv/bin/activate   # Linux / macOS
# .venv\Scripts\activate    # Windows

# 3. Install in editable mode
pip install -e .

# 4. (Optional) Install dev tools (pytest, ruff)
pip install -e ".[dev]"
```

## CLI

A thin console entry point wraps the same workflow:

```bash
# Resolve a place, fetch GHS-BUILT-S from the JRC, write footprints
urban-footprint --place "Guadalajara, Mexico" --epochs 1990,2020 --out ./out

# Or a point + radius (no geocoding needed; use = when lon is negative)
urban-footprint --point=-103.35,20.67 --radius 15000 --epochs 2020 --out ./out

# Or local files
urban-footprint --area city.geojson --raster built_s.tif --epochs 1990,2020 --out ./out
```

Pass `-v` for progress logs. Outputs one GeoJSON per epoch
(`{slug}_{epoch}.geojson`, e.g. `guadalajara_mexico_2020.geojson`).

## Quick start

```python
from urban_footprint import GHSBuiltS, ObservationArea, NyuFootprint
from urban_footprint.utils import save_geometry_to_vector

# Resolve the observation area from a place name (OSM Nominatim),
# a point + radius, or a local vector file:
obs = ObservationArea.from_place("Guadalajara, Mexico")
# obs = ObservationArea.from_point(-103.35, 20.67, radius=15_000)
# obs = ObservationArea("path/to/city_boundary.geojson", name="my_city")

# Fetch GHS-BUILT-S tiles covering the area from the JRC (cached in
# ~/.cache/urban-footprint, mosaicked across tile seams), or pass a
# local raster path instead.
ghs = GHSBuiltS.from_area(obs, epochs=(1990, 2020))

# Clip to the observation area, then run source-specific preprocessing
clipped, meta = ghs.clip(obs)
layers = ghs.prepare(clipped)

# Compute the urban footprint for each prepared layer
for label, layer in layers.items():
    fp = NyuFootprint(name=obs.name, raster_data=layer, raster_meta=meta)
    fp.compute()
    if fp.footprint:
        save_geometry_to_vector(
            fp.footprint, fp.raster_meta["crs"], f"footprint_{label}.geojson"
        )
```

See [`notebooks/quickstart.ipynb`](notebooks/quickstart.ipynb) for a full
walkthrough with synthetic data.

## Data ingestion

All external data enters the package through `urban_footprint.io`, which
returns lightweight dataclasses with a uniform `.crs` interface:

```python
from urban_footprint import load_raster, load_vector

raster = load_raster("ghs_built_3857.tif")     # -> RasterData
vector = load_vector("city_boundary.geojson")  # -> VectorData
```

| Input   | Accepted as `source`                                                | CRS policy                                                              |
|---------|---------------------------------------------------------------------|-------------------------------------------------------------------------|
| Raster  | path, `RasterData`                                                  | Any projected CRS (meters); it becomes the working CRS of the analysis. Geographic CRS are rejected. |
| Vector  | path, `GeoDataFrame`, `GeoSeries`, shapely geometry, `VectorData`   | Any valid CRS; kept native and reprojected to the raster CRS at clip time. |

`RasterData` stores only the path and CRS; pixel data is read on demand
inside a context manager (`with src.open() as ds: ...`), so large rasters are
never held open or fully loaded into memory.

`ObservationArea` and `BaseRaster` call these loaders internally, so in most
cases you can just pass a path straight to their constructors.

## Extending

**New data source** — subclass `BaseRaster` and implement `prepare()`. The
contract is: return a `dict[label, ndarray]`. Temporal sources (like GHSL)
return one entry per epoch; single-layer sources return a one-entry dict.

```python
from urban_footprint import BaseRaster

class NighttimeLightRaster(BaseRaster):
    THRESHOLD = 30
    YEAR = 2020

    def prepare(self, clipped_array):
        binary = (clipped_array >= self.THRESHOLD).astype("uint8")
        binary[clipped_array == self.NODATA] = self.NODATA
        return {self.YEAR: binary}
```

**New methodology** — subclass `BaseFootprint` and implement `compute()`,
setting `self.footprint` to a shapely geometry.

```python
from urban_footprint import BaseFootprint

class MyFootprint(BaseFootprint):
    def compute(self):
        ...
        self.footprint = resulting_polygon
```

**Configuring built-in classes** — defaults are class attributes, overridable
per instance:

```python
GHSLRaster(path, reclassification={2014: GHSLRaster.RECLASSIFICATION[2014]})
NyuFootprint(name, data, meta, radius=600, dist_fringe=150)
```


## References

* Angel, S.; Blei, A.M.; Parent, J.; Lamsom-Hall, P.; Galarza Sánchez, N. *Understanding and Measuring Urban Expansion.* In Atlas of Urban Expansion — The 2016 Edition, Volume 1: Areas and Densities; NYU Urban Expansion Program, UN-Habitat, and the Lincoln Institute of Land Policy: New York, NY, USA, 2016.
* Barleta, L.; Carrillo, M.; Frank, Z.; Steiner, E. Ejidos, Urbanization, and the Production of Inequality in Formerly Agricultural Lands, Guadalajara, Mexico, 1975–2020. *Land* 2020, 9, 526. https://doi.org/10.3390/land9120526
* Carrillo, M. J., & Pérez, J. (2024). The Communal Roots of Mexico’s Maquila Industry: Urbanization, Land, and Inequality in Ciudad Juárez, 1960–2000. *Latin American Research Review*, 1–24. https://doi.org/10.1017/lar.2024.35
* Corbane, C.; Florczyk, A.; Pesaresi, M.; Politis, P.; Syrris, V. *GHS Built-Up Grid, Derived from Landsat, Multitemporal (1975-1990-2000-2014), R2018A*; European Commission Joint Research Centre (JRC): Brussels, Belgium, 2018.