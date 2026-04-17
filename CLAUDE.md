# claude.md

## Project

Produces vectorized urban footprints from raster data


## Key structure

- 'src/urban_footprint/methods': base "method" class + specific implementations for methologies to compute urban footprints
- 'src/urban_footprint/datasources': base "raster data source" class + specific implementations for different data sources
- 'src/urban_footprint/_vendor': external scripts incorporated in the codebase


## Dos and Don'ts

- Trust your gut, but ask clarification questions when necessary
- Don't add dependencies without asking
- Prefer dependencies that are commonly used in Python repos
- Don't break logic in too much in the core/scientific logic of the repo. For example, when implementing a new method, split methods in a way that is easy to understand the method. In auxiliary parts, use SWE best practices and Python conventions

## Tests

- Keep tests minimal
- Only test realistic edge cases