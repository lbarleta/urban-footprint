# CLAUDE.md

## Project

Produces vectorized urban footprints from raster data.

## Key structure

- `src/urban_footprint/methods`: base "method" class + specific implementations for methodologies to compute urban footprints
- `src/urban_footprint/datasources`: base "raster data source" class + specific implementations for different data sources
- `src/urban_footprint/_vendor`: external scripts incorporated in the codebase


## Dos and Don'ts

- Trust your gut, but ask clarification questions when necessary
- Don't add dependencies without asking
- Prefer dependencies that are commonly used in Python repos
- Do not over-fragment core scientific logic. When implementing a new method, structure code so the methodology stays easy to follow. In auxiliary parts, use software engineering best practices and Python conventions.

## Tests

- Keep tests minimal
- Only test realistic edge cases

## Docs

- Currently, the main way to document the project is through sample notebooks in notebooks/
- README file should contain main instructions, but be kept small.