"""Minimal command-line interface for urban-footprint."""

from __future__ import annotations

import argparse
import logging
import re
import sys
from pathlib import Path

from .datasources import GHSBuiltS
from .methods import NyuFootprint
from .observation import ObservationArea
from .utils import save_vector


def _slugify(name: str) -> str:
    """Turn a display name into a filesystem-safe slug."""
    slug = re.sub(r"[^A-Za-z0-9]+", "_", name.lower()).strip("_")
    return slug or "footprint"


def _parse_epochs(value: str) -> tuple[int, ...]:
    try:
        epochs = tuple(int(part.strip()) for part in value.split(",") if part.strip())
    except ValueError as e:
        raise argparse.ArgumentTypeError(
            f"epochs must be comma-separated integers, got {value!r}"
        ) from e
    if not epochs:
        raise argparse.ArgumentTypeError("at least one epoch is required")
    return epochs


def _parse_point(value: str) -> tuple[float, float]:
    parts = [p.strip() for p in value.split(",")]
    if len(parts) != 2:
        raise argparse.ArgumentTypeError(
            f"point must be LON,LAT (e.g. -103.35,20.67), got {value!r}"
        )
    try:
        return float(parts[0]), float(parts[1])
    except ValueError as e:
        raise argparse.ArgumentTypeError(
            f"point must be LON,LAT floats, got {value!r}"
        ) from e


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="urban-footprint",
        description="Delineate contiguous urban footprints from raster data.",
    )

    area = p.add_mutually_exclusive_group(required=True)
    area.add_argument(
        "--place",
        metavar="NAME",
        help="geocode a place name via OSM Nominatim (e.g. 'Guadalajara, Mexico')",
    )
    area.add_argument(
        "--point",
        type=_parse_point,
        metavar="LON,LAT",
        help="center of a circular observation area "
        "(use --point=LON,LAT when longitude is negative)",
    )
    area.add_argument(
        "--area",
        metavar="PATH",
        help="path to a local vector file (GeoJSON, Shapefile, …)",
    )

    p.add_argument(
        "--radius",
        type=float,
        default=15_000,
        metavar="M",
        help="radius in meters for --point (default: 15000)",
    )
    p.add_argument(
        "--name",
        default=None,
        help="identifier for the observation area (defaults to place / point / stem)",
    )

    p.add_argument(
        "--raster",
        metavar="PATH",
        help="local multi-band GHS-BUILT-S GeoTIFF "
        "(default: fetch matching tiles from the JRC)",
    )

    p.add_argument(
        "--epochs",
        type=_parse_epochs,
        default=GHSBuiltS.DEFAULT_EPOCHS,
        metavar="Y,Y,…",
        help=f"comma-separated epochs (default: {','.join(map(str, GHSBuiltS.DEFAULT_EPOCHS))})",
    )
    p.add_argument(
        "--out",
        type=Path,
        default=Path("."),
        metavar="DIR",
        help="output directory for footprint GeoJSON files (default: .)",
    )
    p.add_argument(
        "-v", "--verbose",
        action="store_true",
        help="enable INFO logging",
    )
    return p


def _resolve_area(args) -> ObservationArea:
    if args.place:
        return ObservationArea.from_place(args.place, name=args.name)
    if args.point:
        lon, lat = args.point
        return ObservationArea.from_point(lon, lat, radius=args.radius, name=args.name)
    name = args.name or Path(args.area).stem
    return ObservationArea(args.area, name=name)


def _resolve_source(args, area: ObservationArea) -> GHSBuiltS:
    if args.raster:
        return GHSBuiltS(args.raster, epochs=args.epochs)
    return GHSBuiltS.from_area(area, epochs=args.epochs)


def run(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s: %(message)s",
    )

    area = _resolve_area(args)
    source = _resolve_source(args, area)

    args.out.mkdir(parents=True, exist_ok=True)
    clipped, meta = source.clip(area)
    layers = source.prepare(clipped)

    written = 0
    for epoch, layer in layers.items():
        fp = NyuFootprint(name=area.name, raster_data=layer, raster_meta=meta)
        fp.compute()
        if not fp.footprint:
            print(f"{epoch}: no footprint found", file=sys.stderr)
            continue
        out_path = args.out / f"{_slugify(area.name)}_{epoch}.geojson"
        bands = fp.bands()
        save_vector(bands, out_path)
        print(
            f"{epoch}: {fp.footprint.area / 1e6:.1f} km² "
            f"(urban {fp.metrics.get('urban_area_ha', 0):.0f} ha, "
            f"suburban {fp.metrics.get('suburban_area_ha', 0):.0f} ha; "
            f"classes: {', '.join(bands['class'].tolist())}) "
            f"→ {out_path}"
        )
        written += 1

    return 0 if written else 1


def main() -> None:
    sys.exit(run())


if __name__ == "__main__":
    main()
