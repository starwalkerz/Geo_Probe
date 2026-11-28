"""
Minimal usage example.

Run from the repository root:

    python examples/basic_snapshot.py
    python examples/basic_snapshot.py --lat 62.2426 --lon 25.7473
"""

from __future__ import annotations

import argparse
import json

from geo_probe import GeoCoordinate, build_geo_snapshot


def main() -> None:
    p = argparse.ArgumentParser(description="Build a neutral geo-probe snapshot.")
    p.add_argument("--lat", type=float, default=-0.4167,
                   help="WGS84 latitude (default: a coffee region in Kenya)")
    p.add_argument("--lon", type=float, default=36.9500,
                   help="WGS84 longitude")
    p.add_argument("--radius-m", type=float, default=500.0)
    p.add_argument("--crop", default="coffee",
                   choices=["generic", "cacao", "coffee"])
    p.add_argument("--no-live", action="store_true",
                   help="skip live STAC queries and COG reads")
    args = p.parse_args()

    coord = GeoCoordinate(args.lat, args.lon, args.radius_m)
    snapshot = build_geo_snapshot(
        coord,
        crop_type=args.crop,
        query_live_stac=not args.no_live,
        extract_cogs=not args.no_live,
    )
    print(json.dumps(snapshot, indent=2))


if __name__ == "__main__":
    main()