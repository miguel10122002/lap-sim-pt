#!/usr/bin/env python3
"""Build a clean centreline + curvature profile from OpenStreetMap.

    python scripts/build_track.py --circuit estoril

Writes ``data/<circuit>_centerline.csv`` and prints the diagnostics that tell
you whether the geometry is trustworthy: lap length against the homologated
figure, tightest radius, and how much of the lap is straight.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from lapsim.circuits import CIRCUITS  # noqa: E402
from lapsim.osm import fetch_raceways, find_closed_loops, pick_circuit  # noqa: E402
from lapsim.track import build_track, rotate_to  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--circuit", default="estoril", choices=sorted(CIRCUITS))
    p.add_argument("--ds", type=float, default=1.0, help="resample step, m")
    p.add_argument(
        "--sigma",
        type=float,
        default=0.5,
        help="assumed positional noise of the OSM nodes, m (spline smoothing)",
    )
    p.add_argument(
        "--kappa-filter",
        type=float,
        default=35.0,
        help="Savitzky-Golay window applied to kappa, m (0 disables)",
    )
    p.add_argument(
        "--presample",
        type=float,
        default=8.0,
        help="uniform spacing imposed on the raw polyline before fitting, m",
    )
    p.add_argument(
        "--refetch",
        action="store_true",
        help="re-download from Overpass instead of using the cached extract",
    )
    args = p.parse_args()

    circuit = CIRCUITS[args.circuit]
    raw_path = ROOT / "data" / "raw" / f"{circuit.key}_overpass.json"

    if args.refetch or not raw_path.exists():
        print(f"fetching {circuit.name} from Overpass ...")
        data = fetch_raceways(circuit.bbox)
        raw_path.parent.mkdir(parents=True, exist_ok=True)
        raw_path.write_text(json.dumps(data))
        print(f"  cached -> {raw_path.relative_to(ROOT)}")
    else:
        data = json.loads(raw_path.read_text())
        print(f"using cached extract {raw_path.relative_to(ROOT)} (--refetch to update)")

    n_ways = sum(1 for e in data["elements"] if e.get("type") == "way")
    loops = find_closed_loops(data)
    print(f"  {n_ways} raceway ways -> {len(loops)} closed loop(s)")
    for lp in sorted(loops, key=lambda l: -l.length_m):
        print(f"    {lp.length_m:8.1f} m  {len(lp.way_ids):2d} ways")

    loop = pick_circuit(loops, circuit.length_m)
    print(f"  picked the {loop.length_m:.1f} m loop ({len(loop.way_ids)} ways)")

    track = build_track(
        loop.lat,
        loop.lon,
        labels=loop.point_names,
        ds=args.ds,
        sigma=args.sigma,
        kappa_filter_m=args.kappa_filter,
        presample_m=args.presample,
    )
    if circuit.start_segment:
        track = rotate_to(track, circuit.start_segment)

    # --- diagnostics ---------------------------------------------------------
    err = track.length - circuit.length_m
    radius = track.radius
    straight = np.mean(np.abs(track.kappa) < 1.0 / 400.0) * 100.0

    print()
    print(f"{circuit.name}")
    print(f"  modelled length   {track.length:8.1f} m")
    print(
        f"  homologated       {circuit.length_m:8.1f} m"
        f"   (error {err:+.1f} m, {100 * err / circuit.length_m:+.2f} %)"
    )
    print(f"  direction         {track.direction}")
    print(f"  points            {len(track.s)} at {args.ds:.1f} m")
    print(f"  tightest radius   {radius.min():8.1f} m")
    print(f"  peak |kappa|      {np.abs(track.kappa).max():8.4f} 1/m")
    print(f"  straight-ish      {straight:8.1f} %  (R > 400 m)")

    out = ROOT / "data" / f"{circuit.key}_centerline.csv"
    track.to_csv(out)
    print(f"\nwrote {out.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
