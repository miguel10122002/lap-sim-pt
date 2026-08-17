#!/usr/bin/env python3
"""Run the v0 lap simulation and write the figures.

    python scripts/run_v0.py --circuit estoril --car "generic sports car"

Prints the lap time, a corner-by-corner breakdown, and a parameter sensitivity
table -- the last one being the part that actually tells you how much to trust
the number.
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from lapsim.circuits import CIRCUITS  # noqa: E402
from lapsim.plots import plot_gg, plot_result, plot_speed_map, plot_track_geometry  # noqa: E402
from lapsim.solver import solve  # noqa: E402
from lapsim.track import Track  # noqa: E402
from lapsim.vehicle import CATALOGUE, Vehicle  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]


def sensitivity(track: Track, base: Vehicle, combined: bool) -> list[tuple[str, float, float]]:
    """How much lap time does a 5% change in each parameter buy?

    Returns ``(parameter, delta_seconds, seconds_per_percent)``.
    """
    from dataclasses import replace

    t0 = solve(track, base, combined=combined).lap_time
    rows = []
    for field in ("mu", "ax_max", "ax_brake", "v_max", "mass"):
        bumped = replace(base, **{field: getattr(base, field) * 1.05})
        dt = solve(track, bumped, combined=combined).lap_time - t0
        rows.append((field, dt, dt / 5.0))
    return rows


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--circuit", default="estoril", choices=sorted(CIRCUITS))
    p.add_argument("--car", default="generic sports car", choices=sorted(CATALOGUE))
    p.add_argument("--mu", type=float, help="override friction coefficient")
    p.add_argument("--ax-max", type=float, help="override max acceleration, m/s^2")
    p.add_argument("--ax-brake", type=float, help="override max braking, m/s^2")
    p.add_argument("--v-max", type=float, help="override top speed, m/s")
    p.add_argument(
        "--combined",
        action="store_true",
        help="couple long/lat grip through a friction ellipse (a preview of v3)",
    )
    p.add_argument("--no-plots", action="store_true")
    args = p.parse_args()

    circuit = CIRCUITS[args.circuit]
    csv = ROOT / "data" / f"{circuit.key}_centerline.csv"
    if not csv.exists():
        print(f"missing {csv}; run scripts/build_track.py first", file=sys.stderr)
        return 1
    track = Track.from_csv(csv)

    from dataclasses import replace

    car = CATALOGUE[args.car]
    overrides = {
        k: v
        for k, v in (
            ("mu", args.mu),
            ("ax_max", args.ax_max),
            ("ax_brake", args.ax_brake),
            ("v_max", args.v_max),
        )
        if v is not None
    }
    if overrides:
        car = replace(car, **overrides)

    result = solve(track, car, combined=args.combined)

    print(f"circuit   {circuit.name}  ({track.length:.0f} m, {track.direction})")
    print(f"car       {car.summary()}")
    print(f"coupling  {'friction ellipse (v3 preview)' if args.combined else 'none (v0)'}")
    print()
    print(f"  LAP TIME   {result.format_time()}   ({result.lap_time:.2f} s)")
    print(f"  avg speed  {track.length / result.lap_time * 3.6:.1f} km/h")
    print(f"  top speed  {result.v.max() * 3.6:.1f} km/h")
    print(f"  min speed  {result.v.min() * 3.6:.1f} km/h")
    print(f"  peak lat   {np.abs(result.ay).max() / 9.80665:.2f} g")

    print("\ncorner-by-corner")
    print(f"  {'segment':32s} {'len':>7s} {'time':>7s} {'vmin':>7s} {'vmax':>7s}")
    for name, length, t, vmin, vmax in result.segment_table():
        print(f"  {name:32s} {length:7.0f} {t:7.2f} {vmin:7.1f} {vmax:7.1f}")

    print("\nsensitivity (+5% on each parameter)")
    print(f"  {'parameter':12s} {'dt [s]':>9s} {'s per %':>9s}")
    for field, dt, per in sensitivity(track, car, args.combined):
        print(f"  {field:12s} {dt:+9.3f} {per:+9.4f}")

    if not args.no_plots:
        out = ROOT / "out"
        out.mkdir(exist_ok=True)
        tag = f"{circuit.key}_{args.car.replace(' ', '_')}"
        plot_track_geometry(track, out / f"{circuit.key}_geometry.png", circuit.name)
        plot_result(result, out / f"{tag}_v0.png",
                    f"{circuit.name} -- {car.name} -- {result.format_time()}")
        plot_gg(result, out / f"{tag}_gg.png")
        plot_speed_map(result, out / f"{tag}_speedmap.png")
        print(f"\nfigures -> {out.relative_to(ROOT)}/")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
