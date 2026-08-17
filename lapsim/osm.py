"""Pull a circuit centreline out of OpenStreetMap.

OSM maps race circuits as ``highway=raceway`` ways. A circuit is almost never a
single way: it is a handful of ways that share end nodes, plus decoy geometry in
the same bounding box (pit lane, paddock roads, kart track, the old layout).

So the job is two steps:

1. fetch every raceway way in a bounding box (Overpass), and
2. stitch the ways into closed loops by shared node id, then pick the loop that
   is actually the circuit.

Stitching by node **id** rather than by coordinate proximity is the important
detail -- it is exact, and it makes junctions (where the pit lane meets the
track) unambiguous to detect.
"""

from __future__ import annotations

import json
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass

import numpy as np

# Public Overpass instances. The main one rate-limits aggressively; the mirrors
# are there so a fetch does not fail just because someone else hammered the API.
MIRRORS = (
    "https://overpass-api.de/api/interpreter",
    "https://overpass.kumi.systems/api/interpreter",
    "https://overpass.private.coffee/api/interpreter",
    "https://overpass.osm.jp/api/interpreter",
)

QUERY_TEMPLATE = """[out:json][timeout:90];
(
  way["highway"="raceway"]({south},{west},{north},{east});
);
out body geom;
"""


def fetch_raceways(bbox: tuple[float, float, float, float], retries: int = 3) -> dict:
    """Fetch all ``highway=raceway`` ways inside ``bbox`` = (S, W, N, E).

    Tries each mirror in turn, with backoff, and returns the parsed Overpass
    JSON. Raises RuntimeError if every mirror fails.
    """
    south, west, north, east = bbox
    query = QUERY_TEMPLATE.format(south=south, west=west, north=north, east=east)
    payload = urllib.parse.urlencode({"data": query}).encode()

    errors = []
    for attempt in range(retries):
        for url in MIRRORS:
            try:
                req = urllib.request.Request(
                    url,
                    data=payload,
                    headers={"User-Agent": "lap-sim-pt/0.1 (+https://github.com/miguel10122002/lap-sim-pt)"},
                )
                with urllib.request.urlopen(req, timeout=120) as resp:
                    raw = resp.read().decode("utf-8", "replace")
                # Overpass signals rate limiting with an HTML body and HTTP 200.
                if not raw.lstrip().startswith("{"):
                    errors.append(f"{url}: non-JSON response (rate limited?)")
                    continue
                data = json.loads(raw)
                if not data.get("elements"):
                    errors.append(f"{url}: no elements returned")
                    continue
                return data
            except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
                errors.append(f"{url}: {exc}")
        if attempt < retries - 1:
            time.sleep(5 * 2**attempt)

    raise RuntimeError("all Overpass mirrors failed:\n  " + "\n  ".join(errors))


@dataclass
class Loop:
    """A closed chain of OSM ways."""

    way_ids: list[int]
    node_ids: list[int]
    lat: np.ndarray
    lon: np.ndarray
    length_m: float
    names: set[str]
    #: name of the OSM way each point came from, so corners stay labelled
    point_names: list[str]

    def __repr__(self) -> str:  # pragma: no cover - debugging aid
        name = ", ".join(sorted(self.names)) or "<unnamed>"
        return f"<Loop {self.length_m:7.1f} m, {len(self.way_ids)} ways, {name}>"


def _way_length_m(geometry) -> float:
    from .geo import to_local_xy

    lat = np.array([p["lat"] for p in geometry])
    lon = np.array([p["lon"] for p in geometry])
    x, y, _ = to_local_xy(lat, lon)
    return float(np.hypot(np.diff(x), np.diff(y)).sum())


def find_closed_loops(data: dict, min_length_m: float = 500.0) -> list[Loop]:
    """Stitch raceway ways into closed loops.

    A depth-first walk over ways joined at shared end nodes. Junction nodes
    (where the pit lane rejoins the track) create branches, so we explore every
    branch and keep every distinct closed loop we find; choosing between them is
    :func:`pick_circuit`'s job.
    """
    ways = {}
    for el in data["elements"]:
        if el.get("type") != "way":
            continue
        nodes = el.get("nodes")
        geom = el.get("geometry")
        if not nodes or not geom or len(nodes) < 2:
            continue
        # Skip areas -- those are paddocks and run-off polygons, not track.
        if el.get("tags", {}).get("area") == "yes":
            continue
        ways[el["id"]] = {
            "nodes": list(nodes),
            "geometry": list(geom),
            "tags": el.get("tags", {}),
            "length": _way_length_m(geom),
        }

    # node id -> ways that start or end there
    ends: dict[int, list[int]] = {}
    for wid, w in ways.items():
        for nid in (w["nodes"][0], w["nodes"][-1]):
            ends.setdefault(nid, []).append(wid)

    loops: list[Loop] = []
    seen_signatures: set[frozenset[int]] = set()

    def walk(start_node: int, chain: list[tuple[int, bool]], current_node: int, used: set[int]):
        # ``chain`` is a list of (way_id, reversed) in traversal order.
        if len(chain) > 60:  # runaway guard
            return
        for wid in ends.get(current_node, ()):
            if wid in used:
                continue
            w = ways[wid]
            if w["nodes"][0] == current_node:
                flipped = False
                exit_node = w["nodes"][-1]
            elif w["nodes"][-1] == current_node:
                flipped = True
                exit_node = w["nodes"][0]
            else:
                continue

            new_chain = chain + [(wid, flipped)]
            if exit_node == start_node:
                sig = frozenset(wid for wid, _ in new_chain)
                if sig not in seen_signatures:
                    seen_signatures.add(sig)
                    loops.append(_materialise(new_chain, ways))
            else:
                walk(start_node, new_chain, exit_node, used | {wid})

    for wid, w in ways.items():
        walk(w["nodes"][0], [], w["nodes"][0], set())

    return [lp for lp in loops if lp.length_m >= min_length_m]


def _materialise(chain: list[tuple[int, bool]], ways: dict) -> Loop:
    lats: list[float] = []
    lons: list[float] = []
    node_ids: list[int] = []
    names: set[str] = set()
    point_names: list[str] = []
    for wid, flipped in chain:
        w = ways[wid]
        geom = w["geometry"][::-1] if flipped else w["geometry"]
        nodes = w["nodes"][::-1] if flipped else w["nodes"]
        if lats:  # drop the shared junction node
            geom = geom[1:]
            nodes = nodes[1:]
        lats.extend(p["lat"] for p in geom)
        lons.extend(p["lon"] for p in geom)
        node_ids.extend(nodes)
        label = w["tags"].get("name", "")
        point_names.extend([label] * len(geom))
        if label:
            names.add(label)

    lat = np.array(lats)
    lon = np.array(lons)
    from .geo import to_local_xy

    x, y, _ = to_local_xy(lat, lon)
    # close the ring for the length calculation
    length = float(
        np.hypot(np.diff(np.append(x, x[0])), np.diff(np.append(y, y[0]))).sum()
    )
    return Loop(
        way_ids=[wid for wid, _ in chain],
        node_ids=node_ids,
        lat=lat,
        lon=lon,
        length_m=length,
        names=names,
        point_names=point_names,
    )


def pick_circuit(loops: list[Loop], target_length_m: float | None = None) -> Loop:
    """Choose the racing loop among the candidates.

    With a known homologated length, pick the closest match -- that is the
    strongest signal available and it rejects pit-lane shortcuts, which are
    always materially shorter than the full lap. Without one, take the longest
    loop.
    """
    if not loops:
        raise ValueError("no closed loops found in the OSM extract")
    if target_length_m is None:
        return max(loops, key=lambda lp: lp.length_m)
    return min(loops, key=lambda lp: abs(lp.length_m - target_length_m))
