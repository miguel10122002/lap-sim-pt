"""Circuit definitions: where to look in OSM, and what the answer should be."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass
class Circuit:
    key: str
    name: str
    #: (south, west, north, east) bounding box for the Overpass query
    bbox: tuple[float, float, float, float]
    #: homologated lap length in metres -- used to pick the right loop and to
    #: check the geometry pipeline against an independent number
    length_m: float
    #: OSM way name to put the start/finish line on
    start_segment: str = ""


ESTORIL = Circuit(
    key="estoril",
    name="Autódromo do Estoril",
    bbox=(38.740, -9.420, 38.765, -9.375),
    length_m=4182.0,
    start_segment="Recta da Meta",
)

CIRCUITS = {c.key: c for c in (ESTORIL,)}
