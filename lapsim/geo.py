"""Geodetic -> local metric projection.

A racing circuit spans ~2 km. Over that extent a local tangent-plane
approximation is accurate to well under a centimetre, so there is no reason to
pull in a full projection library. We use the standard series expansion for the
length of a degree of latitude/longitude at a given latitude (WGS84).
"""

from __future__ import annotations

import numpy as np


def meters_per_degree(lat_deg: float) -> tuple[float, float]:
    """Metres per degree of latitude and of longitude at ``lat_deg`` (WGS84).

    Series expansion accurate to ~1 cm, which is far below the digitising noise
    of any centreline we are ever going to feed this.
    """
    phi = np.radians(lat_deg)
    m_lat = (
        111132.92
        - 559.82 * np.cos(2 * phi)
        + 1.175 * np.cos(4 * phi)
        - 0.0023 * np.cos(6 * phi)
    )
    m_lon = (
        111412.84 * np.cos(phi)
        - 93.5 * np.cos(3 * phi)
        + 0.118 * np.cos(5 * phi)
    )
    return float(m_lat), float(m_lon)


def to_local_xy(lat, lon, origin: tuple[float, float] | None = None):
    """Project lat/lon (degrees) to a local metric frame.

    Returns ``(x, y, origin)`` with x East, y North, in metres relative to
    ``origin``. If ``origin`` is None the mean of the input is used.
    """
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    if origin is None:
        origin = (float(lat.mean()), float(lon.mean()))
    lat0, lon0 = origin
    m_lat, m_lon = meters_per_degree(lat0)
    x = (lon - lon0) * m_lon
    y = (lat - lat0) * m_lat
    return x, y, origin


def to_latlon(x, y, origin: tuple[float, float]):
    """Inverse of :func:`to_local_xy`."""
    lat0, lon0 = origin
    m_lat, m_lon = meters_per_degree(lat0)
    lat = np.asarray(y, dtype=float) / m_lat + lat0
    lon = np.asarray(x, dtype=float) / m_lon + lon0
    return lat, lon
