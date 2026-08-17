"""Matplotlib figures. Deliberately no GUI, no dashboard -- files on disk.

Everything renders through Agg so the scripts run headless in CI.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from .solver import Result  # noqa: E402
from .track import Track  # noqa: E402


def plot_track_geometry(track: Track, path, title: str = "") -> None:
    """Track map coloured by curvature, plus the kappa(s) trace beneath it."""
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(11, 12), gridspec_kw={"height_ratios": [2.2, 1]}
    )

    k = np.abs(track.kappa)
    sc = ax1.scatter(track.x, track.y, c=k, s=6, cmap="viridis")
    ax1.set_aspect("equal")
    ax1.set_xlabel("x [m] (East)")
    ax1.set_ylabel("y [m] (North)")
    ax1.set_title(title or "centreline, coloured by |curvature|")
    fig.colorbar(sc, ax=ax1, label=r"$|\kappa|$ [1/m]", shrink=0.8)
    ax1.plot(track.x[0], track.y[0], "r*", ms=16, label="start / finish")
    ax1.legend(loc="best")
    ax1.grid(alpha=0.25)

    ax2.plot(track.s, track.kappa, lw=1.0, color="tab:blue")
    ax2.axhline(0, color="k", lw=0.6)
    ax2.set_xlabel("distance along lap s [m]")
    ax2.set_ylabel(r"$\kappa$ [1/m]   (+ = left)")
    ax2.set_title("curvature profile")
    ax2.grid(alpha=0.3)
    ax2.set_xlim(0, track.length)
    _annotate_segments(ax2, track)

    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def _annotate_segments(ax, track: Track, min_len: float = 70.0) -> None:
    """Light vertical rules at named-segment boundaries."""
    names = track.segment
    i = 0
    n = len(names)
    while i < n:
        j = i
        while j + 1 < n and names[j + 1] == names[i]:
            j += 1
        if names[i] and (track.s[j] - track.s[i]) > min_len:
            ax.axvline(track.s[i], color="grey", lw=0.5, alpha=0.5)
            ax.text(
                track.s[i] + 5,
                ax.get_ylim()[1] * 0.86,
                names[i],
                fontsize=6.5,
                rotation=90,
                va="top",
                color="dimgrey",
            )
        i = j + 1


def plot_result(result: Result, path, title: str = "") -> None:
    """The money plot: the three limit curves, the final profile, and g-loads."""
    tr = result.track
    fig, axes = plt.subplots(3, 1, figsize=(13, 11), sharex=True)
    ax1, ax2, ax3 = axes

    ax1.plot(
        tr.s, np.minimum(result.v_lateral, result.vehicle.v_max) * 3.6,
        lw=0.9, color="tab:red", alpha=0.55, label="1. lateral (grip) limit",
    )
    ax1.plot(tr.s, result.v_forward * 3.6, lw=0.9, color="tab:green",
             alpha=0.55, label="2. forward pass (accel)")
    ax1.plot(tr.s, result.v_backward * 3.6, lw=0.9, color="tab:orange",
             alpha=0.55, label="3. backward pass (braking)")
    ax1.plot(tr.s, result.v * 3.6, lw=1.9, color="k", label="final = min of the three")
    ax1.set_ylabel("speed [km/h]")
    ax1.legend(loc="lower right", fontsize=8, ncol=2)
    ax1.grid(alpha=0.3)
    ax1.set_title(title or f"{result.vehicle.name} -- {result.format_time()}")

    ax2.plot(tr.s, result.ax / 9.80665, lw=1.0, color="tab:blue", label="longitudinal")
    ax2.plot(tr.s, result.ay / 9.80665, lw=1.0, color="tab:purple", label="lateral")
    ax2.axhline(0, color="k", lw=0.6)
    ax2.set_ylabel("acceleration [g]")
    ax2.legend(loc="upper right", fontsize=8)
    ax2.grid(alpha=0.3)

    ax3.plot(tr.s, tr.kappa, lw=0.9, color="tab:grey")
    ax3.axhline(0, color="k", lw=0.6)
    ax3.set_ylabel(r"$\kappa$ [1/m]")
    ax3.set_xlabel("distance along lap s [m]")
    ax3.grid(alpha=0.3)
    ax3.set_xlim(0, tr.length)
    _annotate_segments(ax3, tr)

    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_gg(result: Result, path) -> None:
    """The g-g diagram. In v0 it is a rectangle -- and that is the point.

    A real car's operating envelope is an ellipse-ish blob. v0 produces a box,
    because longitudinal and lateral grip are treated as independent budgets.
    Plotting it makes the model's biggest lie impossible to ignore, and gives
    v3 something concrete to fix.
    """
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.scatter(
        result.ay / 9.80665, result.ax / 9.80665, s=5, alpha=0.35, color="tab:blue"
    )
    cap = result.vehicle.lateral_limit / 9.80665
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(cap * np.cos(th), cap * np.sin(th), "r--", lw=1.1,
            label=f"friction circle at mu={result.vehicle.mu:.2f}")
    ax.set_xlabel("lateral acceleration [g]")
    ax.set_ylabel("longitudinal acceleration [g]")
    ax.set_title(f"g-g diagram -- {result.vehicle.name}")
    ax.set_aspect("equal")
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_speed_map(result: Result, path) -> None:
    """Track map coloured by speed -- the picture that goes in the article."""
    tr = result.track
    fig, ax = plt.subplots(figsize=(10, 9))
    sc = ax.scatter(tr.x, tr.y, c=result.v * 3.6, s=9, cmap="turbo")
    ax.set_aspect("equal")
    fig.colorbar(sc, ax=ax, label="speed [km/h]", shrink=0.82)
    ax.plot(tr.x[0], tr.y[0], "k*", ms=15)
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title(f"{result.vehicle.name} -- {result.format_time()}")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
