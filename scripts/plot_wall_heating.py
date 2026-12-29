"""Wall heat flux against angle for cross-section SU2 runs, on one figure.

    python scripts/plot_wall_heating.py coarse=runA/vol_solution.vtu medium=runB/vol_solution.vtu

Left: q_w in MW/m^2 with the 0.196 MW/m^2 stagnation target (unswept cylinder at V sin alpha).
Right: q_w over its stagnation value next to cos(theta). The cosine is only a shape to read the
curves against, not a heating correlation: it ignores the boundary layer's history, so agreement
or disagreement of a few per cent with it means nothing.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from postprocess import find_wall_nodes, read_vtu

INK, MUTED = "#191919", "#666666"
COLORS = ("#257de0", "#f47230", "#00b894")  # one per grid, in this order
TARGET = 0.196  # MW/m^2


def wall_profile(vtu, radius: float = 4.5):
    """Angle from the stagnation point [deg] and q_w [MW/m^2] on the upper half of the wall."""
    w = find_wall_nodes(vtu, radius=radius)
    th = np.degrees(np.arctan2(vtu.points[w, 1], -vtu.points[w, 0]))
    q = np.asarray(vtu.point_data["Heat_Flux"]).ravel()[w] / 1e6
    keep = th > -1e-3
    order = np.argsort(th[keep])
    return th[keep][order], q[keep][order]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("runs", nargs="+", metavar="LABEL=FILE.vtu", help="up to three")
    ap.add_argument("--title", default="Cross-section wall heat flux")
    ap.add_argument("--out", default="out/wall_heating.png")
    a = ap.parse_args()
    if len(a.runs) > len(COLORS):
        ap.error("at most three runs, so the lines stay readable")

    plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": MUTED,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": "#cccccc"})
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.8), dpi=150)
    for spec, color in zip(a.runs, COLORS):
        label, path = spec.split("=", 1)
        th, q = wall_profile(read_vtu(path))
        left.plot(th, q, color=color, lw=2, label=f"{label}, {q[0]:.3f} at 0°")
        right.plot(th, q / q[0], color=color, lw=2, label=label)
    left.plot(0, TARGET, "D", ms=8, color=INK, mec="white", clip_on=False, zorder=5)
    left.annotate(f"target {TARGET} MW/m²", (0, TARGET), (8, 0), textcoords="offset points",
                  va="center", color=INK)
    t = np.linspace(0, 90, 91)
    right.plot(t, np.cos(np.radians(t)), color=MUTED, lw=1.5, ls="--", label="cos θ (shape only)")
    left.set(ylabel="q_w [MW/m²]", title="Heat flux")
    right.set(ylabel="q_w / q_w at 0°", title="Shape")
    for ax in (left, right):
        ax.set(xlabel="angle from the stagnation point, θ [deg]", xlim=(0, 180),
               xticks=range(0, 181, 30))
        ax.axhline(0, color="#cccccc", lw=1)
        ax.grid(color="#eeeeee", lw=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False)
    fig.suptitle(a.title, x=0.01, ha="left", color=INK)
    fig.tight_layout()
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
