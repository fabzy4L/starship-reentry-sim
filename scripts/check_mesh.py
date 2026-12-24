"""Check an SU2 mesh against the repo's wall gates: markers, first-cell height, wall spacing.

Measures the first-cell height at every wall node as the distance to the nearest off-wall
node. The gate uses the tallest one, so a gap in the boundary layer anywhere fails. Prints the wall cell Reynolds number it gives at a trajectory point
(hand estimate from reentry.correlations.wall_cell_reynolds, not a solver output).
"""
from __future__ import annotations

import argparse
import math

import numpy as np
from scipy.spatial import cKDTree

from reentry.atmosphere import atmosphere
from reentry.correlations import wall_cell_reynolds


def read_su2(path: str):
    with open(path) as f:
        lines = f.read().split("\n")
    i = next(k for k, ln in enumerate(lines) if ln.startswith("NPOIN"))
    n = int(lines[i].split("=")[1].split()[0])
    pts = np.array([[float(v) for v in lines[i + 1 + j].split()[:2]] for j in range(n)])
    markers = {}
    for k, ln in enumerate(lines):
        if ln.startswith("MARKER_TAG="):
            tag = ln.split("=")[1].strip()
            ne = int(lines[k + 1].split("=")[1])
            markers[tag] = [tuple(map(int, lines[k + 2 + j].split()[1:3])) for j in range(ne)]
    return pts, markers


def first_cell_heights(pts: np.ndarray, wall_nodes: np.ndarray) -> np.ndarray:
    """Distance from each wall node to its nearest off-wall node [m]."""
    others = np.setdiff1d(np.arange(len(pts)), wall_nodes)
    d, _ = cKDTree(pts[others]).query(pts[wall_nodes])
    return d


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("mesh")
    ap.add_argument("--h", type=float, default=63.5e3, help="altitude [m] of the case")
    ap.add_argument("--v", type=float, default=6858.0, help="flight speed [m/s]")
    ap.add_argument("--alpha", type=float, default=65.0, help="crossflow uses V sin(alpha)")
    ap.add_argument("--t-wall", type=float, default=1500.0)
    a = ap.parse_args()

    pts, markers = read_su2(a.mesh)
    print("markers:", ", ".join(f"{k} ({len(v)} edges)" for k, v in markers.items()))
    wall = markers["wall"]
    wall_nodes = np.array(sorted({n for e in wall for n in e}))
    edges = [np.linalg.norm(pts[i] - pts[j]) for i, j in wall]
    d = first_cell_heights(pts, wall_nodes)
    dy = float(d.max())
    re = wall_cell_reynolds(atmosphere(a.h).rho, a.v * math.sin(math.radians(a.alpha)), a.t_wall, dy)
    print(f"wall edge length: {min(edges):.4f} to {max(edges):.4f} m")
    print(f"first-cell height: {d.min():.3e} to {dy:.3e} m -> worst Re_cell ~ {re:.2f} (gate: <~ 1)")


if __name__ == "__main__":
    main()
