"""Check an SU2 mesh against the repo's gates: markers, first-cell height, wall spacing,
and (cross slice) resolution in the shock layer.

Measures the first-cell height at every wall node as the distance to the nearest off-wall
node. The gate uses the tallest one, so a gap in the boundary layer anywhere fails. Prints the wall cell Reynolds number it gives at a trajectory point
(hand estimate from reentry.correlations.wall_cell_reynolds, not a solver output).

The shock-layer gate walks the stagnation ray (y = cy, upstream of the circle) cell by cell
from the wall to twice the expected standoff. Counting cells is not enough: the grid
used before 2026-12-28 had 47 inside 2.5 m at the coarse level, with two of them where the
shock stands. So the gate is on size: no cell on the ray thicker than reach / 30, and no jump between neighbours above 1.2.

The same gate runs on rays at 0, 30, 60 and 90 deg from stagnation, because the shock moves
away from the body round the shoulder. A first O-grid refined to a constant 2.5 m passed at
0 deg while the shock left the refined band near 73 deg. Off the stagnation ray the reach is
Billig's shock distance for the thickest layer expected (--standoff), if that is larger.
"""
from __future__ import annotations

import argparse
import math

import numpy as np
from scipy.spatial import cKDTree

from reentry import heg
from reentry.atmosphere import atmosphere
from reentry.correlations import billig_shock_shape, wall_cell_reynolds

RAYS_DEG = (0, 30, 60, 90)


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


def read_elements(path: str) -> list[tuple[int, ...]]:
    """Vertex indices of every 2D element (triangles and quads)."""
    nverts = {"5": 3, "9": 4}
    with open(path) as f:
        lines = f.read().split("\n")
    i = next(k for k, ln in enumerate(lines) if ln.startswith("NELEM"))
    n = int(lines[i].split("=")[1])
    rows = (ln.split() for ln in lines[i + 1:i + 1 + n])
    return [tuple(map(int, r[1:1 + nverts[r[0]]])) for r in rows]


def ray_cell_sizes(pts: np.ndarray, elems: list[tuple[int, ...]], cy: float = 0.0,
                   x_wall: float = -4.5) -> np.ndarray:
    """Heights off the wall [m] where cell faces cross the ray y = cy, x <= x_wall.

    Sorted from the wall out; np.diff gives the cell sizes. In triangles the crossings
    bunch up, which can only make the growth ratio look worse, never better.
    """
    edges = {tuple(sorted((e[k], e[(k + 1) % len(e)]))) for e in elems for k in range(len(e))}
    e = np.array(sorted(edges))
    a, b = pts[e[:, 0]], pts[e[:, 1]]
    da, db = a[:, 1] - cy, b[:, 1] - cy
    tol = 1e-9
    on = np.abs(pts[:, 1] - cy) <= tol
    cross = (np.abs(da) > tol) & (np.abs(db) > tol) & (da * db < 0)
    t = da[cross] / (da[cross] - db[cross])
    x = np.concatenate([pts[on, 0], a[cross, 0] + t * (b[cross, 0] - a[cross, 0])])
    d = np.sort(x_wall - x[x <= x_wall + tol])
    return d[np.r_[True, np.diff(d) > 1e-8]]


def ray_cell_sizes_at(pts: np.ndarray, elems: list[tuple[int, ...]], theta_deg: float,
                      x_wall: float = -4.5) -> np.ndarray:
    """ray_cell_sizes along the ray theta_deg round from stagnation, for a circle at (0, 0)."""
    c, s = math.cos(math.radians(theta_deg)), math.sin(math.radians(theta_deg))
    turned = np.column_stack([pts[:, 0] * c - pts[:, 1] * s, pts[:, 0] * s + pts[:, 1] * c])
    return ray_cell_sizes(turned, elems, x_wall=x_wall)


def shock_layer_gate(heights: np.ndarray, reach: float = 2.5, min_cells: int = 30,
                     max_growth: float = 1.2, max_size: float | None = None) -> dict:
    """Shock-layer resolution on one ray, out to `reach` from the wall [m].

    max_size defaults to reach / min_cells. Rays with a longer reach pass the stagnation
    value, so a thicker layer does not buy coarser cells.
    """
    max_size = reach / min_cells if max_size is None else max_size
    h = np.diff(heights)
    n = int(np.searchsorted(heights[:-1], reach - 1e-9))  # cells starting inside reach
    h = h[:n]
    covered = n > 1 and heights[n] >= reach - 1e-9
    growth = np.maximum(h[1:] / h[:-1], h[:-1] / h[1:]) if n > 1 else np.array([np.inf])
    return {
        "cells": n,
        "cells_in_band": int(np.sum((heights[:n] >= 0.5) & (heights[:n] < 1.5))),
        "max_size": float(h.max()) if n else math.inf,
        "max_growth": float(growth.max()),
        "ok": bool(covered and n >= min_cells and h.max() <= max_size * (1 + 1e-6)
                   and growth.max() <= max_growth * (1 + 1e-6)),
    }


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
    ap.add_argument("--reach", type=float, default=2.5,
                    help="shock-layer gate: distance off the wall [m], twice the expected standoff")
    ap.add_argument("--standoff", type=float, default=1.23,
                    help="thickest stagnation standoff expected [m]; sets Billig's shock distance "
                         "on the rays at 30, 60 and 90 deg")
    ap.add_argument("--case", choices=("hull", "heg"), default="hull",
                    help="heg: the shock-tunnel cylinder; replaces every condition above")
    a = ap.parse_args()
    v_n = a.v * math.sin(math.radians(a.alpha))
    rho, mach = atmosphere(a.h).rho, v_n / atmosphere(a.h).a
    if a.case == "heg":
        rho, v_n, mach, a.t_wall = heg.RHO_INF, heg.V_INF, heg.freestream()["mach"], heg.T_WALL
        a.standoff, a.reach = heg.MEASURED_STANDOFF, 2 * heg.MEASURED_STANDOFF

    pts, markers = read_su2(a.mesh)
    print("markers:", ", ".join(f"{k} ({len(v)} edges)" for k, v in markers.items()))
    wall = markers["wall"]
    wall_nodes = np.array(sorted({n for e in wall for n in e}))
    edges = [np.linalg.norm(pts[i] - pts[j]) for i, j in wall]
    d = first_cell_heights(pts, wall_nodes)
    dy = float(d.max())
    re = wall_cell_reynolds(rho, v_n, a.t_wall, dy)
    print(f"wall edge length: {min(edges):.4g} to {max(edges):.4g} m")
    print(f"first-cell height: {d.min():.3e} to {dy:.3e} m -> worst Re_cell ~ {re:.2f} (gate: <~ 1)")

    r = np.hypot(*pts[wall_nodes].T)
    if np.ptp(r) > 1e-6:
        print("shock layer: not checked (the gate is for the circular cross slice)")
        return
    x_wall = -float(r.mean())
    at_stag = np.abs(pts[wall_nodes] - [x_wall, 0.0]).max(axis=1).min() < 1e-9
    print(f"wall node at the stagnation point: {'yes' if at_stag else 'no'}")
    elems = read_elements(a.mesh)
    ok = True
    for theta in RAYS_DEG:
        reach = max(a.reach, billig_shock_shape(-x_wall, mach, theta, a.standoff))
        g = shock_layer_gate(ray_cell_sizes_at(pts, elems, theta, x_wall), reach,
                             max_size=a.reach / 30)
        ok &= g["ok"]
        print(f"shock layer at {theta:2d} deg to {reach:.3g} m: {g['cells']} cells, largest "
              f"{g['max_size']:.3g} m (gate: <= {a.reach / 30:.3g}), growth up to "
              f"{g['max_growth']:.3f} (gate: <= 1.2) -> {'PASS' if g['ok'] else 'FAIL'}")
    print(f"shock-layer gate: {'PASS' if ok else 'FAIL'}")


if __name__ == "__main__":
    main()
