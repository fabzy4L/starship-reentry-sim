"""Write an SU2 NEMO restart with a rough shock layer already standing off the cross slice.

Why this exists: from a uniform freestream the bow shock forms on the wall and has to walk
out through the boundary-layer cells. With local time steps set by 3-6e-6 m cells at CFL 0.5
it covers about half a millimetre in 25,000 iterations (measured 2026-12-28), and it has to
get to about a metre. Starting with hot gas between the wall and a guessed shock skips that.

The guess is a starting point, not a result. Its standoff is an input (--standoff), so run it
from at least two values that bracket the expected answer: the converged standoff has to be
the same from both, and if it is not, the run has not converged.

State inside the layer: Newtonian pressure rho_inf V^2 cos^2(theta), held at 6 % of the
stagnation value at the shoulder and decaying behind it, one temperature (T_tr = T_ve),
N2 + O (O2 fully dissociated), tangential velocity V sin(theta), all blended to a stationary
T_wall at the wall. A first version stopped the layer dead at 90 degrees; the edge against the
freestream threw 3.5e5 Pa spikes and temperatures at SU2's 50 K floor at the shoulder.

--from OLD_MESH OLD_VTU interpolates a finished coarser run onto the new mesh instead, which
is how the medium and fine grids start.
"""
from __future__ import annotations

import argparse
import math
import re
from pathlib import Path

import numpy as np
from check_mesh import read_su2
from postprocess import read_vtu
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator

RU = 8314.4621  # J/(kmol K)
# AIR-5 in SU2_NONEQ order: N2, O2, NO, N, O. Vibrational temperatures and formation
# enthalpies as in SU2's CSU2TCLib. rhoE and rhoEve rebuilt this way match the values in an
# SU2 v8.6.0 output file to 4e-7 and 2e-3 (the latter is the electronic energy left out here).
MOLAR = np.array([28.0134, 31.9988, 30.0061, 14.0067, 15.9994])
H_FORM = np.array([0.0, 0.0, 3.0036e6, 3.3747e7, 1.5433e7])
ROT_DOF = np.array([2.0, 2.0, 2.0, 0.0, 0.0])
THETA_V = np.array([3395.0, 2239.0, 2817.0, 0.0, 0.0])
FREE = np.array([0.77, 0.23, 0.0, 0.0, 0.0])


def dissociate_o2(Y):
    """The same air with all its O2 split into O, the composition of the guessed layer."""
    return np.array([Y[0], 0.0, Y[2], Y[3], Y[4] + Y[1]])


def conservative(Y, p, T, u, v):
    """Columns rho_s (5), rho u, rho v, rho E, rho Eve from mass fractions, p, T = T_ve."""
    Rs = RU / MOLAR
    rho = p / ((Y * Rs).sum(1) * T)
    rs = Y * rho[:, None]
    mol = THETA_V > 0
    ev = (rs[:, mol] * Rs[mol] * THETA_V[mol] / np.expm1(THETA_V[mol] / T[:, None])).sum(1)
    e = ((rs * (1.5 + ROT_DOF / 2) * Rs).sum(1) * T + ev + (rs * H_FORM).sum(1)
         + 0.5 * rho * (u**2 + v**2))
    return np.column_stack([rs, rho * u, rho * v, e, ev])


def shock_layer_state(pts, V, p_inf, T_inf, T_wall, standoff, radius=4.5, T_layer=7000.0,
                      free=FREE):
    x, y = pts[:, 0], pts[:, 1]
    r = np.hypot(x, y)
    d = np.maximum(r - radius, 0.0)
    c, s = -x / r, y / r  # cos, sin of the angle from the stagnation ray
    rho_inf = p_inf / ((free * RU / MOLAR).sum() * T_inf)
    # a shell that thickens away from the stagnation ray, like the real shock, all the way round
    ang = np.arccos(np.clip(c, -1, 1))
    shell = d < standoff * (1 + 0.8 * np.minimum(ang, 0.6 * np.pi) ** 2)
    f = 1 - np.exp(-d / (0.03 * radius / 4.5))  # wall blend, a few cm on the hull
    aft = np.maximum(ang - np.pi / 2, 0.0)
    p_layer = p_inf + rho_inf * V**2 * np.maximum(
        np.where(c > 0, c**2, 0.0), 0.06 * np.exp(-2.0 * aft))
    T_gas = T_layer * np.exp(-0.5 * aft)
    ut = V * np.where(c > 0, s, np.sign(y) * np.exp(-1.5 * aft)) * f
    p = np.where(shell, p_layer, p_inf)
    T = np.where(shell, T_wall + (T_gas - T_wall) * f, T_inf)
    u = np.where(shell, ut * s, V)
    v = np.where(shell, ut * c, 0.0)
    Y = np.where(shell[:, None], dissociate_o2(free), free)
    wall = d < wall_tolerance(radius)
    u[wall] = v[wall] = 0.0
    T[wall] = T_wall
    return conservative(Y, p, T, u, v)


def wall_tolerance(radius):
    """Distance [m] under which a node counts as on the wall: 1e-7 on the hull, scaled with radius.

    The HEG case needs it: its first cell is 6.6e-8 m, so a fixed 1e-7 would swallow it.
    """
    return 1e-7 * radius / 4.5


def interpolate(old_pts, old_q, pts, radius=4.5, d_ref=3e-6):
    """Conservative variables from one cross mesh to another, in (angle, log distance).

    In x, y the boundary-layer cells are 1e5 times wider than tall and a triangulation of
    them is useless; in these coordinates both grids are close to square. Linear weights keep
    the interpolated states physical (internal energy is a concave function of the state).
    """
    def coords(xy):
        r = np.hypot(xy[:, 0], xy[:, 1])
        d = np.maximum(r - radius, 0.0)
        d[d < wall_tolerance(radius)] = 0.0
        return np.column_stack([np.arctan2(xy[:, 1], -xy[:, 0]), 0.2 * np.log1p(d / d_ref)])

    a = coords(old_pts)
    turn = [2 * np.pi, 0.0]
    a3, q3 = np.vstack([a - turn, a, a + turn]), np.vstack([old_q] * 3)
    b = coords(pts)
    q = LinearNDInterpolator(a3, q3)(b)
    miss = ~np.isfinite(q).all(axis=1)
    if miss.any():  # box corners and round-off at the wall edge of the hull
        q[miss] = NearestNDInterpolator(a3, q3)(b[miss])
    return q


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("mesh")
    ap.add_argument("config", help="stage-1 .cfg the freestream and wall temperature come from")
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--standoff", type=float, help="initial guess [m]")
    src.add_argument("--from", dest="source", nargs=2, metavar=("OLD_MESH", "OLD_VTU"))
    ap.add_argument("--out", default="init_cross.csv")
    a = ap.parse_args()
    cfg = Path(a.config).read_text()

    def opt(name):
        return float(re.search(rf"^{name}=\s*([-+.\deE]+)", cfg, re.MULTILINE).group(1))

    p, T, mach = opt("FREESTREAM_PRESSURE"), opt("FREESTREAM_TEMPERATURE"), opt("MACH_NUMBER")
    t_wall = float(re.search(r"^MARKER_ISOTHERMAL=.*,\s*([\d.]+)", cfg, re.MULTILINE).group(1))
    free = np.array([float(v) for v in re.search(
        r"^GAS_COMPOSITION=\s*\((.*)\)", cfg, re.MULTILINE).group(1).split(",")])
    Rs = RU / MOLAR
    # frozen gamma, as SU2 NEMO uses to turn MACH_NUMBER into a velocity (1.4 for cold air)
    gamma = 1 + (free * Rs).sum() / (free * (1.5 + ROT_DOF / 2) * Rs).sum()
    V = mach * math.sqrt(gamma * (free * Rs).sum() * T)
    pts, markers = read_su2(a.mesh)
    wall = np.unique(markers["wall"])
    radius = float(np.hypot(*pts[wall].T).mean())
    names = [f"Density_{k}" for k in range(5)] + ["Momentum_x", "Momentum_y", "Energy", "Energy_ve"]
    if a.source:
        # coordinates from the .su2 file: the .vtu stores them in single precision
        old_pts, _ = read_su2(a.source[0])
        f = read_vtu(a.source[1]).point_data
        cols = [f[k] for k in names[:5]] + [f["Momentum"][:, 0], f["Momentum"][:, 1],
                                            f["Energy"], f["Energy_ve"]]
        q = interpolate(old_pts, np.column_stack(cols).astype(float), pts, radius=radius,
                        d_ref=3e-6 * radius / 4.5)
        what = f"interpolated from {a.source[1]}"
    else:
        q = shock_layer_state(pts, V, p, T, t_wall, a.standoff, radius=radius, free=free)
        what = f"V = {V:.1f} m/s, initial standoff {a.standoff} m"
    with open(a.out, "w", newline="\n") as f:
        f.write(",".join(f'"{k}"' for k in ["PointID", "x", "y", *names]) + "\n")
        f.writelines(f"{i}, " + ", ".join(f"{val:.15e}" for val in [*xy, *row]) + "\n"
                     for i, (xy, row) in enumerate(zip(pts, q)))
    print(f"{a.out}: {len(pts)} points, {what}")


if __name__ == "__main__":
    main()
