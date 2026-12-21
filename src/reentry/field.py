"""Analytic (surrogate) temperature field around the belly-first ship.

This is the same model as the interactive chat widget. It is NOT a flow
solution: it encodes correlation-level physics so the CFD results in
cfd/ have something to be compared against.

Features captured:
  * shock standoff growing as the surface turns away from the flow
  * post-shock peak with non-equilibrium relaxation toward the wall
  * thermal boundary layer down to a radiative-equilibrium wall
  * warm, decaying leeward wake
"""
from __future__ import annotations

import numpy as np

from .geometry import Stadium

T_INF = 300.0
T_SHOCK_MAX = 6700.0   # K, post-shock equilibrium-ish peak for ~7.5 km/s
T_WALL_MAX = 1600.0    # K, tile surface near stagnation line
STANDOFF_REF = 1.6     # m at the stagnation line (Billig, real-gas thinned)


def standoff(cos_theta: np.ndarray) -> np.ndarray:
    return STANDOFF_REF / np.sqrt(np.maximum(cos_theta, 0.12))


def temperature_field(body: Stadium, x: np.ndarray, y: np.ndarray, wake_len: float = 70.0):
    """Return T [K] on the grid (NaN inside the body)."""
    d, nx, _ = body.signed_distance(x, y)
    c = -nx  # cosine between outward normal and upstream direction
    T = np.full_like(x, T_INF, dtype=float)

    win = c > 0
    dl = standoff(c)
    te = T_INF + (T_SHOCK_MAX - T_INF) * np.clip(c, 0, 1) ** 2
    tw = T_INF + (T_WALL_MAX - T_INF) * np.clip(c, 0, 1) ** 0.8
    bl = 0.3 * dl

    in_bl = win & (d >= 0) & (d < bl)
    in_layer = win & (d >= bl) & (d < dl)
    upstream = win & (d >= dl)
    T = np.where(in_bl, tw + (0.82 * te - tw) * np.sqrt(np.clip(d / bl, 0, 1)), T)
    T = np.where(in_layer, te * (1 - 0.18 * (1 - (d - bl) / (dl - bl))), T)
    T = np.where(upstream, T_INF + (te - T_INF) * np.exp(-(d - dl) / 0.35), T)

    flank = ~win & (d >= 0)
    t_flank = T_INF + 2200 * np.exp(-np.maximum(d, 0) / 1.2) * np.clip(1 + c / 0.35, 0, None)
    T = np.where(flank, np.maximum(T, t_flank), T)

    # Wake: march upstream until the ray hits the body.
    hit_k = np.full_like(x, np.inf, dtype=float)
    for k in np.arange(1.0, wake_len, 1.5):
        dk, _, _ = body.signed_distance(x - k, y)
        newly = (dk < 0) & np.isinf(hit_k)
        hit_k[newly] = k
    t_wake = T_INF + 1500 * np.exp(-hit_k / 22) * np.exp(-np.maximum(d, 0) / 12)
    T = np.where(np.isfinite(hit_k), np.maximum(T, t_wake), T)

    return np.where(d < 0, np.nan, T)


def wall_temperature(body: Stadium, n: int = 400):
    """Surface points and surface temperature around the outline."""
    pts = body.outline(offset=1e-3, n_arc=n // 2)
    _, nx, _ = body.signed_distance(pts[:, 0], pts[:, 1])
    c = np.clip(-nx, 0, 1)
    tw = np.where(c > 0, T_INF + (T_WALL_MAX - T_INF) * c**0.8, 650.0)
    return pts, tw
