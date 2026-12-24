"""Analytic (surrogate) temperature field around the belly-first ship.

It is NOT a flow solution: it encodes correlation-level physics so the CFD
results in cfd/ have something to be compared against.

Features captured:
  * shock standoff growing as the surface turns away from the flow
  * post-shock peak with non-equilibrium relaxation toward the wall
  * thermal boundary layer down to a radiative-equilibrium wall
  * warm, decaying leeward wake
"""
from __future__ import annotations

import numpy as np

from .correlations import billig_standoff
from .geometry import STARSHIP_RADIUS, Stadium

T_INF = 300.0
T_SHOCK_MAX = 6700.0   # K, post-shock equilibrium-ish peak for the belly-normal V sin(alpha) ~ 6.2 km/s
                       # at peak heating (estimate, not computed; STUDY.md S7 replaces it)
T_WALL_MAX = 1600.0    # K, tile surface near stagnation line

# Stagnation-line standoff: Billig (1967) cylinder at the crossflow Mach of the default
# peak-heating point (M 22.2 x sin 65 deg = 20.1), thinned 30 % for real-gas
# dissociation (the thin end of the 30-50 % range in correlations.billig_standoff).
# Was a hard-coded 1.6 m, which was only 9 % below perfect-gas Billig.
M_CROSSFLOW_REF = 20.1
REAL_GAS_THINNING = 0.30
STANDOFF_REF = billig_standoff(STARSHIP_RADIUS, M_CROSSFLOW_REF) * (1 - REAL_GAS_THINNING)  # ~1.23 m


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
    # Profiles are scaled on the rise above freestream (te - T_INF), so the gas never
    # drops below T_INF where te -> T_INF at the shoulders. Scaling te itself put a
    # sub-freestream stripe above and below the end caps.
    rise = te - T_INF
    T = np.where(in_bl, tw + (T_INF + 0.82 * rise - tw) * np.sqrt(np.clip(d / bl, 0, 1)), T)
    T = np.where(in_layer, T_INF + rise * (1 - 0.18 * (1 - (d - bl) / (dl - bl))), T)
    T = np.where(upstream, T_INF + rise * np.exp(-(d - dl) / 0.35), T)

    # Shoulder expansion: hottest where the surface turns parallel to the flow (c = 0),
    # fading on both sides, so there is no step at c = 0.
    t_flank = T_INF + 2200 * np.exp(-np.maximum(d, 0) / 1.2) * np.clip(1 - np.abs(c) / 0.35, 0, 1)
    T = np.where(d >= 0, np.maximum(T, t_flank), T)

    # Wake: march upstream along -x. k_near is the upstream distance to the body along
    # the closest ray, d_shadow the distance from the body's shadow (0 inside it), so
    # the wake fades sideways instead of stopping at a hard edge.
    d_shadow = np.full_like(x, np.inf, dtype=float)
    k_near = np.full_like(x, np.inf, dtype=float)
    for k in np.arange(1.0, wake_len, 1.5):
        dk, _, _ = body.signed_distance(x - k, y)
        dk = np.maximum(dk, 0.0)
        better = dk < d_shadow
        d_shadow = np.where(better, dk, d_shadow)
        k_near = np.where(better, k, k_near)
    # Leeward weight: 1 behind the body, 0 on the windward face, smooth across c = 0.
    w_lee = np.clip(0.5 - c / 0.4, 0, 1)
    t_wake = (T_INF + 1500 * np.exp(-k_near / 22) * np.exp(-np.maximum(d, 0) / 12)
              * np.exp(-d_shadow / 3.0) * w_lee)
    T = np.where(np.isfinite(k_near), np.maximum(T, t_wake), T)

    return np.where(d < 0, np.nan, T)


def wall_temperature(body: Stadium, n: int = 400):
    """Surface points and surface temperature around the outline (about n points,
    a quarter on each end cap and each straight side)."""
    pts = body.outline(offset=1e-3, n_arc=n // 4, n_side=n // 4)
    _, nx, _ = body.signed_distance(pts[:, 0], pts[:, 1])
    c = np.clip(-nx, 0, 1)
    tw = np.where(c > 0, T_INF + (T_WALL_MAX - T_INF) * c**0.8, 650.0)
    return pts, tw
