"""U.S. Standard Atmosphere 1976, 0-86 km (geopotential layers), exponential above.

Returns temperature [K], pressure [Pa], density [kg/m^3], speed of sound [m/s].
"""
from __future__ import annotations

import math
from dataclasses import dataclass

G0 = 9.80665          # m/s^2
R_AIR = 287.053       # J/(kg K)
GAMMA = 1.4
R_EARTH = 6_356_766.0  # m, value used by USSA-76 for geopotential conversion

# (base geopotential altitude [m], base temperature [K], lapse rate [K/m])
_LAYERS = [
    (0.0, 288.15, -0.0065),
    (11_000.0, 216.65, 0.0),
    (20_000.0, 216.65, 0.001),
    (32_000.0, 228.65, 0.0028),
    (47_000.0, 270.65, 0.0),
    (51_000.0, 270.65, -0.0028),
    (71_000.0, 214.65, -0.002),
    (84_852.0, 186.946, 0.0),
]
_P0 = 101_325.0


def _base_pressures() -> list[float]:
    ps = [_P0]
    for i in range(1, len(_LAYERS)):
        hb, tb, lb = _LAYERS[i - 1]
        h = _LAYERS[i][0]
        ps.append(_layer_pressure(ps[-1], tb, lb, h - hb))
    return ps


def _layer_pressure(pb: float, tb: float, lb: float, dh: float) -> float:
    if lb == 0.0:
        return pb * math.exp(-G0 * dh / (R_AIR * tb))
    return pb * (tb / (tb + lb * dh)) ** (G0 / (R_AIR * lb))


_PB = _base_pressures()


@dataclass(frozen=True)
class AtmState:
    T: float
    p: float
    rho: float
    a: float


def atmosphere(z: float) -> AtmState:
    """Atmospheric state at geometric altitude z [m]."""
    z = max(z, 0.0)
    h = R_EARTH * z / (R_EARTH + z)  # geopotential altitude
    if h <= _LAYERS[-1][0]:
        i = max(k for k, layer in enumerate(_LAYERS) if layer[0] <= h)
        hb, tb, lb = _LAYERS[i]
        T = tb + lb * (h - hb)
        p = _layer_pressure(_PB[i], tb, lb, h - hb)
    else:
        # Isothermal extrapolation above 86 km: adequate for entry-interface
        # density order of magnitude, not for orbital decay work.
        hb, tb, _ = _LAYERS[-1]
        T = tb
        p = _PB[-1] * math.exp(-G0 * (h - hb) / (R_AIR * tb))
    rho = p / (R_AIR * T)
    return AtmState(T=T, p=p, rho=rho, a=math.sqrt(GAMMA * R_AIR * T))
