"""Planar 3-DOF entry over a spherical, non-rotating Earth.

State: [V, gamma, h, s]  (speed, flight-path angle, altitude, downrange)
Lift is applied with a constant bank angle. All vehicle numbers are
ASSUMPTIONS, not SpaceX data; edit VehicleConfig.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import solve_ivp

from .atmosphere import atmosphere
from .correlations import (
    cylinder_stagnation_line,
    radiative_equilibrium_temp,
    sutton_graves,
    swept_cylinder,
)

MU_EARTH = 3.986004418e14
R_E = 6_371_000.0


@dataclass
class VehicleConfig:
    mass: float = 120_000.0       # kg, assumed return mass
    ref_area: float = 400.0       # m^2, ~ planform at high AoA (assumed)
    cd: float = 1.3               # assumed
    lift_to_drag: float = 0.25    # assumed
    bank_deg: float = 0.0
    nose_radius: float = 4.5      # m, hull radius
    alpha_deg: float = 65.0
    emissivity: float = 0.85


@dataclass
class EntryConditions:
    v0: float = 7600.0            # m/s at entry interface
    gamma0_deg: float = -1.2
    h0: float = 120_000.0
    h_end: float = 10_000.0


@dataclass
class TrajectoryResult:
    t: np.ndarray
    v: np.ndarray
    gamma: np.ndarray
    h: np.ndarray
    s: np.ndarray
    q_conv: np.ndarray = field(default_factory=lambda: np.array([]))
    t_wall: np.ndarray = field(default_factory=lambda: np.array([]))
    g_load: np.ndarray = field(default_factory=lambda: np.array([]))
    reached_h_end: bool = True    # False if the run stopped before descending to h_end (skip-out)

    def peak(self) -> dict[str, float]:
        i = int(np.argmax(self.q_conv))
        j = int(np.argmax(self.g_load))
        return {
            "peak_q_MW_m2": float(self.q_conv[i] / 1e6),
            "alt_at_peak_q_km": float(self.h[i] / 1e3),
            "v_at_peak_q_km_s": float(self.v[i] / 1e3),
            "peak_t_wall_K": float(self.t_wall.max()),
            "peak_g": float(self.g_load[j]),
            "alt_at_peak_g_km": float(self.h[j] / 1e3),
        }


def _rhs(_t, y, veh: VehicleConfig):
    v, gam, h, _s = y
    r = R_E + h
    g = MU_EARTH / r**2
    rho = atmosphere(h).rho
    qdyn = 0.5 * rho * v * v
    drag = qdyn * veh.cd * veh.ref_area
    lift = drag * veh.lift_to_drag
    m = veh.mass
    dv = -drag / m - g * math.sin(gam)
    dgam = (lift * math.cos(math.radians(veh.bank_deg))) / (m * v) - (g / v - v / r) * math.cos(gam)
    dh = v * math.sin(gam)
    ds = v * math.cos(gam) * R_E / r
    return [dv, dgam, dh, ds]


T_MAX = 4000.0  # s, integration limit


def simulate(veh: VehicleConfig | None = None, ec: EntryConditions | None = None) -> TrajectoryResult:
    """Integrate from entry interface down to ec.h_end.

    A shallow or fast entry can skip out and never come down. The run then stops at
    T_MAX with reached_h_end = False and a RuntimeWarning; its peaks cover only the
    part that was flown.
    """
    veh = veh or VehicleConfig()
    ec = ec or EntryConditions()

    def ground(_t, y, *_):
        return y[2] - ec.h_end

    ground.terminal = True
    ground.direction = -1

    sol = solve_ivp(
        _rhs, (0, T_MAX), [ec.v0, math.radians(ec.gamma0_deg), ec.h0, 0.0],
        args=(veh,), events=ground, max_step=1.0, rtol=1e-7, atol=1e-6,
    )
    reached = sol.status == 1  # 1 = the h_end event ended the run
    if not reached:
        warnings.warn(
            f"trajectory did not reach {ec.h_end / 1e3:.0f} km: stopped at t = {sol.t[-1]:.0f} s, "
            f"h = {sol.y[2, -1] / 1e3:.0f} km ({sol.message})", RuntimeWarning, stacklevel=2)
    v, gam, h, s = sol.y
    rho = np.array([atmosphere(z).rho for z in h])
    sweep = math.radians(90.0 - veh.alpha_deg)
    q = np.array([
        swept_cylinder(cylinder_stagnation_line(sutton_graves(r_, v_, veh.nose_radius)), sweep)
        for r_, v_ in zip(rho, v)
    ])
    tw = np.array([radiative_equilibrium_temp(qi, veh.emissivity) for qi in q])
    decel = 0.5 * rho * v**2 * veh.cd * veh.ref_area * math.hypot(1, veh.lift_to_drag) / veh.mass
    return TrajectoryResult(sol.t, v, gam, h, s, q, tw, decel / 9.80665, reached)
