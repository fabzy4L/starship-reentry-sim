"""Engineering correlations for hypersonic entry aerothermodynamics.

Every function states its source and validity range. These are screening
tools: they bracket what CFD should return, they do not replace it.
"""
from __future__ import annotations

import math

SIGMA = 5.670374419e-8  # Stefan-Boltzmann, W/(m^2 K^4)

# Sutton & Graves (1971), Earth air, SI units -> q in W/m^2
K_SUTTON_GRAVES_EARTH = 1.7415e-4


def sutton_graves(rho: float, v: float, r_n: float) -> float:
    """Stagnation-point convective heat flux on a sphere [W/m^2].

    q = k * sqrt(rho / R_n) * V^3, cold-wall, laminar, equilibrium air.
    """
    return K_SUTTON_GRAVES_EARTH * math.sqrt(rho / r_n) * v**3


def cylinder_stagnation_line(q_sphere: float) -> float:
    """Stagnation-line heating on an infinite cylinder of the same radius.

    Fay-Riddell scaling: velocity gradient for a 2D cylinder gives
    roughly q_cyl ~ q_sphere / sqrt(2).
    """
    return q_sphere / math.sqrt(2.0)


def swept_cylinder(q_unswept: float, sweep_rad: float, n: float = 1.5) -> float:
    """Leading-edge heating reduced by sweep angle Lambda: q * cos^n(Lambda).

    n ~ 1.1-1.5 depending on the source (Beckwith & Gallagher). For a
    belly-first body at angle of attack alpha, Lambda = 90 deg - alpha.
    """
    return q_unswept * math.cos(sweep_rad) ** n


def billig_standoff(r_n: float, mach: float, body: str = "cylinder") -> float:
    """Shock standoff distance [m] (Billig 1967, perfect gas gamma = 1.4).

    sphere:   Delta/R = 0.143 exp(3.24 / M^2)
    cylinder: Delta/R = 0.386 exp(4.67 / M^2)
    Real-gas (dissociating) shock layers are thinner by roughly 30-50 %.
    """
    if body == "sphere":
        return r_n * 0.143 * math.exp(3.24 / mach**2)
    if body == "cylinder":
        return r_n * 0.386 * math.exp(4.67 / mach**2)
    raise ValueError("body must be 'sphere' or 'cylinder'")


def normal_shock(mach: float, gamma: float = 1.4) -> dict[str, float]:
    """Calorically perfect normal-shock jump ratios.

    Above Mach ~8 the perfect-gas T2/T1 grossly overpredicts the real
    post-shock temperature because dissociation absorbs energy. Use it as
    an upper bound and to illustrate the frozen shock-front overshoot.
    Raises ValueError below Mach 1, where the relations describe an expansion
    shock (entropy would fall), not a flow.
    """
    if mach < 1.0:
        raise ValueError(f"normal_shock needs mach >= 1, got {mach}")
    m2 = mach * mach
    p_ratio = 1 + 2 * gamma / (gamma + 1) * (m2 - 1)
    rho_ratio = (gamma + 1) * m2 / ((gamma - 1) * m2 + 2)
    t_ratio = p_ratio / rho_ratio
    m_down = math.sqrt((1 + 0.5 * (gamma - 1) * m2) / (gamma * m2 - 0.5 * (gamma - 1)))
    return {"p2_p1": p_ratio, "rho2_rho1": rho_ratio, "T2_T1": t_ratio, "M2": m_down}


def radiative_equilibrium_temp(q_conv: float, emissivity: float = 0.85) -> float:
    """Surface temperature [K] where re-radiation balances convective input.

    eps * sigma * T^4 = q  (no conduction into the TPS; conservative-high).
    """
    return (q_conv / (emissivity * SIGMA)) ** 0.25


def ballistic_coefficient(mass: float, cd: float, area: float) -> float:
    """beta = m / (C_D A) [kg/m^2]."""
    return mass / (cd * area)


R_AIR = 287.053
GAMMA_AIR = 1.4


def sutherland_air(t: float) -> float:
    """Dynamic viscosity of air [Pa s], Sutherland's law (mu_ref 1.716e-5 at 273.15 K, S = 110.4 K).

    Fitted for roughly 100-1900 K in undissociated air. Used here only at the wall,
    where the tile keeps the gas below ~1,700 K.
    """
    return 1.458e-6 * t**1.5 / (t + 110.4)


def wall_cell_reynolds(rho_inf: float, v_normal: float, t_wall: float, dy: float) -> float:
    """Cell Reynolds number Re_cell = rho_w a_w dy / mu_w at a stagnation line [-].

    Hand estimate, not a solver output: wall pressure from Newtonian theory
    (p_w ~ rho_inf V_n^2, within ~5 % of the normal-shock stagnation pressure at
    M > 10), ideal-gas density and frozen sound speed at the wall temperature.
    For a swept cylinder use the crossflow velocity V_n = V sin(alpha).
    Mesh gate used in this repo: Re_cell <~ 1 for wall heat flux (the usual
    hypersonic guidance; see e.g. Papadopoulos et al. 1999, Appl. Math. Model. 23).
    """
    p_w = rho_inf * v_normal**2
    rho_w = p_w / (R_AIR * t_wall)
    a_w = (GAMMA_AIR * R_AIR * t_wall) ** 0.5
    return rho_w * a_w * dy / sutherland_air(t_wall)


def wall_cell_height(rho_inf: float, v_normal: float, t_wall: float, re_cell: float = 1.0) -> float:
    """First-cell height [m] that gives the target cell Reynolds number (inverse of the above)."""
    return re_cell / wall_cell_reynolds(rho_inf, v_normal, t_wall, 1.0)
