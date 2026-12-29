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
    Sutton & Graves (1971), NASA TR R-376: axisymmetric bodies, 2.3-116 MJ/kg, 0.001-100 atm,
    walls at 300 and 1111 K. This short form assumes a fully catalytic wall and h_w << h_0
    (NASA TFAWS 2012 aerothermodynamics course); for a hot wall multiply by 1 - h_w/h_0.
    """
    return K_SUTTON_GRAVES_EARTH * math.sqrt(rho / r_n) * v**3


K_TR376_AIR = 0.1113  # kg/(s m^1.5 atm^0.5), Sutton & Graves (1971), NASA TR R-376, Table II


def sutton_graves_enthalpy(p_stag: float, r_n: float, h0: float, h_wall: float) -> float:
    """Sphere stagnation heating [W/m^2] in the original form, q = K sqrt(p_s / R) (h_0 - h_w).

    Sutton & Graves (1971), NASA TR R-376: gas mixtures in chemical equilibrium, 0.001-100 atm,
    2.3-116 MJ/kg, walls at 300 and 1111 K. p_stag in Pa, enthalpies in J/kg. Unlike
    sutton_graves it keeps the wall enthalpy, so it applies to a hot wall.
    """
    return K_TR376_AIR * math.sqrt(p_stag / 101325.0 / r_n) * (h0 - h_wall)


def cylinder_stagnation_line(q_sphere: float) -> float:
    """Stagnation-line heating on an infinite cylinder of the same radius.

    Fay-Riddell scaling: velocity gradient for a 2D cylinder gives
    roughly q_cyl ~ q_sphere / sqrt(2). Fitted boundary-layer solutions differ from that
    ratio by about 5 % (NTRS 19900008232, eqs. 32 and 36a).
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
    Real-gas (dissociating) shock layers are thinner by roughly 30-50 %: the HEG shock-tunnel
    cylinder (45 mm radius, air) measured 35 % at 4.8 km/s and 44 % at 6.0 km/s (Karl et al.
    2003, quoted in arXiv:2611.19410). Not checked for a body as large as this one.
    """
    if body == "sphere":
        return r_n * 0.143 * math.exp(3.24 / mach**2)
    if body == "cylinder":
        return r_n * 0.386 * math.exp(4.67 / mach**2)
    raise ValueError("body must be 'sphere' or 'cylinder'")


def billig_shock_shape(
    r_n: float, mach: float, theta_deg: float, standoff: float | None = None,
) -> float:
    """Distance [m] from a cylinder to its bow shock along the ray at theta_deg from stagnation.

    Billig (1967), J. Spacecraft Rockets 4(6), 822-823, hyperbola fitted to perfect-gas
    (gamma = 1.4) shocks:
        x = R + D - Rc cot^2(b) [sqrt(1 + y^2 tan^2(b) / Rc^2) - 1]
        Rc / R = 1.386 exp(1.8 / (M - 1)^0.75)   (cylinder)
    with b the shock angle far downstream, taken as the Mach angle for a blunt cylinder.
    `standoff` replaces the perfect-gas D when a thinner real-gas layer is expected; the
    nose radius Rc is still the perfect-gas one, so away from theta = 0 the result is an
    estimate for sizing a mesh, not a validated shape. For theta from 0 to 90 deg.
    """
    if not 0.0 <= theta_deg <= 90.0:
        raise ValueError("theta_deg must be between 0 and 90")
    d = billig_standoff(r_n, mach) if standoff is None else standoff
    rc = r_n * 1.386 * math.exp(1.8 / (mach - 1.0) ** 0.75)
    t2 = math.tan(math.asin(1.0 / mach)) ** 2
    c, s = math.cos(math.radians(theta_deg)), math.sin(math.radians(theta_deg))

    def outside(r: float) -> bool:
        y = r * s
        return r * c > r_n + d - rc / t2 * (math.sqrt(1.0 + y * y * t2 / rc**2) - 1.0)

    lo, hi = r_n, 2.0 * (r_n + d)
    while not outside(hi):
        hi *= 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if outside(mid) else (mid, hi)
    return hi - r_n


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
