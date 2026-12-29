"""Coupled thermal protection: silica tile, felt/gap, 304-type stainless skin, 1D transient.

Solver choice (and why)
-----------------------
Implicit (backward Euler) finite volumes on a multi-layer stack, with a massless surface node
that carries the nonlinear radiating boundary  q_in(t) - eps*sigma*T_s^4.  Each time step solves
the nonlinear algebraic system with Newton's method (tridiagonal Jacobian, banded solve). Backward
Euler is first-order in time but unconditionally stable, which suits a stack whose layers differ
in diffusivity by a factor of ~10 (tile ~4e-7 m^2/s, steel ~4e-6 m^2/s) and a surface that can
jump by hundreds of K per step.  Conservation: the cell state is the enthalpy H(T) = integral of
rho*c dT (closed form), so the discrete energy balance holds exactly whatever c(T) is.

This is NOT the explicit single-slab fixed-surface-temperature solver of STUDY.md unit S5, which
is Fabian's own. That one and this one solve overlapping problems by different methods, so a
single-layer, constant-property, fixed-T_s case can be run through both and compared.

Jacobian: conductivity is evaluated at the current Newton iterate but its temperature derivative
is left out of the Jacobian (quasi-Newton). Convergence is judged on the true residual, so the
answer is unaffected; only the iteration count is.

Property sources: see PROPERTY_STATUS. The values are typical handbook-order numbers, labelled
ASSUMED with a range. The tile was compared on 2026-12-29 with NASA's entry for Shuttle LI-900 tile
(TPSX database, tpsx.arc.nasa.gov, material 1); the steel has not been checked against a table.
scripts/sensitivity.py runs every range below. Starship's real stack is not public.
"""
from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import solve_banded

from .atmosphere import atmosphere
from .correlations import SIGMA
from .trajectory import EntryConditions, TrajectoryResult, VehicleConfig, simulate

CP_AIR = 1005.0  # J/(kg K), constant-cp air; assumed (real value rises to ~1200 at 1500 K)

PROPERTY_STATUS = {
    "tile_k": "ASSUMED, k = 0.03 + 6e-11 T^3 W/mK (0.032 at 300 K, 0.09 at 1000 K); range x0.5 to x2. "
              "TPSX LI-900: 0.0476 +- 0.0086 through the thickness at standard conditions",
    "tile_rho": "144 kg/m3, TPSX LI-900 (measured, uncoated); range 140 to 350 for denser tiles",
    "tile_c": "ASSUMED 750 + 0.35 (T-300) J/kgK; range +-20 %. TPSX LI-900: 628 +- 84 at standard conditions",
    "tile_emissivity": "0.85, repo value (VehicleConfig.emissivity), assumed; TPSX LI-900: 0.88, uncoated",
    "felt_k_rho_c": "ASSUMED k 0.10 W/mK (conduction plus gap radiation), rho 100, c 1000; k range 0.05 to 0.3",
    "steel_k": "ASSUMED, 304L k = 14.9 + 0.0126 (T-300) W/mK; handbook order, range +-10 %",
    "steel_rho": "ASSUMED 7900 kg/m3; range 7800 to 8000",
    "steel_c": "ASSUMED 500 + 0.15 (T-300) J/kgK; range +-10 %",
    "thickness": "ASSUMED: tile 2 to 6 cm (base 4), felt 3 mm, skin 4 mm; Starship stack is not public",
    "initial_T": "ASSUMED 250 K tile and felt, skin 250 K (adiabatic case) or T_back (cryo case)",
    "cp_air": "ASSUMED constant 1005 J/kgK in the hot-wall factor",
    "heating_after_end": "ASSUMED zero heating after the trajectory ends at 10 km",
}


# ----------------------------------------------------------------------------- materials
@dataclass(frozen=True)
class Material:
    name: str
    rho: float
    k0: float          # k(T) = k0 + k1 (T-300) + k3 T^3
    k1: float
    k3: float
    c0: float          # c(T) = c0 + c1 (T-300)
    c1: float

    def k(self, T):
        return self.k0 + self.k1 * (T - 300.0) + self.k3 * T**3

    def c(self, T):
        return self.c0 + self.c1 * (T - 300.0)

    def enthalpy(self, T):
        """H(T) = integral_300^T rho c dT  [J/m^3]."""
        d = T - 300.0
        return self.rho * (self.c0 * d + 0.5 * self.c1 * d * d)

    def rho_c(self, T):
        return self.rho * self.c(T)


TILE = Material("silica tile (assumed)", 144.0, 0.03, 0.0, 6e-11, 750.0, 0.35)
FELT = Material("felt/gap (assumed)", 100.0, 0.10, 0.0, 0.0, 1000.0, 0.0)
STEEL_304L = Material("304L (assumed)", 7900.0, 14.9, 0.0126, 0.0, 500.0, 0.15)


@dataclass
class Layer:
    mat: Material
    thickness: float
    n: int


def default_stack(tile_m: float = 0.04, felt_m: float = 0.003, skin_m: float = 0.004) -> list[Layer]:
    return [
        Layer(TILE, tile_m, max(round(tile_m / 0.001), 8)),
        Layer(FELT, felt_m, 3),
        Layer(STEEL_304L, skin_m, 8),
    ]


# ----------------------------------------------------------------------------- solver
@dataclass
class WallResult:
    t: np.ndarray
    T_surf: np.ndarray
    T: np.ndarray                 # (nt, ncell)
    x: np.ndarray                 # cell centres from outer surface
    layer_of_cell: np.ndarray
    q_in: np.ndarray
    q_net_surface: np.ndarray     # q_in - radiated, W/m2
    energy_in: float              # integral of net surface flux, J/m2
    energy_out_back: float        # integral of back flux, J/m2
    stored: float                 # change in stored enthalpy, J/m2
    newton_iters: int = 0
    unconverged_steps: int = 0
    peak_back_flux: float = 0.0   # W/m2 into the held back boundary (0 if adiabatic)
    layers: list[Layer] = field(default_factory=list)
    T_back: float | None = None   # held back-face temperature, None if adiabatic

    @property
    def skin(self) -> int:
        """Index of the last layer (the steel skin)."""
        return len(self.layers) - 1

    def layer_mean(self, i: int) -> np.ndarray:
        return self.T[:, self.layer_of_cell == i].mean(axis=1)

    def layer_face(self, i: int, which: str) -> np.ndarray:
        """Temperature history at the outer ("first") or inner ("last") face of layer i.

        Interfaces: the value at which the two half cells carry the same flux,
        T = (G_a T_a + G_b T_b) / (G_a + G_b) with G = 2k/dx, i.e. the solver's own series
        resistance. The outermost face is the surface node. The back face is T_back when held,
        and the last cell centre when adiabatic (no flux, so no drop across the half cell).
        """
        if which not in ("first", "last"):
            raise ValueError("which must be 'first' or 'last'")
        idx = np.where(self.layer_of_cell == i)[0]
        a, b = (idx[0] - 1, idx[0]) if which == "first" else (idx[-1], idx[-1] + 1)
        if a < 0:
            return self.T_surf
        if b == len(self.layer_of_cell):
            return self.T[:, a] if self.T_back is None else np.full(len(self.t), self.T_back)

        def g(cell):
            layer = self.layers[self.layer_of_cell[cell]]
            return 2 * layer.mat.k(self.T[:, cell]) * layer.n / layer.thickness

        ga, gb = g(a), g(b)
        return (ga * self.T[:, a] + gb * self.T[:, b]) / (ga + gb)


def solve_wall(
    layers: list[Layer],
    t_grid: np.ndarray,
    q_in_fn: Callable[[float, float], float] | Callable[[float], float],
    emissivity: float | Callable[[float], float] = 0.85,
    back: str = "adiabatic",
    T_back: float = 100.0,
    T_init: float = 250.0,
    T_init_skin: float | None = None,
    T_sink: float = 0.0,
    hot_wall: bool = False,
    tol: float = 1e-5,
    max_newton: int = 30,
) -> WallResult:
    """Backward-Euler finite volumes with a nonlinear radiating surface node.

    q_in_fn(t) gives the incident flux [W/m2]. If hot_wall is True it is called as q_in_fn(t, T_s)
    so the caller can apply a wall-temperature correction. T_s is the value from the previous
    time step (explicit lag, held fixed inside the Newton loop): the correction is clipped and
    has kinks that made Newton cycle when it was solved implicitly, and its sensitivity is about
    1e-4 per K at peak heating, so the lag costs less than 1 K at 1 s steps.
    back: 'adiabatic' or 'fixed' (Dirichlet T_back at the back face of the last cell).
    emissivity: a number, or a function of the hottest surface temperature reached so far [K], for
    a metal whose emissivity rises as it oxidizes and does not fall again on cooling. Like the
    hot-wall factor it is taken from the previous step.
    """
    eps_fn = emissivity if callable(emissivity) else None
    mats, dx, lay = [], [], []
    for li, L in enumerate(layers):
        mats += [L.mat] * L.n
        dx += [L.thickness / L.n] * L.n
        lay += [li] * L.n
    n = len(dx)
    dx = np.array(dx)
    lay = np.array(lay)
    x = np.cumsum(dx) - 0.5 * dx

    def kvec(T):
        return np.array([m.k(Ti) for m, Ti in zip(mats, T)])

    def hvec(T):
        return np.array([m.enthalpy(Ti) for m, Ti in zip(mats, T)])

    def rcvec(T):
        return np.array([m.rho_c(Ti) for m, Ti in zip(mats, T)])

    T = np.full(n, T_init, dtype=float)
    if T_init_skin is not None:
        T[lay == len(layers) - 1] = T_init_skin
    elif back == "fixed":
        T[lay == len(layers) - 1] = T_back
    Ts = float(T[0])
    nt = len(t_grid)
    Tout = np.zeros((nt, n))
    Tsout = np.zeros(nt)
    qin = np.zeros(nt)
    qnet = np.zeros(nt)
    Tout[0] = T
    Tsout[0] = Ts
    H0 = hvec(T) * dx
    E_in = 0.0
    E_back = 0.0
    iters = 0
    bad = 0
    qb_peak = 0.0

    def qfun(t, ts):
        return q_in_fn(t, ts) if hot_wall else q_in_fn(t)

    qin[0] = qfun(t_grid[0], Ts)
    T_hot = Ts
    for s in range(1, nt):
        dt = t_grid[s] - t_grid[s - 1]
        tn = t_grid[s]
        Hn = hvec(T)
        Tk = T.copy()
        Tsk = Ts
        q_lag = qfun(tn, Ts)
        T_hot = max(T_hot, Ts)
        if eps_fn is not None:
            emissivity = eps_fn(T_hot)
        for it in range(max_newton):  # noqa: B007  (read after the loop, for the iteration count)
            k = kvec(Tk)
            # conductances between cell i and i+1 (W/m2K), series half-cell resistances
            g = 1.0 / (dx[:-1] / (2 * k[:-1]) + dx[1:] / (2 * k[1:]))
            g_s = 2 * k[0] / dx[0]                   # surface node to cell 0
            q_s = q_lag
            # unknown vector u = [Ts, T0..T_{n-1}], size n+1
            res = np.zeros(n + 1)
            res[0] = q_s - emissivity * SIGMA * (Tsk**4 - T_sink**4) - g_s * (Tsk - Tk[0])
            flux = np.zeros(n + 1)   # flux from node j-1 into node j, indexed on cells (1..n)
            flux[1] = g_s * (Tsk - Tk[0])
            flux[2:n + 1] = g * (Tk[:-1] - Tk[1:])
            out = np.zeros(n)
            out[:-1] = flux[2:n + 1]
            if back == "fixed":
                g_b = 2 * k[-1] / dx[-1]
                out[-1] = g_b * (Tk[-1] - T_back)
            res[1:] = (hvec(Tk) - Hn) * dx / dt - (flux[1:n + 1] - out)
            if np.max(np.abs(res)) < tol:
                break
            # Jacobian (tridiagonal, quasi-Newton: dk/dT dropped)
            ab = np.zeros((3, n + 1))
            ab[1, 0] = -4 * emissivity * SIGMA * Tsk**3 - g_s
            rc = rcvec(Tk)
            diag = rc * dx / dt
            ab[1, 1:] = diag
            ab[1, 1] += g_s
            ab[1, 1:n] += g
            ab[1, 2:n + 1] += g
            if back == "fixed":
                ab[1, n] += g_b
            if n > 1:
                ab[0, 2:n + 1] = -g              # super-diagonal for rows 1..n-1
                ab[2, 1:n] = -g                  # sub-diagonal
            ab[2, 0] = -g_s                      # d res(cell 0) / d Ts
            ab[0, 1] = g_s                       # d res(surface) / d T0
            du = solve_banded((1, 1), ab, -res)
            Tsk += du[0]
            Tk = Tk + du[1:]
            Tsk = max(Tsk, 1.0)
        else:
            bad += 1
        iters += it + 1
        # energy accounting (backward Euler: end-of-step fluxes)
        k = kvec(Tk)
        g_s = 2 * k[0] / dx[0]
        q_s = q_lag
        net = q_s - emissivity * SIGMA * (Tsk**4 - T_sink**4)
        E_in += net * dt
        if back == "fixed":
            qb = (2 * k[-1] / dx[-1]) * (Tk[-1] - T_back)
            E_back += qb * dt
            qb_peak = max(qb_peak, qb)
        T, Ts = Tk, Tsk
        Tout[s], Tsout[s], qin[s], qnet[s] = T, Ts, q_s, net
    qnet[0] = qnet[1]
    stored = float(np.sum(hvec(T) * dx - H0))
    return WallResult(np.asarray(t_grid), Tsout, Tout, x, lay, qin, qnet, E_in, E_back, stored, iters, bad,
                      qb_peak, layers, T_back if back == "fixed" else None)


# ----------------------------------------------------------------------------- heating input
def hot_wall_factor(v: float, T_inf: float, T_w: float, T_cold: float = 300.0) -> float:
    """Ratio q_hot / q_cold = (h0 - h_w) / (h0 - h_cold), h = cp T, h0 = V^2/2 + cp T_inf.

    Basis: Fay and Riddell (1958), doi:10.2514/8.7517, give stagnation heating proportional to
    (h_0 - h_w). The Sutton-Graves value in this repo is a cold-wall (~300 K) number, so the
    ratio form is used. Constant cp is an assumption (CP_AIR). Clipped to [0, 1].
    Returns 0 when h0 <= h_w (the wall is hotter than the gas can make it, so no convective
    heating; cooling is not modelled). Otherwise returns 1 when h0 <= h_cold, late in the flight,
    where q is negligible and the ratio is ill-conditioned.
    """
    h0 = 0.5 * v * v + CP_AIR * T_inf
    if h0 <= CP_AIR * T_w:
        return 0.0
    if h0 <= CP_AIR * T_cold:
        return 1.0
    return float(np.clip((h0 - CP_AIR * T_w) / (h0 - CP_AIR * T_cold), 0.0, 1.0))


def heating_history(res: TrajectoryResult, t_end: float):
    """Return (q_cold(t), (V,T_inf)(t)) interpolators; q = 0 after the trajectory ends."""
    t, q, v, h = res.t, res.q_conv, res.v, res.h
    tinf = np.array([atmosphere(z).T for z in h])

    def q_cold(tt: float) -> float:
        return float(np.interp(tt, t, q, right=0.0))

    def state(tt: float):
        return float(np.interp(tt, t, v)), float(np.interp(tt, t, tinf))

    return q_cold, state


def run_case(
    bank_deg: float = 0.0,
    tile_m: float = 0.04,
    back: str = "adiabatic",
    hot_wall: bool = False,
    t_total: float = 6000.0,
    dt: float = 1.0,
    traj: TrajectoryResult | None = None,
    T_back: float = 100.0,
    skin_m: float = 0.004,
    bare: bool = False,
    bare_emissivity: float | Callable[[float], float] = 0.5,
    layers: list[Layer] | None = None,
    q_scale: float = 1.0,
) -> tuple[WallResult, TrajectoryResult]:
    """One wall history on one trajectory.

    layers replaces the default stack (sensitivity runs). q_scale multiplies the heating at all
    times: 1 is the fully catalytic Sutton-Graves value, below 1 a wall that recombines less.
    """
    traj = traj or simulate(VehicleConfig(bank_deg=bank_deg), EntryConditions())
    veh = VehicleConfig(bank_deg=bank_deg)
    q_cold, state = heating_history(traj, t_total)
    t_end = float(traj.t[-1])

    if hot_wall:
        def qfn(t, ts):
            qc = q_cold(t)
            if t > t_end:
                return 0.0
            v, tinf = state(t)
            return q_scale * qc * hot_wall_factor(v, tinf, ts)
    else:
        def qfn(t):
            return q_scale * q_cold(t)

    grid = np.arange(0.0, t_total + dt, dt)
    layers = layers or default_stack(tile_m=tile_m, skin_m=skin_m)
    eps = veh.emissivity
    if bare:  # tile lost: steel skin exposed, ASSUMED oxidised-steel emissivity 0.5 (range 0.3 to 0.8)
        layers = [layers[-1]]
        eps = bare_emissivity
    w = solve_wall(layers, grid, qfn, emissivity=eps, back=back, T_back=T_back, hot_wall=hot_wall)
    return w, traj


# ----------------------------------------------------------------------------- metallurgy
# 425-815 C is the commonly quoted range. The IMOA/Nickel Institute fabrication guide (section 3.3)
# gives 425-900 C for carbide precipitation in 200 and 300 series steels.
SENSITIZATION_RANGE_K = (425.0 + 273.15, 815.0 + 273.15)


def time_in_range(t: np.ndarray, T: np.ndarray, lo: float, hi: float) -> float:
    """Time [s] with lo <= T <= hi, linear interpolation of the crossings between samples."""
    tot = 0.0
    for i in range(len(t) - 1):
        a, b = T[i], T[i + 1]
        dt = t[i + 1] - t[i]
        if a == b:
            if lo <= a <= hi:
                tot += dt
            continue
        # fraction of the step with T in [lo, hi], T linear in the step
        f0, f1 = (lo - a) / (b - a), (hi - a) / (b - a)
        fa, fb = min(f0, f1), max(f0, f1)
        tot += dt * max(0.0, min(1.0, fb) - max(0.0, fa))
    return tot


def scheil_sum(t: np.ndarray, T: np.ndarray, t_c: Callable[[float], float]) -> float:
    """Scheil additivity: sum of dt / t_c(T) along the history (trapezoid on the rate).

    t_c(T) [s] is the isothermal time to the transformation (here: carbide precipitation to a
    defined sensitized state) at temperature T, supplied by the caller; return math.inf where
    no precipitation occurs. A sum of 1 marks the onset. Scheil (1935),
    doi:10.1002/srin.193500186 (additivity for austenite decomposition; applying it to carbide
    precipitation under non-isothermal history is an approximation).
    """
    rate = np.array([0.0 if math.isinf(tc := t_c(float(Ti))) else 1.0 / tc for Ti in T])
    return float(np.sum(0.5 * (rate[1:] + rate[:-1]) * np.diff(t)))


def ccurve(t_nose: float, T_nose: float, width: float, lo: float | None = None, hi: float | None = None):
    """ASSUMED, illustrative C-curve: ln t_c = ln t_nose + ((T - T_nose)/width)^2, inf outside [lo, hi]."""
    lo = SENSITIZATION_RANGE_K[0] if lo is None else lo
    hi = SENSITIZATION_RANGE_K[1] if hi is None else hi

    def f(T: float) -> float:
        if T < lo or T > hi:
            return math.inf
        return t_nose * math.exp(((T - T_nose) / width) ** 2)

    return f


# Assumed illustrative curves (not measured). 304: nose 10 min at 900 K; 304L: 100x longer.
# One published point: about 1 h at the fastest temperature for 304 with 0.042 % C (IMOA guide,
# section 12.1.7). The 10 min nose is the short end, for higher carbon.
T_NOSE_304_PUBLISHED_S = 3600.0
CCURVE_304 = {"t_nose": 600.0, "T_nose": 900.0, "width": 110.0}
CCURVE_304L = {"t_nose": 6.0e4, "T_nose": 900.0, "width": 110.0}

# 304 thermal contraction 293 -> 90 K: ASSUMED 0.26 to 0.29 % (NIST cryogenic data not reachable
# this session, so not verified). Used as a range only.
CONTRACTION_293_TO_90K_ASSUMED = (0.0026, 0.0029)
