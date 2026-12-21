"""Study-track functions (see STUDY.md). Fabian writes these; the stubs only fix the
signatures and units. Each raises NotImplementedError until done, and its tests skip
until then.
"""
from __future__ import annotations

import numpy as np


# S1 Shocks
def oblique_shock_beta(mach: float, theta: float, gamma: float = 1.4) -> float:
    """Weak-solution shock angle beta [rad] for deflection theta [rad]."""
    raise NotImplementedError


def max_deflection(mach: float, gamma: float = 1.4) -> float:
    """Largest deflection angle [rad] with an attached oblique shock."""
    raise NotImplementedError


# S2 Atmosphere
def scale_height(t: float) -> float:
    """Isothermal scale height [m] for air at temperature t [K]."""
    raise NotImplementedError


# S3 Entry dynamics
def allen_eggers_peak(v_entry: float, gamma_entry: float, beta: float, h_scale: float,
                      rho0: float = 1.225) -> tuple[float, float]:
    """Ballistic entry: (peak deceleration [m/s^2], altitude of the peak [m]).

    gamma_entry [rad] is the entry flight-path angle (negative going down); beta = m/(C_D A).
    """
    raise NotImplementedError


# S5 Tile conduction
def tile_temperature_fd(alpha: float, thickness: float, t_end: float, t_surface: float,
                        t_init: float, nx: int = 201, dt: float | None = None
                        ) -> tuple[np.ndarray, np.ndarray]:
    """Explicit finite-difference 1D conduction in a slab, x = 0 at the heated surface.

    Surface held at t_surface from t = 0, back face adiabatic. Returns (x [m], T [K])
    at t_end. dt None means choose a stable step.
    """
    raise NotImplementedError


# S6 Statistical thermodynamics
def e_vib(t: float, theta_v: float, r_gas: float) -> float:
    """Vibrational energy per unit mass [J/kg], harmonic oscillator."""
    raise NotImplementedError


def kp_dissociation(t: float, species: str) -> float:
    """Equilibrium constant K_p (reference pressure 1 bar) for X2 <-> 2X, species 'N2' or 'O2'."""
    raise NotImplementedError
