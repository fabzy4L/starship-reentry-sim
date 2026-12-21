"""Checks for the study track (STUDY.md). Each test skips until its function is written."""
import math

import numpy as np
import pytest
from scipy.special import erf

from reentry import study


def call(fn, *args, **kw):
    try:
        return fn(*args, **kw)
    except NotImplementedError:
        pytest.skip(f"{fn.__name__} not written yet")


# S1
def test_oblique_shock_m2_theta10():
    beta = call(study.oblique_shock_beta, 2.0, math.radians(10.0))
    assert math.degrees(beta) == pytest.approx(39.31, abs=0.02)


def test_max_deflection_m2():
    assert math.degrees(call(study.max_deflection, 2.0)) == pytest.approx(22.97, abs=0.02)


# S2
def test_scale_height_at_peak_heating():
    assert call(study.scale_height, 237.36) == pytest.approx(6948, rel=2e-3)


# S3
def test_allen_eggers_peak():
    a_max, h = call(study.allen_eggers_peak, 7600.0, math.radians(-20.0), 230.77, 7000.0)
    assert a_max == pytest.approx(519.1, rel=5e-3)
    assert h == pytest.approx(32_820, rel=5e-3)


# S5
def test_tile_fd_matches_erf_solution():
    alpha, t_end = 5e-7, 60.0
    x, T = call(study.tile_temperature_fd, alpha, 0.05, t_end, 1500.0, 300.0)
    exact = 1500.0 + (300.0 - 1500.0) * erf(0.005 / (2 * math.sqrt(alpha * t_end)))  # 922 K
    assert np.interp(0.005, x, T) == pytest.approx(exact, rel=0.01)


# S6
R_N2 = 8.314462618 / 0.0280134
THETA_V_N2 = 3395.0


def test_e_vib_classical_limit():
    t = 100 * THETA_V_N2
    assert call(study.e_vib, t, THETA_V_N2, R_N2) == pytest.approx(R_N2 * t, rel=0.01)


def test_e_vib_frozen_at_low_t():
    assert call(study.e_vib, 0.05 * THETA_V_N2, THETA_V_N2, R_N2) < 1e-6 * R_N2 * THETA_V_N2


# Fill in from NIST-JANAF yourself (T [K]: K_p for X2 <-> 2X, 1 bar), then remove the skip.
JANAF_KP = {"O2": {}, "N2": {}}


@pytest.mark.parametrize("species", ["O2", "N2"])
def test_kp_against_janaf(species):
    if not JANAF_KP[species]:
        pytest.skip("add NIST-JANAF reference values first")
    for t, kp_ref in JANAF_KP[species].items():
        assert call(study.kp_dissociation, t, species) == pytest.approx(kp_ref, rel=0.05)
