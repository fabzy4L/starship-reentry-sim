import math

import numpy as np
import pytest

from reentry import tps
from reentry.correlations import SIGMA, radiative_equilibrium_temp


def _const(rho=1000.0, k=2.0, c=800.0):
    return tps.Material("const", rho, k, 0.0, 0.0, c, 0.0)


def test_no_flux_slab_keeps_its_heat():
    # no heating, zero emissivity, adiabatic back: total enthalpy is conserved exactly
    # even with temperature-dependent k and c and a non-uniform start.
    L = [tps.Layer(tps.TILE, 0.02, 20), tps.Layer(tps.STEEL_304L, 0.004, 8)]
    t = np.arange(0.0, 200.0, 1.0)
    # a 20 s pulse makes the state non-uniform; afterwards nothing enters or leaves
    w = tps.solve_wall(L, t, lambda tt: 1.0e5 if tt < 20 else 0.0, emissivity=0.0)
    assert w.energy_in == pytest.approx(w.stored, rel=1e-8)
    assert w.energy_in == pytest.approx(1.0e5 * 20, rel=0.06)  # step edge falls inside one dt


def test_constant_flux_energy_balance():
    L = [tps.Layer(_const(), 0.05, 25)]
    t = np.arange(0.0, 500.0, 5.0)
    w = tps.solve_wall(L, t, lambda tt: 2.0e4, emissivity=0.0)
    assert w.stored == pytest.approx(2.0e4 * (t[-1] - t[0]), rel=1e-6)
    assert w.energy_out_back == 0.0


def test_two_layer_steady_state_series_resistance():
    A, B = _const(k=0.5), _const(k=15.0)
    L = [tps.Layer(A, 0.03, 15), tps.Layer(B, 0.004, 8)]
    Tb, q = 300.0, 1.5e4
    t = np.arange(0.0, 4.0e5, 2000.0)  # backward Euler: large steps reach steady state
    w = tps.solve_wall(L, t, lambda tt: q, emissivity=0.0, back="fixed", T_back=Tb, T_init=300.0)
    # flux q passes straight to the held back face; cell-centre-to-face half cell included
    r_b_half = 0.004 / 8 / 2 / 15.0
    T_face_back = Tb
    T_last_cell = T_face_back + q * r_b_half
    assert w.T[-1, -1] == pytest.approx(T_last_cell, rel=1e-6)
    # interface temperature: back face + q * R_B
    T_if = Tb + q * 0.004 / 15.0
    # temperature at the A/B interface from the two cells either side of it
    cA, cB = w.T[-1, 14], w.T[-1, 15]
    dA, dB = 0.03 / 15, 0.004 / 8
    rA, rB = dA / 2 / 0.5, dB / 2 / 15.0
    assert cB + q * rB == pytest.approx(T_if, rel=1e-6)
    assert cA - q * rA == pytest.approx(T_if, rel=1e-6)
    # layer_face reconstructs the same interface from both sides, and the outer faces
    assert w.layer_face(0, "last")[-1] == pytest.approx(T_if, rel=1e-6)
    assert w.layer_face(1, "first")[-1] == pytest.approx(T_if, rel=1e-6)
    assert w.layer_face(1, "last")[-1] == Tb
    assert np.array_equal(w.layer_face(0, "first"), w.T_surf)
    # surface temperature from the hand solution
    T_s = Tb + q * (0.03 / 0.5 + 0.004 / 15.0)
    assert w.T_surf[-1] == pytest.approx(T_s, rel=1e-6)


def test_surface_converges_to_radiative_equilibrium():
    # thin insulating tile, constant flux, adiabatic back: surface -> (q / eps sigma)^(1/4)
    eps, q = 0.85, 2.0e5
    tile = tps.Material("ins", 150.0, 0.05, 0.0, 0.0, 900.0, 0.0)
    L = [tps.Layer(tile, 0.01, 10)]
    t = np.arange(0.0, 3.0e4, 20.0)
    w = tps.solve_wall(L, t, lambda tt: q, emissivity=eps)
    assert w.T_surf[-1] == pytest.approx(radiative_equilibrium_temp(q, eps), rel=2e-3)
    # and the radiated flux balances the input
    assert eps * SIGMA * w.T_surf[-1] ** 4 == pytest.approx(q, rel=5e-3)


def test_timestep_convergence_first_order():
    L = [tps.Layer(_const(), 0.02, 20)]
    def run(dt):
        t = np.arange(0.0, 100.0 + dt, dt)
        return tps.solve_wall(L, t, lambda tt: 5.0e4, emissivity=0.0).T_surf[-1]
    a, b, c = run(4.0), run(2.0), run(1.0)
    assert abs(b - c) < abs(a - b)


def test_scheil_hand_case():
    # 100 s at a temperature where t_c = 400 s, 50 s where t_c = 100 s: 0.25 + 0.5 = 0.75
    # constant-T segments (a 1 ns step between them) so the trapezoid on the rate adds no blend
    tt = np.array([0.0, 100.0, 100.0 + 1e-9, 150.0])
    TT = np.array([800.0, 800.0, 900.0, 900.0])
    def tc(Tk):
        return 400.0 if Tk == 800.0 else 100.0

    assert tps.scheil_sum(tt, TT, tc) == pytest.approx(0.75, rel=1e-6)


def test_scheil_outside_range_is_zero_and_nose_is_minimum():
    c = tps.ccurve(**tps.CCURVE_304)
    assert math.isinf(c(500.0)) and math.isinf(c(1200.0))
    assert c(900.0) == pytest.approx(600.0)
    assert c(800.0) > c(900.0)


def test_time_in_range_linear_crossing():
    t = np.array([0.0, 10.0])
    T = np.array([0.0, 100.0])
    assert tps.time_in_range(t, T, 25.0, 75.0) == pytest.approx(5.0)
    assert tps.time_in_range(t, T, -10.0, 200.0) == pytest.approx(10.0)


def test_hot_wall_factor_limits():
    assert tps.hot_wall_factor(7000.0, 220.0, 300.0) == pytest.approx(1.0)
    f = tps.hot_wall_factor(7000.0, 220.0, 1500.0)
    h0 = 0.5 * 7000.0**2 + tps.CP_AIR * 220.0
    assert f == pytest.approx((h0 - tps.CP_AIR * 1500.0) / (h0 - tps.CP_AIR * 300.0))
    assert 0.9 < f < 1.0
    # V = 300 m/s, 220 K: stagnation temperature 265 K. No heating of a 600 K wall.
    assert tps.hot_wall_factor(300.0, 220.0, 600.0) == 0.0
    assert tps.hot_wall_factor(405.0, 220.0, 600.0) == 0.0
    assert tps.hot_wall_factor(300.0, 220.0, 250.0) == 1.0


def test_integer_initial_temperature_is_not_truncated():
    w = tps.solve_wall(tps.default_stack(), np.array([0.0, 1.0]), lambda tt: 0.0,
                       back="fixed", T_init=250, T_back=90.5)
    assert w.T[0, -1] == 90.5


def test_emissivity_function_matches_a_constant_and_keeps_the_oxide():
    def heat(s):
        return 2e5 if s < 200 else 0.0

    t = np.arange(0.0, 400.0, 1.0)
    skin = [tps.default_stack()[-1]]
    a = tps.solve_wall(skin, t, heat, emissivity=0.5)
    b = tps.solve_wall(skin, t, heat, emissivity=lambda T: 0.5)
    assert np.array_equal(a.T_surf, b.T_surf)
    # emissivity steps up at 900 K and stays up on cooling: from the same temperature the oxidized
    # skin then cools faster than one that went back to the lower value would
    seen = []
    tps.solve_wall(skin, t, heat, emissivity=lambda T: seen.append(T) or (0.3 if T < 900 else 0.8))
    assert max(seen) > 900 and seen == sorted(seen)
