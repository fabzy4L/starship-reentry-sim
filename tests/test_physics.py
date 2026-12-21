import math

import numpy as np
import pytest

from reentry.atmosphere import atmosphere
from reentry.correlations import (
    billig_standoff,
    normal_shock,
    radiative_equilibrium_temp,
    sutherland_air,
    sutton_graves,
    wall_cell_height,
    wall_cell_reynolds,
)
from reentry.field import STANDOFF_REF, T_INF, temperature_field
from reentry.geometry import Stadium
from reentry.trajectory import simulate


def test_sea_level_atmosphere():
    s = atmosphere(0)
    assert s.T == pytest.approx(288.15)
    assert s.p == pytest.approx(101325, rel=1e-6)
    assert s.rho == pytest.approx(1.225, rel=1e-3)


def test_tropopause_and_70km():
    assert atmosphere(11_019).T == pytest.approx(216.65, abs=0.1)
    # USSA-76 tabulated density at 70 km geometric: 8.283e-5 kg/m^3
    assert atmosphere(70_000).rho == pytest.approx(8.283e-5, rel=0.01)


def test_normal_shock_mach2():
    ns = normal_shock(2.0)
    assert ns["p2_p1"] == pytest.approx(4.5, rel=1e-6)
    assert ns["T2_T1"] == pytest.approx(1.6875, rel=1e-4)
    assert ns["M2"] == pytest.approx(0.5774, rel=1e-3)


def test_sutton_graves_scaling():
    q1 = sutton_graves(1e-4, 7000, 1.0)
    assert sutton_graves(1e-4, 7000, 4.0) == pytest.approx(q1 / 2)
    assert sutton_graves(1e-4, 14000, 1.0) == pytest.approx(q1 * 8)


def test_standoff_hypersonic_limit():
    assert billig_standoff(4.5, 25) == pytest.approx(4.5 * 0.386, rel=0.01)


def test_radiative_equilibrium_roundtrip():
    T = radiative_equilibrium_temp(5.670374419e-8 * 0.85 * 1500**4, 0.85)
    assert T == pytest.approx(1500)


def test_field_inside_is_nan_and_windward_hotter():
    b = Stadium(alpha_deg=65)
    x = np.array([0.0, -8.0, 15.0])
    y = np.array([0.0, -2.0, 0.0])
    T = temperature_field(b, x, y)
    assert math.isnan(T[0])
    assert T[1] > T[2]


def test_trajectory_reasonable():
    r = simulate()
    p = r.peak()
    assert 40 < p["alt_at_peak_q_km"] < 90
    assert 0.05 < p["peak_q_MW_m2"] < 2.0
    assert p["peak_g"] < 6


def test_sutherland_reference_point():
    # Air at 273.15 K: 1.716e-5 Pa s (the Sutherland reference value).
    assert sutherland_air(273.15) == pytest.approx(1.716e-5, rel=1e-3)


def test_wall_cell_reynolds_hand_check():
    # Hand calculation at the default peak-heating point, crossflow V sin 65 deg:
    # p_w = 1.985e-4 * 6215.5^2 = 7669 Pa; rho_w = 7669 / (287.053 * 1500) = 0.01781 kg/m^3;
    # a_w = 776.4 m/s; mu_w = 5.260e-5 Pa s -> Re_cell = 0.789 at dy = 3e-6 m.
    re = wall_cell_reynolds(1.985e-4, 6215.5, 1500.0, 3e-6)
    assert re == pytest.approx(0.789, rel=5e-3)
    assert wall_cell_height(1.985e-4, 6215.5, 1500.0, re_cell=re) == pytest.approx(3e-6)


def test_surrogate_standoff_inside_real_gas_band():
    perfect = billig_standoff(4.5, 20.1)
    assert 0.5 * perfect <= STANDOFF_REF <= 0.7 * perfect + 1e-9


def test_field_never_below_freestream():
    b = Stadium(cx=12.0, alpha_deg=65)
    X, Y = np.meshgrid(np.arange(-25, 65, 0.5), np.arange(-30, 30, 0.5))
    T = temperature_field(b, X, Y)
    assert np.nanmin(T) >= T_INF - 1e-9


def test_su2_case_cross_section(tmp_path):
    from reentry.su2_case import write_case

    s1, s2 = write_case(63.5e3, 6858.0, section="cross", alpha_deg=65.0, outdir=tmp_path)
    t1, t2 = s1.read_text(), s2.read_text()
    mach_flight = 6858.0 / atmosphere(63.5e3).a
    m1 = float(next(ln for ln in t1.splitlines() if ln.startswith("MACH_NUMBER")).split("=")[1])
    assert m1 == pytest.approx(mach_flight * math.sin(math.radians(65)), rel=1e-4)
    assert "MUSCL_FLOW= NO" in t1 and "RESTART_SOL= NO" in t1
    assert "MUSCL_FLOW= YES" in t2 and "RESTART_SOL= YES" in t2
    assert "SOLUTION_FILENAME= restart_cross_s1" in t2
    # Schemes the NEMO solver wires up in SU2 master (CDriver.cpp, checked 2026-12-21).
    scheme = next(ln for ln in t1.splitlines() if ln.startswith("CONV_NUM_METHOD_FLOW")).split("=")[1].strip()
    assert scheme in {"ROE", "AUSM", "AUSMPLUSUP2", "AUSMPLUSM", "MSW"}


@pytest.mark.parametrize("section", ["side", "cross"])
def test_mesh_builds(tmp_path, section):
    try:
        import gmsh  # noqa: F401
    except (ImportError, OSError) as e:  # OSError: missing libGLU etc.
        pytest.skip(f"gmsh unavailable: {e}")
    from reentry.mesh import build_mesh

    out = build_mesh(tmp_path / "m.su2", section=section, far_size=8.0, wall_size=0.5,
                     bl_thickness=0.05)
    text = out.read_text()
    assert "MARKER_TAG= wall" in text and "MARKER_TAG= farfield" in text
