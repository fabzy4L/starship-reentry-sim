import math

import numpy as np
import pytest

from reentry.atmosphere import atmosphere
from reentry.correlations import (
    billig_standoff,
    normal_shock,
    radiative_equilibrium_temp,
    sutton_graves,
)
from reentry.field import temperature_field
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


def test_mesh_builds(tmp_path):
    try:
        import gmsh  # noqa: F401
    except (ImportError, OSError) as e:  # OSError: missing libGLU etc.
        pytest.skip(f"gmsh unavailable: {e}")
    from reentry.mesh import build_mesh

    out = build_mesh(tmp_path / "m.su2", far_size=8.0, wall_size=0.5, bl_thickness=0.05)
    text = out.read_text()
    assert "MARKER_TAG= wall" in text and "MARKER_TAG= farfield" in text
