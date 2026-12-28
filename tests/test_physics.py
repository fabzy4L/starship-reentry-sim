import importlib.util
import math
from pathlib import Path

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
from reentry.field import STANDOFF_REF, T_INF, temperature_field, wall_temperature
from reentry.geometry import Stadium
from reentry.trajectory import EntryConditions, simulate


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


def test_normal_shock_rejects_subsonic():
    assert normal_shock(1.0)["p2_p1"] == pytest.approx(1.0)
    for m in (0.3, 0.5, 0.99):
        with pytest.raises(ValueError, match="mach"):
            normal_shock(m)


def test_sutton_graves_value():
    # Hand: 1.7415e-4 * sqrt(1e-4 / 1) * 7000^3 = 1.7415e-6 * 3.43e11 = 5.9733e5 W/m^2.
    assert sutton_graves(1e-4, 7000, 1.0) == pytest.approx(5.9733e5, rel=1e-4)


def test_sutton_graves_scaling():
    q1 = sutton_graves(1e-4, 7000, 1.0)
    assert sutton_graves(1e-4, 7000, 4.0) == pytest.approx(q1 / 2)
    assert sutton_graves(1e-4, 14000, 1.0) == pytest.approx(q1 * 8)
    assert sutton_graves(4e-4, 7000, 1.0) == pytest.approx(q1 * 2)


def test_standoff_hypersonic_limit():
    assert billig_standoff(4.5, 25) == pytest.approx(4.5 * 0.386, rel=0.01)


def test_standoff_mach_dependence():
    # Hand at M = 2: exp(4.67/4) = 3.2140, exp(3.24/4) = 2.2479.
    assert billig_standoff(1.0, 2.0) == pytest.approx(0.386 * 3.2140, rel=1e-4)
    assert billig_standoff(1.0, 2.0, "sphere") == pytest.approx(0.143 * 2.2479, rel=1e-4)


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


def test_trajectory_flags_skip_out():
    assert simulate().reached_h_end
    with pytest.warns(RuntimeWarning, match="did not reach"):
        r = simulate(ec=EntryConditions(v0=8200.0, gamma0_deg=-0.2))
    assert not r.reached_h_end


def test_wall_temperature_covers_the_straight_sides():
    b = Stadium(alpha_deg=65)
    pts, tw = wall_temperature(b, n=400)
    assert np.linalg.norm(np.diff(pts, axis=0), axis=1).max() < 0.5
    assert np.allclose(b.signed_distance(pts[:, 0], pts[:, 1])[0], 1e-3)
    # belly normal is at 25 deg to the flow: 300 + 1300 * cos(25 deg)^0.8 = 1501.6 K
    s = pts @ b.axis
    belly = (np.abs(s) < 20) & (pts[:, 0] * b.axis[1] - pts[:, 1] * b.axis[0] < 0)
    assert belly.sum() > 50
    assert np.allclose(tw[belly], 1501.6, atol=0.1)


def test_check_mesh_sees_a_gap_in_the_boundary_layer():
    path = Path(__file__).parents[1] / "scripts" / "check_mesh.py"
    spec = importlib.util.spec_from_file_location("check_mesh", path)
    cm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cm)
    # flat wall, 3e-6 m first cells everywhere except one node, where the layer is missing
    wall = np.c_[np.arange(20) * 0.15, np.zeros(20)]
    off = wall + [0.0, 3e-6]
    off[10, 1] = 0.1
    d = cm.first_cell_heights(np.vstack([wall, off]), np.arange(20))
    assert d.min() == pytest.approx(3e-6)
    assert d.max() == pytest.approx(0.1)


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
    # CFL adaptation stays off: with it on, SU2 v8.6.0 took CFL from 0.5 to the
    # ceiling of 50 in ~100 iterations and exited on "Residual > 10^20" at 1025
    # (8,569-cell cross-section grid, 2026-12-28). See the su2_case docstring.
    for t in (t1, t2):
        opt = dict(ln.split("= ", 1) for ln in t.splitlines() if ln.startswith("CFL_"))
        assert opt["CFL_ADAPT"] == "NO"
        # The floor must still sit below the starting CFL for the day it goes back on:
        # SU2 resets to the floor when the linear solver diverges.
        floor = float(opt["CFL_ADAPT_PARAM"].strip("() ").split(",")[2])
        assert floor < float(opt["CFL_NUMBER"])
    # The standoff measurement reads the volume solution, so keep a plain-text copy:
    # PARAVIEW is binary-appended XML. Wall q_w comes from the PARAVIEW file, because
    # SURFACE_CSV under NEMO ignores VOLUME_OUTPUT (checked against v8.6.0, 2026-12-28).
    for t in (t1, t2):
        assert "CSV" in next(ln for ln in t.splitlines() if ln.startswith("OUTPUT_FILES"))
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
