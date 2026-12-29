import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

from reentry.atmosphere import atmosphere
from reentry.correlations import (
    billig_shock_shape,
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
from reentry.mesh import build_mesh, ogrid_layers, zone_thickness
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


def _check_mesh():
    path = Path(__file__).parents[1] / "scripts" / "check_mesh.py"
    spec = importlib.util.spec_from_file_location("check_mesh", path)
    cm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cm)
    return cm


def test_check_mesh_sees_a_gap_in_the_boundary_layer():
    cm = _check_mesh()
    # flat wall, 3e-6 m first cells everywhere except one node, where the layer is missing
    wall = np.c_[np.arange(20) * 0.15, np.zeros(20)]
    off = wall + [0.0, 3e-6]
    off[10, 1] = 0.1
    d = cm.first_cell_heights(np.vstack([wall, off]), np.arange(20))
    assert d.min() == pytest.approx(3e-6)
    assert d.max() == pytest.approx(0.1)


def _heights(zones):
    sizes = np.concatenate([h * r ** np.arange(n) for h, r, n in zones])
    return np.r_[0.0, np.cumsum(sizes)]


@pytest.mark.parametrize("scale", [2.0, 1.0, 0.5])
def test_ogrid_layers_pass_the_shock_layer_gate(scale):
    zones = ogrid_layers(3e-6 * min(scale, 1), 1.15, 0.04 * scale, 5.0, 0.25 * scale)
    h = _heights(zones)
    assert h[1] == pytest.approx(3e-6 * min(scale, 1))
    assert sum(map(zone_thickness, zones)) == pytest.approx(h[-1])
    g = _check_mesh().shock_layer_gate(h)
    assert g["ok"]
    assert g["max_growth"] <= 1.15 + 1e-9  # holds across the joins between zones too


def test_shock_layer_gate_rejects_the_grid_that_lost_the_shock():
    # The old radial spacing: 1.15 growth from 6e-6 m to 0.31 m, then 0.60, 0.50, 11.5 m.
    gate = _check_mesh().shock_layer_gate
    bl = 6e-6 * 1.15 ** np.arange(64)
    old = np.r_[0.0, np.cumsum(np.r_[bl, 0.60, 0.50, 11.5])]
    g = gate(old)
    assert g["cells"] > 30  # plenty of cells, all in the wrong place
    assert not g["ok"]
    # each part of the gate fails by itself
    assert not gate(np.linspace(0, 2.6, 27))["ok"]  # too coarse, no growth
    jump = np.r_[np.arange(0, 1.0, 0.05), np.arange(1.0, 2.7, 0.08)]
    assert gate(jump)["max_size"] < 2.5 / 30 and not gate(jump)["ok"]  # 1.6x jump
    assert not gate(np.arange(0, 2.0, 0.04))["ok"]  # stops short of the reach


def test_billig_cylinder_matches_hornung():
    """Billig's M -> infinity constant against Hornung's Euler fits, eps = 1/6 at gamma = 1.4.

    Delta/R = 2.14 eps (1 + eps/2) and 2.32 eps (Hornung 2019, arXiv:1906.06604).
    """
    eps = 1 / 6
    limit = billig_standoff(1.0, 1e6)
    assert limit == pytest.approx(2.14 * eps * (1 + eps / 2), rel=0.005)
    assert limit == pytest.approx(2.32 * eps, rel=0.005)


def test_billig_shock_shape_hand_check():
    # On the nose ray it returns the standoff; at x = 0 (90 deg) the hyperbola inverts by hand:
    # sqrt(1 + y^2 t^2 / Rc^2) = 1 + (R + D) t^2 / Rc, with t = tan(asin(1/M)).
    r, m, d = 4.5, 20.1244, 1.23
    assert billig_shock_shape(r, m, 0.0) == pytest.approx(billig_standoff(r, m))
    assert billig_shock_shape(r, m, 0.0, d) == pytest.approx(d)
    rc = r * 1.386 * math.exp(1.8 / (m - 1) ** 0.75)
    t2 = 1 / (m**2 - 1)
    y = rc / math.sqrt(t2) * math.sqrt((1 + (r + d) * t2 / rc) ** 2 - 1)
    assert billig_shock_shape(r, m, 90.0, d) == pytest.approx(y - r)
    assert y - r == pytest.approx(4.83, abs=0.01)


def test_mesh_gate_follows_the_shock_round_the_shoulder():
    # Refined to 2.5 m: fine on the nose, too coarse where the shock stands at 90 deg.
    cm = _check_mesh()
    at_90 = billig_shock_shape(4.5, 20.1244, 90.0, 1.23)
    for reach, ok_90 in ((2.5, False), (5.0, True)):
        h = _heights(ogrid_layers(3e-6, 1.15, 0.08, reach, 0.6))
        h = np.r_[h, h[-1] + 0.6 * np.arange(1, 6)]
        assert cm.shock_layer_gate(h, 2.5)["ok"]
        assert cm.shock_layer_gate(h, at_90, max_size=2.5 / 30)["ok"] == ok_90
    # a ray at 90 deg reads the spacing above the circle, not in front of it
    pts = np.array([[-1, 4.5], [1, 4.5], [1, 5.5], [-1, 5.5]], dtype=float)
    assert cm.ray_cell_sizes_at(pts, [(0, 1, 2, 3)], 90.0) == pytest.approx([0.0, 1.0])


def test_ray_cell_sizes_reads_quads_and_triangles():
    # Two unit quads on the ray y = 0 (nodes on it), then a triangle pair whose shared
    # diagonal crosses it at x = -7.5.
    pts = np.array([[-5, 0], [-6, 0], [-7, 0], [-5, 1], [-6, 1], [-7, 1],
                    [-7, -1], [-8, 1], [-8, -1]], dtype=float)
    elems = [(0, 1, 4, 3), (1, 2, 5, 4), (5, 6, 7), (6, 7, 8)]
    h = _check_mesh().ray_cell_sizes(pts, elems, x_wall=-5.0)
    assert h == pytest.approx([0.0, 1.0, 2.0, 2.5, 3.0])


def test_initial_shock_layer_matches_freestream_and_wall():
    import sys

    sys.path.insert(0, str(Path(__file__).parents[1] / "scripts"))
    from init_shock_layer import MOLAR, RU, interpolate, shock_layer_state

    th = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    d = np.r_[0.0, 3e-6 * 1.6 ** np.arange(32)]  # out to about 6 m
    r = 4.5 + d[:, None]
    pts = np.column_stack([(-r * np.cos(th)).ravel(), (r * np.sin(th)).ravel()])
    q = shock_layer_state(pts, 6228.9, 13.497, 237.361, 1500.0, standoff=1.0)
    rho = q[:, :5].sum(axis=1)
    # upstream of the layer: freestream density and momentum, untouched
    assert rho[-24] == pytest.approx(13.497 / (RU / 28.85 * 237.361), rel=1e-3)
    assert q[-24, 5] / rho[-24] == pytest.approx(6228.9)
    # stagnation point: at rest, Newtonian pressure p_inf + rho V^2, wall temperature
    assert q[0, 5] == q[0, 6] == 0.0
    p_wall = (q[0, :5] * RU / MOLAR).sum() * 1500.0
    assert p_wall == pytest.approx(13.497 + rho[-24] * 6228.9**2, rel=1e-6)
    # interpolating onto the same points gives the same field back
    assert np.allclose(interpolate(pts, q, pts), q, rtol=1e-6, atol=1e-9)


def test_cross_mesh_has_a_stagnation_node_and_a_resolved_shock_layer(tmp_path):
    pytest.importorskip("gmsh")
    cm = _check_mesh()
    m = build_mesh(tmp_path / "c.su2", section="cross", wall_size=0.3, shock_size=0.08,
                   far_size=8.0)
    pts, markers = cm.read_su2(str(m))
    assert set(markers) == {"wall", "farfield"}
    wall = np.unique(markers["wall"])
    assert np.abs(pts[wall] - [-4.5, 0.0]).max(axis=1).min() < 1e-9
    elems = cm.read_elements(str(m))
    for theta in cm.RAYS_DEG:
        reach = max(2.5, billig_shock_shape(4.5, 20.1244, theta, 1.23))
        assert cm.shock_layer_gate(cm.ray_cell_sizes_at(pts, elems, theta), reach,
                                   max_size=2.5 / 30)["ok"], theta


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
    # Stage 1 of the cross slice starts from init_shock_layer.py's CSV, stage 2 from
    # stage 1's binary restart. The side slice has no starting field and uses freestream.
    assert "MUSCL_FLOW= NO" in t1 and "RESTART_SOL= YES" in t1
    assert "SOLUTION_FILENAME= init_cross" in t1 and "READ_BINARY_RESTART= NO" in t1
    assert "READ_BINARY_RESTART= YES" in t2
    side = write_case(63.5e3, 6858.0, section="side", outdir=tmp_path)[0].read_text()
    assert "RESTART_SOL= NO" in side and "init_cross" not in side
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
