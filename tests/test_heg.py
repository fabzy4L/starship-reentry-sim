"""HEG shock-tunnel cylinder case (validation target 2): conditions, config, start, grids."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from reentry import heg  # noqa: E402


def test_freestream_matches_published_conditions():
    fs = heg.freestream()
    # arXiv:2611.19410 gets 484 Pa from rho, T and the same composition by Dalton's law.
    assert fs["p"] == pytest.approx(484.0, abs=0.5)
    assert fs["mach"] * fs["a"] == pytest.approx(heg.V_INF)
    assert 1.4 < fs["gamma"] < 5 / 3  # diatomic air with some monatomic oxygen


def test_correlation_for_the_tunnel_case():
    # Hand: 0.1113 * sqrt(52200 / 101325 / 0.045) * 22.1e6 / sqrt(2) = 5.885e6 W/m^2
    assert heg.correlation_qw() == pytest.approx(5.885e6, rel=1e-3)


def test_mass_fractions_sum_to_one_as_written(tmp_path):
    # SU2 v8.6.0 stopped on a written sum of 0.999999993.
    text = heg.write_case(tmp_path)[0].read_text()
    line = next(ln for ln in text.splitlines() if ln.startswith("GAS_COMPOSITION"))
    y = [float(v) for v in line.split("(")[1].rstrip(")").split(",")]
    assert abs(sum(y) - 1) < 1e-12
    assert y == pytest.approx([0.7543, 0.00713, 0.01026, 6.5e-7, 0.2283], rel=1e-4)


def test_config_keeps_the_hull_numerics(tmp_path):
    from reentry.su2_case import write_case

    hull = write_case(63.5e3, 6858.0, section="cross", outdir=tmp_path / "hull")
    differ = {"GAS_COMPOSITION", "MACH_NUMBER", "FREESTREAM_PRESSURE", "FREESTREAM_TEMPERATURE",
              "FREESTREAM_TEMPERATURE_VE", "MARKER_ISOTHERMAL", "MESH_FILENAME",
              "SOLUTION_FILENAME", "RESTART_FILENAME"}
    for a, b in zip(hull, heg.write_case(tmp_path / "heg")):
        opts = [dict(ln.split("= ", 1) for ln in p.read_text().splitlines()
                     if "= " in ln and not ln.startswith("%")) for p in (a, b)]
        assert opts[0].keys() == opts[1].keys()
        assert {k for k in opts[0] if opts[0][k] != opts[1][k]} == differ


def test_starting_field_resolves_the_thin_first_cell():
    pytest.importorskip("scipy")
    from init_shock_layer import shock_layer_state

    fs = heg.freestream()
    first = heg.mesh_args()["first_cell"]
    assert first == pytest.approx(6.6e-8, rel=0.01)
    d = np.array([0.0, first, 0.006, 0.03])  # wall, first node, inside the layer, freestream
    pts = np.column_stack([-(heg.RADIUS + d), np.zeros(4)])
    q = shock_layer_state(pts, heg.V_INF, fs["p"], heg.T_INF, heg.T_WALL, 0.012,
                          radius=heg.RADIUS, free=np.array(heg.MASS_FRACTIONS))
    rho = q[:, :5].sum(1)
    assert q[0, 5] == 0.0
    assert not np.array_equal(q[1], q[0])  # a fixed 1e-7 m tolerance would merge these two
    assert rho[3] == pytest.approx(heg.RHO_INF, rel=1e-5)
    assert q[3, 5] / rho[3] == pytest.approx(heg.V_INF)


@pytest.mark.parametrize("scale", [2.0, 1.0, 0.5])
def test_grids_pass_the_gates(tmp_path, scale):
    pytest.importorskip("gmsh")
    from check_mesh import RAYS_DEG, first_cell_heights, ray_cell_sizes_at, read_elements, read_su2, shock_layer_gate

    from reentry.correlations import billig_shock_shape, wall_cell_reynolds
    from reentry.mesh import build_mesh

    path = build_mesh(tmp_path / "m.su2", **heg.mesh_args(scale))
    pts, markers = read_su2(path)
    wall = np.unique(markers["wall"])
    assert np.hypot(*pts[wall].T) == pytest.approx(heg.RADIUS)
    dy = first_cell_heights(pts, wall).max()
    assert wall_cell_reynolds(heg.RHO_INF, heg.V_INF, heg.T_WALL, dy) < 1.0
    elems, base = read_elements(path), 2 * heg.MEASURED_STANDOFF
    for theta in RAYS_DEG:
        reach = max(base, billig_shock_shape(heg.RADIUS, heg.freestream()["mach"], theta,
                                             heg.MEASURED_STANDOFF))
        assert math.isfinite(reach)
        assert shock_layer_gate(ray_cell_sizes_at(pts, elems, theta, -heg.RADIUS), reach,
                                max_size=base / 30)["ok"], theta
