"""Tests for scripts/postprocess.py: VTU reader, standoff, wall q_w, and comparison table."""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest


def _load_postprocess():
    path = Path(__file__).parents[1] / "scripts" / "postprocess.py"
    name = "postprocess"
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


pp = _load_postprocess()


def _write_synthetic_vtu(
    path: Path,
    points: np.ndarray,
    cells: list[tuple[int, np.ndarray]],
    point_data: dict[str, np.ndarray],
    *,
    header_type: str = "UInt64",
    byte_order: str = "LittleEndian",
) -> Path:
    """Write an uncompressed VTK XML UnstructuredGrid `.vtu` with raw appended binary data.

    Matches SU2's `CParaviewXMLFileWriter` layout: `header_type="UInt64"`, `Float32`
    points and point arrays, `Int32` connectivity/offsets, `UInt8` cell types.
    """
    endian = "<" if byte_order == "LittleEndian" else ">"
    hdr_dtype = np.dtype(endian + ("u8" if header_type == "UInt64" else "u4"))

    vtk_type_names = {
        np.dtype("i4"): "Int32",
        np.dtype("u1"): "UInt8",
        np.dtype("f4"): "Float32",
        np.dtype("f8"): "Float64",
    }

    blobs: list[bytes] = []
    offset = 0

    def _append(arr: np.ndarray, target_base: str) -> tuple[int, str, int]:
        nonlocal offset
        dt = np.dtype(endian + target_base)
        a = np.ascontiguousarray(arr, dtype=dt)
        ncomp = a.shape[1] if a.ndim == 2 else 1
        raw = a.tobytes()
        hdr = np.array([len(raw)], dtype=hdr_dtype).tobytes()
        this_off = offset
        blobs.append(hdr + raw)
        offset += len(hdr) + len(raw)
        return this_off, vtk_type_names[np.dtype(target_base)], ncomp

    pts_off, pts_type, pts_nc = _append(points, "f4")

    conn_list: list[np.ndarray] = []
    off_list: list[np.ndarray] = []
    type_list: list[np.ndarray] = []
    running = 0
    n_cells = 0
    for vtk_code, arr in cells:
        a = np.asarray(arr, dtype=np.int32)
        m, k = a.shape
        conn_list.append(a.ravel())
        off_list.append(running + np.arange(1, m + 1, dtype=np.int32) * k)
        type_list.append(np.full(m, vtk_code, dtype=np.uint8))
        running += m * k
        n_cells += m

    conn = np.concatenate(conn_list) if conn_list else np.empty(0, dtype=np.int32)
    offs = np.concatenate(off_list) if off_list else np.empty(0, dtype=np.int32)
    types = np.concatenate(type_list) if type_list else np.empty(0, dtype=np.uint8)

    c_off, c_type, _ = _append(conn, "i4")
    o_off, o_type, _ = _append(offs, "i4")
    t_off, t_type, _ = _append(types, "u1")

    pd_lines: list[str] = []
    for name, arr in point_data.items():
        a_off, a_type, a_nc = _append(arr, "f4")
        nc_attr = f' NumberOfComponents="{a_nc}"' if a_nc > 1 else ""
        pd_lines.append(
            f'        <DataArray type="{a_type}" Name="{name}"{nc_attr} '
            f'format="appended" offset="{a_off}"/>'
        )

    vtk_version = "1.0" if header_type == "UInt64" else "0.1"
    header = "\n".join(
        [
            '<?xml version="1.0"?>',
            f'<VTKFile type="UnstructuredGrid" version="{vtk_version}" '
            f'byte_order="{byte_order}" header_type="{header_type}">',
            "  <UnstructuredGrid>",
            f'    <Piece NumberOfPoints="{len(points)}" NumberOfCells="{n_cells}">',
            "      <Points>",
            f'        <DataArray type="{pts_type}" NumberOfComponents="{pts_nc}" '
            f'format="appended" offset="{pts_off}"/>',
            "      </Points>",
            "      <Cells>",
            f'        <DataArray type="{c_type}" Name="connectivity" format="appended" offset="{c_off}"/>',
            f'        <DataArray type="{o_type}" Name="offsets" format="appended" offset="{o_off}"/>',
            f'        <DataArray type="{t_type}" Name="types" format="appended" offset="{t_off}"/>',
            "      </Cells>",
            "      <PointData>",
            *pd_lines,
            "      </PointData>",
            "    </Piece>",
            "  </UnstructuredGrid>",
            '  <AppendedData encoding="raw">',
            "   _",
        ]
    ).encode("ascii")

    trailer = b"\n  </AppendedData>\n</VTKFile>\n"
    path.write_bytes(header + b"".join(blobs) + trailer)
    return path


def _make_cylinder_case(
    radius: float = 4.5,
    standoff_true: float = 1.05,
    q_stag_w_m2: float = 2.10e5,
    y_plus_wall: float = 0.35,
):
    """Build a synthetic hybrid quad-BL + triangle mesh around a cylinder with known shock and q_w.

    Uses an odd circumferential count starting at theta = 0 (like gmsh's `addDisk` on `s2`),
    so no mesh vertex lies directly on (-R, 0); wall nodes straddle y = 0 symmetrically.
    First off-wall ring sits at R + 3e-6 m with zero Heat_Flux (as in SU2 NEMO).
    """
    n_theta = 73
    thetas = np.linspace(0.0, 2.0 * np.pi, n_theta, endpoint=False)
    bl_radii = np.array([radius, radius + 3e-6, radius + 1e-4, radius + 1e-2, radius + 0.1, radius + 0.4])
    outer_radii = np.linspace(radius + 0.45, radius + 5.5, 102)
    radii = np.concatenate([bl_radii, outer_radii])
    n_r = len(radii)

    rr, tt = np.meshgrid(radii, thetas, indexing="ij")
    x = (rr * np.cos(tt)).ravel()
    y = (rr * np.sin(tt)).ravel()
    z = np.zeros_like(x)
    points = np.column_stack([x, y, z]).astype(np.float32)

    def idx(ir: int, it: int) -> int:
        return ir * n_theta + (it % n_theta)

    quads: list[list[int]] = []
    tris: list[list[int]] = []
    n_bl_rings = len(bl_radii) - 1
    for ir in range(n_r - 1):
        for it in range(n_theta):
            a = idx(ir, it)
            b = idx(ir + 1, it)
            c = idx(ir + 1, it + 1)
            d = idx(ir, it + 1)
            if ir < n_bl_rings:
                quads.append([a, b, c, d])
            else:
                tris.append([a, b, c])
                tris.append([a, c, d])

    cells = [(9, np.array(quads, dtype=np.int32)), (5, np.array(tris, dtype=np.int32))]

    r_flat = rr.ravel()
    r_shock = radius + standoff_true
    r_relax = radius + 0.50
    t_inf = 237.36
    t_peak = 12000.0
    t_wall = 1500.0
    shock_sigma = 0.08

    # Frozen translational-rotational jump at r_shock, then relaxation toward t_wall.
    t_shock_profile = t_inf + (t_peak - t_inf) * 0.5 * (1.0 - np.tanh((r_flat - r_shock) / shock_sigma))
    t_at_relax = t_inf + (t_peak - t_inf) * 0.5 * (1.0 - np.tanh((r_relax - r_shock) / shock_sigma))
    t_tr = np.where(
        r_flat >= r_relax,
        t_shock_profile,
        t_wall + (t_at_relax - t_wall) * np.clip((r_flat - radius) / (r_relax - radius), 0.0, 1.0),
    )

    # Density jumps across the bow shock and spikes again in the cold thermal boundary layer.
    rho_inf = 1.98e-4
    rho_shock = rho_inf * (1.0 + 5.0 * 0.5 * (1.0 - np.tanh((r_flat - r_shock) / shock_sigma)))
    rho_bl_spike = np.where(r_flat < radius + 0.05, 4.0 * rho_shock * (1.0 - (r_flat - radius) / 0.05), 0.0)
    rho_tot = rho_shock + rho_bl_spike

    # Heat_Flux and Y_Plus are nonzero ONLY on wall boundary nodes (ring ir == 0), as in SU2.
    is_wall = np.zeros(len(points), dtype=bool)
    is_wall[:n_theta] = True
    cos_wind = np.clip(-x / np.maximum(r_flat, 1e-9), 0.0, 1.0)
    heat_flux = np.where(is_wall, q_stag_w_m2 * cos_wind, 0.0)
    y_plus = np.where(is_wall, y_plus_wall, 0.0)

    vel = np.column_stack([np.full(len(points), 6215.0), np.zeros(len(points)), np.zeros(len(points))])
    mom = vel * rho_tot[:, None]

    point_data = {
        "Heat_Flux": heat_flux.astype(np.float32),
        "Y_Plus": y_plus.astype(np.float32),
        "Skin_Friction_Coefficient": np.zeros(len(points), dtype=np.float32),
        "Temperature_tr": t_tr.astype(np.float32),
        "Temperature_ve": (0.6 * t_tr).astype(np.float32),
        "Mach": np.where(r_flat > r_shock, 20.12, 0.3).astype(np.float32),
        "Pressure": np.full(len(points), 13.5, dtype=np.float32),
        "Density_0": (0.77 * rho_tot).astype(np.float32),
        "Density_1": (0.23 * rho_tot).astype(np.float32),
        "Density_2": np.zeros(len(points), dtype=np.float32),
        "Density_3": np.zeros(len(points), dtype=np.float32),
        "Density_4": np.zeros(len(points), dtype=np.float32),
        "Momentum": mom.astype(np.float32),
        "Velocity": vel.astype(np.float32),
        "Laminar_Viscosity": np.full(len(points), 5.0e-5, dtype=np.float32),
        "Thermal_Conductivity_tr": np.full(len(points), 0.1, dtype=np.float32),
        "Thermal_Conductivity_ve": np.full(len(points), 0.02, dtype=np.float32),
        "Pressure_Coefficient": np.zeros(len(points), dtype=np.float32),
    }
    return points, cells, point_data


def test_builtin_vtu_parser_reads_su2_layout(tmp_path):
    points, cells, point_data = _make_cylinder_case()
    vtu_path = _write_synthetic_vtu(tmp_path / "vol_solution.vtu", points, cells, point_data)

    vtu = pp.read_vtu_builtin(vtu_path)
    assert vtu.points.shape == points.shape
    assert np.allclose(vtu.points, points, rtol=0, atol=1e-6)
    assert vtu.n_cells == sum(len(a) for _, a in cells)
    assert {name for name, _ in vtu.cells} == {"quad", "triangle"}
    assert set(vtu.point_data) == set(point_data)
    assert vtu.point_data["Velocity"].shape == (len(points), 3)
    assert vtu.point_data["Momentum"].shape == (len(points), 3)
    assert np.allclose(vtu.point_data["Temperature_tr"], point_data["Temperature_tr"])
    assert np.allclose(vtu.point_data["Heat_Flux"], point_data["Heat_Flux"])


@pytest.mark.parametrize(
    ("header_type", "byte_order"),
    [("UInt32", "LittleEndian"), ("UInt64", "BigEndian")],
)
def test_builtin_vtu_parser_header_and_endian_variants(tmp_path, header_type, byte_order):
    pts = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=np.float32)
    cells = [(5, np.array([[0, 1, 2]], dtype=np.int32))]
    pd = {
        "Temperature_tr": np.array([237.0, 5000.0, 1500.0], dtype=np.float32),
        "Velocity": np.array([[1.0, 2.0, 0.0], [3.0, 4.0, 0.0], [5.0, 6.0, 0.0]], dtype=np.float32),
    }
    p = _write_synthetic_vtu(
        tmp_path / "v.vtu", pts, cells, pd, header_type=header_type, byte_order=byte_order
    )
    vtu = pp.read_vtu_builtin(p)
    assert vtu.n_cells == 1
    assert np.allclose(vtu.points, pts)
    assert np.allclose(vtu.point_data["Temperature_tr"], pd["Temperature_tr"])
    assert np.allclose(vtu.point_data["Velocity"], pd["Velocity"])


def test_meshio_reader_matches_builtin(tmp_path):
    try:
        import meshio  # noqa: F401
    except ImportError as e:
        pytest.skip(f"meshio unavailable: {e}")

    points, cells, point_data = _make_cylinder_case()
    vtu_path = _write_synthetic_vtu(tmp_path / "vol_solution.vtu", points, cells, point_data)

    a = pp.read_vtu_builtin(vtu_path)
    b = pp.read_vtu_meshio(vtu_path)
    assert a.n_cells == b.n_cells
    assert {k: len(v) for k, v in a.cells} == {k: len(v) for k, v in b.cells}
    assert np.allclose(a.points, b.points)
    assert set(a.point_data) == set(b.point_data)
    for k in a.point_data:
        assert np.allclose(a.point_data[k], b.point_data[k])


def test_shock_standoff_and_stagnation_heat_flux(tmp_path):
    points, cells, point_data = _make_cylinder_case(
        radius=4.5, standoff_true=1.05, q_stag_w_m2=2.10e5, y_plus_wall=0.35
    )
    vtu_path = _write_synthetic_vtu(tmp_path / "vol_solution.vtu", points, cells, point_data)
    vtu = pp.read_vtu(vtu_path, prefer_meshio=False)

    shock_t = pp.find_shock_standoff(vtu, radius=4.5, field="Temperature_tr")
    assert shock_t.standoff_m == pytest.approx(1.05, abs=0.02)
    assert shock_t.x_wall_m == pytest.approx(-4.5)
    assert shock_t.shock_width_m > 0.0

    # Density field has a 4x cold-wall spike inside the BL; the BL exclusion still locates the bow shock.
    shock_rho = pp.find_shock_standoff(vtu, radius=4.5, field="Density")
    assert shock_rho.standoff_m == pytest.approx(1.05, abs=0.03)

    # Nearest wall node on the 73-node circle sits at angle pi/73 from (-4.5, 0); must NOT pick
    # the 3e-6 m off-wall BL node where Heat_Flux == 0.
    wall = pp.stagnation_wall_heat_flux(vtu, radius=4.5)
    expected_q = 2.10e5 * np.cos(np.pi / 73.0)
    assert wall.q_w_w_m2 == pytest.approx(expected_q, rel=1e-4)
    assert wall.y_plus == pytest.approx(0.35, rel=1e-4)


def test_zero_y_plus_is_not_a_pass_and_peak_heating_is_located(tmp_path):
    # SU2 NEMO writes Y_Plus = 0 everywhere; that must not be read as y+ = 0.
    points, cells, pd = _make_cylinder_case(y_plus_wall=0.0)
    is_wall = np.zeros(len(points), dtype=bool)
    is_wall[:73] = True
    pd["Velocity"] = np.where(is_wall[:, None], 0.0, [[20.0, 0.0, 0.0]]).astype(np.float32)
    rho = np.where(is_wall, 0.01, 0.001)
    pd["Density_0"], pd["Density_1"] = (0.77 * rho).astype(np.float32), (0.23 * rho).astype(np.float32)
    # A hot spot away from stagnation, at 180 - 105.2 = 74.8 deg from (-R, 0).
    hot = int(np.argmin(np.abs(np.linspace(0, 360, 73, endpoint=False) - 105.0)))
    pd["Heat_Flux"][hot] = 4.0e5
    # Point coordinates are float32, so a 3e-6 m first cell cannot be measured on R = 4.5 to
    # better than ~10 %. Use a first ring at 5e-5 m to keep the hand check tight.
    r = np.hypot(points[:, 0], points[:, 1]).astype(float)
    ring1 = slice(73, 146)
    points = points.astype(np.float64)
    points[ring1, :2] *= ((4.5 + 5e-5) / r[ring1])[:, None]
    vtu = pp.read_vtu(_write_synthetic_vtu(tmp_path / "vol_solution.vtu", points.astype(np.float32),
                                           cells, pd), prefer_meshio=False)

    wall = pp.stagnation_wall_heat_flux(vtu, radius=4.5)
    assert wall.y_plus is None
    # sqrt(rho U1 y1 / mu) = sqrt(0.01 * 20 * 5e-5 / 5e-5) = 0.447
    assert wall.y_plus_max == pytest.approx(0.447, rel=0.02)
    assert wall.q_w_w_m2 == pytest.approx(2.10e5, rel=2e-3)
    assert wall.q_peak_w_m2 == pytest.approx(4.0e5)
    assert abs(wall.q_peak_deg) == pytest.approx(75.0, abs=2.5)

    table = pp.format_comparison_table([pp.analyze_run(tmp_path, radius=4.5)[0]])
    assert "max y+" in table and "peak q_w @ angle" in table and "0.4000 @ 7" in table


def test_wall_profile_runs_from_stagnation_to_the_back(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "scripts"))
    from plot_wall_heating import wall_profile

    points, cells, pd = _make_cylinder_case()
    th = np.degrees(np.arctan2(points[:73, 1], -points[:73, 0]))
    pd["Heat_Flux"][:73] = 1e6 + 1e3 * np.abs(th)  # so q encodes the angle it belongs to
    vtu = pp.read_vtu(_write_synthetic_vtu(tmp_path / "vol_solution.vtu", points, cells, pd),
                      prefer_meshio=False)
    angle, q = wall_profile(vtu)
    assert np.all(np.diff(angle) > 0) and angle[0] < 5 and 175 < angle[-1] <= 180
    assert len(angle) in (36, 37)  # half of 73 wall nodes, and none from the rings above it
    assert q == pytest.approx(1 + angle / 1e3, abs=1e-5)


def test_pct_diff_hand_check():
    # (0.2156 - 0.196) / 0.196 = +10.0 %; (0.88 - 1.23) / 1.23 = -28.4553 %
    assert pp.pct_diff(0.2156, 0.196) == pytest.approx(10.0, rel=1e-6)
    assert pp.pct_diff(0.88, 1.23) == pytest.approx(-28.45528455, rel=1e-5)


def test_three_grid_table_handles_in_progress_and_truncated_runs(tmp_path):
    # s2: complete VTU + history.csv with a half-written last line (simulating live SU2)
    d_s2 = tmp_path / "s2"
    d_s2.mkdir()
    points, cells, point_data = _make_cylinder_case(standoff_true=1.05, q_stag_w_m2=2.05e5)
    vtu_s2 = _write_synthetic_vtu(d_s2 / "vol_solution.vtu", points, cells, point_data)
    (d_s2 / "history.csv").write_text(
        '"Time_Iter","Outer_Iter","Inner_Iter",   "rms[Rho_0]"   , "HF"\n'
        "0, 0, 1500, -2.25, 1.6e8\n"
        "0, 0, 1501, -2.2",  # truncated in-flight line
        encoding="utf-8",
    )

    # s1: still running, no vol_solution.vtu written yet
    d_s1 = tmp_path / "s1"
    d_s1.mkdir()
    (d_s1 / "history.csv").write_text(
        '"Time_Iter","Outer_Iter","Inner_Iter",   "rms[Rho_0]"   , "HF"\n'
        "0, 0, 420, -2.71, 2.5e8\n",
        encoding="utf-8",
    )

    # s0.5: vol_solution.vtu truncated mid-write
    d_s05 = tmp_path / "s0.5"
    d_s05.mkdir()
    raw = vtu_s2.read_bytes()
    (d_s05 / "vol_solution.vtu").write_bytes(raw[: len(raw) // 2])
    (d_s05 / "history.csv").write_text(
        '"Time_Iter","Outer_Iter","Inner_Iter",   "rms[Rho_0]"   , "HF"\n'
        "0, 0, 3300, -3.13, 8.7e8\n",
        encoding="utf-8",
    )

    results = [pp.analyze_run(d, prefer_meshio=False)[0] for d in (d_s2, d_s1, d_s05)]
    assert results[0].error is None
    assert results[0].iteration == 1500
    assert results[0].rms_rho0 == pytest.approx(-2.25)
    assert results[0].shock.standoff_m == pytest.approx(1.05, abs=0.02)

    assert results[1].shock is None and results[1].wall is None
    assert results[1].iteration == 420
    assert "not found" in results[1].error

    assert results[2].shock is None and results[2].wall is None
    assert results[2].iteration == 3300
    assert "vtu unreadable" in results[2].error

    table = pp.format_comparison_table(results)
    assert "0.88-1.23 m" in table
    assert "0.196 MW/m^2" in table
    for label in ("s2", "s1", "s0.5"):
        assert label in table
    # Must report numbers only, without claiming agreement or failure.
    low = table.lower()
    for word in ("pass", "fail", "agree", "disagree"):
        assert word not in low
