"""The scripts behind docs/cfd_results.json and docs/sensitivity_results.json, on cases with known answers."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import cfd_results as cr  # noqa: E402
import sensitivity as sn  # noqa: E402

from reentry import tps  # noqa: E402
from reentry.correlations import cylinder_stagnation_line, sutton_graves, sutton_graves_enthalpy  # noqa: E402


def polar_grid(radius=4.5, reach=5.0, n=400):
    th = np.radians(np.arange(0, 181, 15))
    d = np.linspace(0, reach, n)
    r = radius + d[:, None]
    return np.column_stack([(-r * np.cos(th)).ravel(), (r * np.sin(th)).ravel()])


def test_mass_ratio_is_one_for_flow_round_a_cylinder():
    # Potential flow does not cross the wall, so the flow through a ray is what the stream brings
    # in below its tip, less the slight deflection there: exactly (r - R^2/r) / r.
    pts, R = polar_grid(), 4.5
    r2 = (pts**2).sum(1)
    u = 1 - R**2 * (pts[:, 0] ** 2 - pts[:, 1] ** 2) / r2**2
    v = -2 * R**2 * pts[:, 0] * pts[:, 1] / r2**2
    for theta in (30, 60, 90):
        s, _ = cr.ray(pts, theta)
        tip = np.hypot(*pts[s].T)
        tip = tip[tip < R + 4.9][-1]
        got = cr.mass_ratio(pts, np.column_stack([u, v]) * 3.0, 3.0, theta)
        assert got == pytest.approx(1 - R**2 / tip**2, rel=1e-4)


def test_outer_crossing_interpolates_and_ignores_the_wall_layer():
    d = np.array([0.0, 0.1, 0.4, 0.8, 1.0, 1.2])
    f = np.array([0.0, 1.0, 1.0, 1.0, 0.0, 0.0])
    assert cr.outer_crossing(d, f, 0.5) == pytest.approx(0.9)


def test_hornung_fits_at_a_perfect_gas_density_ratio():
    # eps = 1/6: 2.14/6 * 13/12 = 0.3864 and 2.32/6 = 0.3867, by hand
    assert cr.hornung(1 / 6) == pytest.approx((0.38639, 0.38667), abs=1e-5)


def test_both_sutton_graves_forms_agree_on_a_cold_wall():
    # Mid-range entry condition; the short form drops h_wall and uses V^2/2 for h_0.
    rho, v, r = 2e-4, 6500.0, 4.5
    q = sutton_graves_enthalpy(rho * v**2, r, 0.5 * v**2, 0.0)
    assert q == pytest.approx(sutton_graves(rho, v, r), rel=0.03)
    assert cylinder_stagnation_line(q) < q


def test_sensitivity_base_cases_match_the_main_results():
    main = json.loads((ROOT / "docs" / "analysis_results.json").read_text())["baseline_peak"]
    base = sn.trajectory_case()
    assert base["peak_q_MW_m2"] == pytest.approx(main["peak_q_MW_m2"], rel=1e-9)
    assert base["peak_t_wall_K"] == pytest.approx(main["peak_t_wall_K"], rel=1e-9)
    sweep = json.loads((ROOT / "docs" / "tps_results.json").read_text())["sweep"]
    saved = json.loads((ROOT / "docs" / "sensitivity_results.json").read_text())
    assert saved["tile_4cm"]["base"]["peak_skin_K"] == pytest.approx(
        sweep["bank0_adiabatic_hotwall_tile4cm"]["peak_skin_mean_K"], rel=1e-9)
    assert saved["bare_skin"]["base"]["time_in_range_s"] == pytest.approx(
        sweep["bank0_adiabatic_hotwall_bare"]["time_in_sensitization_range_s"], rel=1e-9)


def test_scaled_material_and_heating():
    m = sn.scaled(tps.STEEL_304L, c=0.9, rho=8000.0)
    assert m.c(700.0) == pytest.approx(0.9 * tps.STEEL_304L.c(700.0))
    assert m.rho == 8000.0 and m.k(700.0) == tps.STEEL_304L.k(700.0)
    full, _ = tps.run_case(0.0, bare=True, t_total=300.0, dt=5.0)
    less, _ = tps.run_case(0.0, bare=True, t_total=300.0, dt=5.0, q_scale=0.82)
    assert less.q_in[-1] == pytest.approx(0.82 * full.q_in[-1])
    assert less.T_surf.max() < full.T_surf.max()


def test_entry_environment_at_peak_heating():
    import entry_environment as ee

    s = ee.summary(ee.environment(0.0))
    # Hand: rho V_n^2 = 1.981e-4 * 6215.5^2 = 7653 Pa, plus 13 Pa static
    assert s["pressure_at_peak_heating_kPa"] == pytest.approx(7.666, rel=2e-3)
    saved = json.loads((ROOT / "docs" / "entry_environment.json").read_text())["bank_0"]
    assert saved["pressure_at_peak_heating_kPa"] == pytest.approx(s["pressure_at_peak_heating_kPa"])
