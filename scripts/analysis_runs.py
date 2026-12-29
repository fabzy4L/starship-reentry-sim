"""Reproduce the trajectory and correlation numbers in ANALYSIS.md.

The CFD numbers come from cfd_results.py and the sensitivity table from sensitivity.py.

Runs the baseline trajectory, a constant-bank sweep, and the tier cross-checks at
the peak-heating point. Writes docs/figures/*.png and docs/analysis_results.json.
"""
from __future__ import annotations

import argparse
import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from reentry.atmosphere import atmosphere
from reentry.correlations import (
    billig_standoff,
    cylinder_stagnation_line,
    normal_shock,
    radiative_equilibrium_temp,
    sutton_graves,
    sutton_graves_enthalpy,
    swept_cylinder,
    wall_cell_height,
    wall_cell_reynolds,
)
from reentry.field import STANDOFF_REF
from reentry.trajectory import EntryConditions, VehicleConfig, simulate

BANKS = (0.0, 30.0, 60.0)
# Air enthalpy above 0 K from ideal-gas tables [J/kg]: 300 K, 1500 K (the CFD wall)
H_AIR = {300: 0.300e6, 1500: 1.636e6}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="docs")
    a = ap.parse_args()
    figdir = os.path.join(a.outdir, "figures")
    os.makedirs(figdir, exist_ok=True)

    veh0 = VehicleConfig()
    runs = {b: simulate(VehicleConfig(bank_deg=b), EntryConditions()) for b in BANKS}
    base = runs[0.0]
    pk = base.peak()

    # ---- tier cross-checks at the baseline peak-heating point ----
    h, v = pk["alt_at_peak_q_km"] * 1e3, pk["v_at_peak_q_km_s"] * 1e3
    st = atmosphere(h)
    alpha = math.radians(veh0.alpha_deg)
    m, vn = v / st.a, v * math.sin(alpha)
    mn = m * math.sin(alpha)
    r = veh0.nose_radius
    q_sph = sutton_graves(st.rho, v, r)
    q_cyl = cylinder_stagnation_line(q_sph)
    q_swept = swept_cylinder(q_cyl, math.radians(90 - veh0.alpha_deg))
    q_cross2d = cylinder_stagnation_line(sutton_graves(st.rho, vn, r))
    # Same flux from the 1971 form, with Newtonian stagnation pressure, at a cold and a 1500 K wall
    h0 = 0.5 * vn**2 + 1005.0 * st.T
    q_wall = {tw: cylinder_stagnation_line(sutton_graves_enthalpy(st.rho * vn**2, r, h0, hw)) / 1e6
              for tw, hw in H_AIR.items()}
    ns = normal_shock(mn)
    checks = {
        "h_km": h / 1e3, "v_m_s": v, "mach": m, "mach_crossflow": mn,
        "rho_inf": st.rho, "p_inf_Pa": st.p, "T_inf_K": st.T,
        "q_sphere_MW_m2": q_sph / 1e6,
        "q_cyl_unswept_MW_m2": q_cyl / 1e6,
        "q_swept_cyl_MW_m2": q_swept / 1e6,
        "q_cyl_at_Vn_MW_m2": q_cross2d / 1e6,
        "q_cyl_at_Vn_300K_wall_TR376_MW_m2": q_wall[300],
        "q_cyl_at_Vn_1500K_wall_TR376_MW_m2": q_wall[1500],
        "cross2d_over_swept": q_cross2d / q_swept,
        "t_wall_swept_K": radiative_equilibrium_temp(q_swept, veh0.emissivity),
        "standoff_billig_perfect_m": billig_standoff(r, mn),
        "standoff_billig_real_gas_band_m": [0.5 * billig_standoff(r, mn), 0.7 * billig_standoff(r, mn)],
        "standoff_surrogate_old_m": 1.6,
        "standoff_surrogate_new_m": STANDOFF_REF,
        "perfect_gas_T2_K": ns["T2_T1"] * st.T,
        "re_cell_at_1e-5_m": wall_cell_reynolds(st.rho, vn, 1500.0, 1e-5),
        "re_cell_at_3e-6_m": wall_cell_reynolds(st.rho, vn, 1500.0, 3e-6),
        "first_cell_for_re_1_m": wall_cell_height(st.rho, vn, 1500.0, 1.0),
    }

    bank_table = []
    for b, res in runs.items():
        p = res.peak()
        bank_table.append({"bank_deg": b, **p, "duration_s": float(res.t[-1]),
                           "downrange_km": float(res.s[-1] / 1e3)})

    out = {"assumptions": "vehicle mass 120 t, C_D 1.3, A_ref 400 m^2, L/D 0.25, alpha 65 deg, "
                          "eps 0.85, entry 7.6 km/s at 120 km, gamma0 -1.2 deg: assumptions, "
                          "not SpaceX data",
           "baseline_peak": pk, "tier_checks": checks, "bank_sweep": bank_table}
    with open(os.path.join(a.outdir, "analysis_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))

    # ---- figure: trajectory, bank sweep ----
    fig, ax = plt.subplots(1, 3, figsize=(14, 4), dpi=130)
    for b, res in runs.items():
        lab = f"bank {b:.0f}°"
        ax[0].plot(res.v / 1e3, res.h / 1e3, label=lab)
        ax[1].plot(res.t, res.q_conv / 1e6, label=lab)
        ax[2].plot(res.t, res.g_load, label=lab)
    ax[0].set(xlabel="V [km/s]", ylabel="h [km]", title="Altitude-velocity")
    ax[1].set(xlabel="t [s]", ylabel="q [MW/m²]", title="Swept-cylinder stagnation-line heat flux")
    ax[2].set(xlabel="t [s]", ylabel="g", title="Sensed deceleration")
    for x in ax:
        x.grid(alpha=0.3)
        x.legend(fontsize=8)
    fig.suptitle("Planar 3-DOF entry, constant bank (vehicle parameters assumed)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "trajectory_bank_sweep.png"))
    print(f"wrote {figdir}/trajectory_bank_sweep.png")


if __name__ == "__main__":
    main()
