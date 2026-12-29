"""Turn finished cross-section SU2 runs into the CFD numbers and figure in ANALYSIS.md.

    python scripts/cfd_results.py coarse=RUN_DIR medium=RUN_DIR fine=RUN_DIR
    python scripts/cfd_results.py --case heg coarse=RUN_DIR medium=RUN_DIR

Each RUN_DIR holds vol_solution.vtu and history.csv. Writes docs/cfd_results.json and
docs/figures/cfd_cross_section.png, or docs/heg_results.json and docs/figures/heg_cylinder.png for
the shock-tunnel cylinder (reentry.heg, compared with its measurements). The solutions themselves are 2-18 MB each and are not in the
repo, so the JSON records a SHA-256 of every file it read.

Besides standoff and q_w it checks the solution against things that do not depend on the targets:
  * mass: what crosses a ray from the wall to a point outside the shock must equal what the
    freestream carries through the same height, rho V r sin(theta)
  * total enthalpy along the stagnation ray, outside the wall layer
  * standoff against Hornung's cylinder fits, with the solution's own layer-average density
The density ratio, post-shock temperature and composition are deliberately not printed or stored:
computing them is STUDY.md S6-S7.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from plot_wall_heating import COLORS, INK, MUTED, wall_profile
from postprocess import read_vtu

from reentry import heg

RADIUS = 4.5
SPECIES = [f"Density_{k}" for k in range(5)]
ANGLES = (0, 15, 30, 45, 60, 75, 90)
MASS_ANGLES = (15, 30, 45, 60, 90)


@dataclass(frozen=True)
class Case:
    """Lengths [m] that depend on the body. Distances are off the wall on the stagnation ray."""

    radius: float
    beyond: float                 # the shock is outside this
    plateau: tuple[float, float]  # inside the shock layer, outside the wall layer
    enthalpy: tuple[float, float]  # where total enthalpy should be constant
    reach: float                  # end of the mass-balance rays, outside the shock at every angle


HULL = Case(RADIUS, 0.3, (0.2, 0.5), (0.1, 0.5), 4.9)
# The boundary layer is a larger share of the layer here (Reynolds number 36 times lower).
HEG = Case(heg.RADIUS, 0.004, (0.003, 0.006), (0.004, 0.006), 0.059)


def outer_crossing(d: np.ndarray, f: np.ndarray, level: float, beyond: float = 0.3) -> float:
    """Distance off the wall [m] of the outermost fall of f through level, linear between nodes."""
    i = np.where((f[:-1] > level) & (f[1:] <= level) & (d[1:] > beyond))[0][-1]
    return float(d[i] + (f[i] - level) / (f[i] - f[i + 1]) * (d[i + 1] - d[i]))


def ray(pts: np.ndarray, theta_deg: float, radius: float = RADIUS):
    """Node indices on the O-grid ray nearest theta_deg, sorted outwards, and its exact angle."""
    r = np.hypot(pts[:, 0], pts[:, 1])
    th = np.degrees(np.arctan2(pts[:, 1], -pts[:, 0]))
    wall = np.where(np.abs(r - radius) < 1e-6 * radius)[0]
    t = th[wall[np.argmin(np.abs(th[wall] - theta_deg))]]
    s = np.where(np.abs(th - t) < 2e-3)[0]
    return s[np.argsort(r[s])], float(t)


def mass_ratio(pts, momentum, rho_v_inf: float, theta_deg: float, reach: float = 4.9,
               radius: float = RADIUS) -> float:
    """Mass flow across a ray, wall to `reach`, over the freestream mass flow below its tip."""
    s, t = ray(pts, theta_deg, radius)
    r = np.hypot(pts[s, 0], pts[s, 1])
    s, r = s[r < radius + reach], r[r < radius + reach]
    a = np.radians(t)
    along = momentum[s, 0] * np.sin(a) + momentum[s, 1] * np.cos(a)
    flow = np.sum(0.5 * (along[1:] + along[:-1]) * np.diff(r))
    return float(flow / (rho_v_inf * r[-1] * np.sin(a)))


def hornung(eps: float) -> tuple[float, float]:
    """Cylinder standoff over radius: 2.14 eps (1 + eps/2) and the older 2.32 eps.

    Hornung (2019), arXiv:1906.06604, and Hornung (1972), J. Fluid Mech. 53, 149-176. eps is
    freestream density over the average density on the stagnation line.
    """
    return 2.14 * eps * (1 + eps / 2), 2.32 * eps


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def history(path: Path) -> dict:
    """Iterations, final density residual, and the rise in total wall heat over the last stretch."""
    lines = path.read_text().splitlines()
    names = [c.strip().strip('"').strip() for c in lines[0].split(",")]
    data = np.array([[float(v) for v in ln.split(",")] for ln in lines[1:]])
    hf = data[:, names.index("HF")]
    back = min(1000, len(hf) - 1)
    return {"iterations": len(hf), "rms_rho0": float(data[-1, names.index("rms[Rho_0]")]),
            "wall_heat_change_last_1000_percent": float(100 * (hf[-1] / hf[-1 - back] - 1))}


def analyse(run: Path, case: Case = HULL) -> tuple[dict, dict]:
    vtu = read_vtu(run / "vol_solution.vtu")
    P, pts = vtu.point_data, np.asarray(vtu.points, dtype=float)
    rho = sum(np.asarray(P[k], dtype=float) for k in SPECIES)
    mom = np.asarray(P["Momentum"], dtype=float)
    p, T = (np.asarray(P[k], dtype=float) for k in ("Pressure", "Temperature_tr"))
    H = (np.asarray(P["Energy"], dtype=float) + p) / rho
    far = int(np.argmin(pts[:, 0]))
    s, _ = ray(pts, 0.0, case.radius)
    d = np.hypot(pts[s, 0], pts[s, 1]) - case.radius

    p_wall = np.median(p[s][d < case.beyond])
    plateau = np.median(rho[s][(d > case.plateau[0]) & (d < case.plateau[1])])
    half_T = outer_crossing(d, T[s], 0.5 * (T[s].max() + T[far]), case.beyond)
    half_p = outer_crossing(d, p[s], 0.5 * (p_wall + p[far]), case.beyond)
    half_rho = outer_crossing(d, rho[s], 0.5 * (plateau + rho[far]), case.beyond)
    g = np.linspace(0, half_rho, 4000)
    fit, linear = hornung(rho[far] / np.interp(g, d, rho[s]).mean())
    layer = (d > case.enthalpy[0]) & (d < case.enthalpy[1])
    th, q = wall_profile(vtu, case.radius)

    hist = history(run / "history.csv")
    out = {
        "cells": int(sum(len(c) for kind, c in vtu.cells if kind in ("triangle", "quad"))),
        "nodes": len(pts), **hist,
        "standoff_m": {"half_temperature_rise": half_T, "half_wall_pressure": half_p,
                       "half_density_rise": half_rho},
        "q_stagnation_MW_m2": float(q[0]),
        "p_stagnation_kPa": float(p[s][0] / 1e3),
        "q_wall_MW_m2": {str(a): float(np.interp(a, th, q)) for a in ANGLES},
        "mass_flow_ratio": {str(a): mass_ratio(pts, mom, mom[far, 0], a, case.reach, case.radius)
                            for a in MASS_ANGLES},
        "enthalpy_spread_in_layer": float(np.ptp(H[s][layer]) / H[far]),
        "standoff_over_hornung": {"2.14e(1+e/2)": half_rho / (case.radius * fit),
                                  "2.32e": half_rho / (case.radius * linear)},
        "sha256": {f: sha256(run / f) for f in ("vol_solution.vtu", "history.csv")},
    }
    return out, {"theta": th, "q": q, "d": d, "p": p[s] / p_wall}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("runs", nargs="+", metavar="LABEL=RUN_DIR", help="up to three, coarse first")
    ap.add_argument("--case", choices=("hull", "heg"), default="hull")
    ap.add_argument("--outdir", default="docs")
    a = ap.parse_args()
    if len(a.runs) > len(COLORS):
        ap.error("at most three runs")
    outdir = Path(a.outdir)
    if a.case == "heg":
        case, stem, figure = HEG, "heg_results", "heg_cylinder"
        band, target = [heg.PUBLISHED_CFD_STANDOFF, heg.MEASURED_STANDOFF], heg.MEASURED_QW[0] / 1e6
        about = "HEG cylinder, condition I, 300 K isothermal non-catalytic wall, SU2 v8.6.0"
        targets = {"standoff_measured_m": heg.MEASURED_STANDOFF,
                   "standoff_published_cfd_m": heg.PUBLISHED_CFD_STANDOFF,
                   "q_measured_MW_m2": [q / 1e6 for q in heg.MEASURED_QW],
                   "q_published_noncatalytic_MW_m2": [q / 1e6 for q in heg.PUBLISHED_NONCATALYTIC_QW],
                   "p_measured_kPa": heg.MEASURED_P0 / 1e3}
        names = ("published CFD to measured", f"measured, {target:.1f} MW/m²")
    else:
        case, stem, figure = HULL, "cfd_results", "cfd_cross_section"
        ref = json.loads(Path("docs/analysis_results.json").read_text())["tier_checks"]
        band, target = ref["standoff_billig_real_gas_band_m"], ref["q_cyl_at_Vn_MW_m2"]
        about = ("hull cross-section, M 20.1, 1500 K isothermal non-catalytic wall, first order, "
                 "SU2 v8.6.0, final stage at CFL 20")
        targets = {"standoff_band_m": band, "q_MW_m2": target}
        names = ("target band", f"correlation, {target:.3f} MW/m²")

    runs, curves = {}, {}
    for spec in a.runs:
        label, path = spec.split("=", 1)
        runs[label], curves[label] = analyse(Path(path), case)
    result = {
        "case": about, "targets": targets, "runs": runs,
    }
    x = [r["standoff_m"]["half_temperature_rise"] for r in runs.values()]
    if len(x) == 3 and (x[0] - x[1]) * (x[1] - x[2]) > 0:
        # cell size halves between levels, so a first-order scheme should give 1 here
        result["observed_order_standoff"] = float(np.log2((x[0] - x[1]) / (x[1] - x[2])))
    (outdir / "figures").mkdir(parents=True, exist_ok=True)
    (outdir / f"{stem}.json").write_text(json.dumps(result, indent=2) + "\n")

    plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": MUTED,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": "#cccccc"})
    mm, unit = (1e3, "mm") if a.case == "heg" else (1.0, "m")
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.6), dpi=150)
    for (label, c), color in zip(curves.items(), COLORS):
        name = f"{label}, {runs[label]['cells']:,} cells"
        left.plot(c["d"] * mm, c["p"], color=color, lw=2, label=name)
        right.plot(c["theta"], c["q"], color=color, lw=2, label=name)
    left.axvspan(*(mm * b for b in band), color="0.92", zorder=0, label=names[0])
    left.set(xlim=(0, 1.15 * mm * band[1]), xlabel=f"distance from the wall [{unit}]", ylabel="pressure / wall pressure",
             title="Stagnation line")
    right.plot(0, target, "D", ms=8, color=INK, mec="white", clip_on=False, zorder=5,
               label=names[1])
    right.set(xlim=(0, 180), xlabel="angle from the stagnation point [deg]", ylabel="q_w [MW/m²]",
              title="Wall heat flux")
    for ax in (left, right):
        ax.grid(color="#eeeeee")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, labelcolor=INK)
    fig.tight_layout()
    fig.savefig(outdir / "figures" / f"{figure}.png")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
