"""HEG shock-tunnel cylinder, condition I: validation target 2 on this repo's own setup.

A 45 mm radius cylinder across a 5,956 m/s stream of partly dissociated air in DLR's High
Enthalpy Shock Tunnel (Karl et al., AIAA 2003-4252), used since as a CFD test case by five
groups in Knight et al. (2012), Prog. Aerosp. Sci. 48-49, 8-26.
Results are in docs/heg_results.json and ANALYSIS.md.
It has a measured standoff, wall pressure and heat flux, and a published SU2-NEMO answer, so
it separates a fault in this setup from a doubtful target in the hull case.

Everything the hull case uses is kept (AIR-5, AUSM, seeded start, two stages, O-grid), with
three differences that belong to the experiment:
  * the freestream carries atomic oxygen and nitric oxide from the nozzle expansion
  * the wall is at 300 K, so the gas next to it is denser and the first cell must be thinner
  * the radius is 1/100 of the hull's, so the grid recipe is the hull's divided by 100

Freestream: Knight et al. (2012) Table 2, checked against the paper on 2026-12-29. The mass
fractions there add up to 0.99999 and are normalised here. Pressure comes from rho, T and the
composition (484 Pa, 1.7 % above the tabulated 476 Pa), as that paper does, so that the
density is the tabulated one. Published computations assume T_ve = T in the freestream.
"""
from __future__ import annotations

import math
from pathlib import Path

from .correlations import cylinder_stagnation_line, sutton_graves_enthalpy, wall_cell_height
from .geometry import Stadium
from .su2_case import _STAGES, TEMPLATE

RADIUS = 0.045     # m
V_INF = 5956.0     # m/s
RHO_INF = 1.547e-3  # kg/m^3
T_INF = 901.0      # K
T_WALL = 300.0     # K, isothermal and non-catalytic in the published comparisons
_Y = (0.7543, 0.00713, 0.01026, 6.5e-7, 0.2283)  # N2, O2, NO, N, O (SU2_NONEQ order)
# SU2 stops unless the written fractions add up to 1 to about 1e-9 (v8.6.0 rejected 0.999999993),
# so the four small ones are rounded to 9 decimals and N2 takes the remainder.
_REST = tuple(round(y / sum(_Y), 9) for y in _Y[1:])
MASS_FRACTIONS = (round(1 - sum(_REST), 9), *_REST)

# What to compare with, at the stagnation point. Standoff is from arXiv:2611.19410 section 8.1,
# quoting Karl et al. (2003). Heat flux: Knight et al. (2012) Fig. 13 has 7.4 MW/m^2 at 0 deg
# (7.402 +/- 0.220 in arXiv:2309.09657 Table 7) with points up to 7.9 at 5 deg, and
# arXiv:2611.19410 Table 3 quotes 7.60 from Karl et al.
# The wall model matters here, and so does the code. Knight's non-catalytic solutions give 5.97
# (Nompelis) and 7.0 (Lani); Nompelis with a fully catalytic wall gives 7.3, 23 % more. A
# non-catalytic run between about 6.0 and 7.2 is therefore in line with published work.
MEASURED_STANDOFF = 0.0103        # m
MEASURED_QW = (7.40e6, 7.60e6)    # W/m^2
PUBLISHED_NONCATALYTIC_QW = (5.97e6, 7.24e6)  # W/m^2, lowest (Nompelis) and highest (SU2-NEMO)
MEASURED_P0 = 52.2e3              # Pa
PUBLISHED_CFD_STANDOFF = 0.0094   # m, non-catalytic, half temperature rise
PUBLISHED_SU2_QW = 7.24e6         # W/m^2, SU2-NEMO, non-catalytic (Maier et al. 2021)

_RU = 8314.4621  # J/(kmol K)
_MOLAR = (28.0134, 31.9988, 30.0061, 14.0067, 15.9994)
_ROT_DOF = (2, 2, 2, 0, 0)

H0 = 22.4e6  # J/kg, total enthalpy, Knight et al. Table 2

SCALE = RADIUS / Stadium().radius  # 1/100
# Billig's shape at M 8.8 with the measured standoff is 56 mm off the wall at 90 deg.
SHOCK_REACH = 0.060  # m


def freestream() -> dict[str, float]:
    """Pressure [Pa], frozen gamma, sound speed [m/s] and Mach number of the test stream.

    gamma = 1 + R / cv with cv from translation and rotation only, which is how SU2 NEMO
    turns MACH_NUMBER into a velocity. Published Mach numbers (8.98) use another gamma, so
    velocity is what has to match, not Mach.
    """
    rs = [_RU / m for m in _MOLAR]
    r = sum(y * k for y, k in zip(MASS_FRACTIONS, rs))
    cv = sum(y * k * (1.5 + d / 2) for y, k, d in zip(MASS_FRACTIONS, rs, _ROT_DOF))
    gamma = 1 + r / cv
    a = math.sqrt(gamma * r * T_INF)
    return {"p": RHO_INF * r * T_INF, "gamma": gamma, "a": a, "mach": V_INF / a}


def correlation_qw() -> float:
    """Stagnation heating [W/m^2] the hull case's correlation gives here: Sutton-Graves over sqrt(2).

    Uses the measured stagnation pressure and enthalpy, so the partly dissociated stream is in it.
    Air at the 300 K wall is taken as 0.3 MJ/kg.
    """
    return cylinder_stagnation_line(sutton_graves_enthalpy(MEASURED_P0, RADIUS, H0, 0.300e6))


def mesh_args(scale: float = 1.0) -> dict:
    """build_mesh arguments: the hull recipe at 1/100, first cell sized for the 300 K wall.

    The first cell is set to the same wall cell Reynolds number as the hull's 3e-6 m (0.79),
    0.066 um. A published grid study of this case (arXiv:2309.09657) was settled at 0.1 um.
    As in make_mesh.py, scale shrinks the first cell but never raises it.
    The shock-layer cells are 0.034 rather than the hull's 0.04 because the gate is 30 cells in
    twice the standoff, and 10.3 mm is thinner than the 11-12 mm that 1/100 of the hull allows.
    """
    first = wall_cell_height(RHO_INF, V_INF, T_WALL, re_cell=0.79)
    return {
        "body": Stadium(radius=RADIUS, length=2 * RADIUS), "section": "cross",
        "farfield": (-20.0 * SCALE, -45.0 * SCALE, 60.0 * SCALE, 45.0 * SCALE),
        "first_cell": first * min(scale, 1.0), "wall_size": 0.15 * SCALE * scale,
        "shock_size": 0.034 * SCALE * scale, "shock_reach": SHOCK_REACH,
        "far_size": 4.0 * SCALE * scale,
    }


def write_case(outdir: str | Path = "cfd/su2/heg", iters: int | None = None) -> list[Path]:
    """Stage 1 and stage 2 configs, same numerics as the hull cross-section."""
    fs = freestream()
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    paths = []
    for stage, s in _STAGES.items():
        seeded = stage == 1
        text = TEMPLATE.format(
            point_note=f"HEG cylinder condition I: R = 45 mm, V = {V_INF:.0f} m/s, "
                       f"rho = {RHO_INF:.3e} kg/m^3 (reentry.heg)",
            section_note="cylinder across the stream, 2D", stage=stage,
            stage_note="first order from a rough shock layer (init_heg.csv)" if seeded else s["note"],
            composition="(" + ", ".join(f"{y:.9f}" for y in MASS_FRACTIONS) + ")",
            mach=fs["mach"], p=fs["p"], T=T_INF, t_wall=T_WALL,
            restart="YES", binary="NO" if seeded else "YES",
            muscl=s["muscl"], cfl=s["cfl"], cfl_adapt=s["cfl_adapt"],
            cfl_min=s["cfl_min"], cfl_max=s["cfl_max"], iters=iters or s["iters"],
            mesh="mesh_heg.su2", solution="init_heg" if seeded else "restart_heg_s1",
            restart_out=f"restart_heg_s{stage}",
        )
        path = outdir / f"heg_s{stage}.cfg"
        path.write_text(text)
        paths.append(path)
    return paths
