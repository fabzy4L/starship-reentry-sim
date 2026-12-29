"""Write SU2 NEMO (thermochemical non-equilibrium) configs for one trajectory point.

Option names checked on 2026-12-21 against SU2 `master` source (config_template.cfg,
option_structure.hpp, CDriver.cpp, CNEMOCompOutput.cpp) and the NEMO test case
TestCases/nonequilibrium/viscwedge_mpp. Stage 1 run through SU2 v8.6.0 (prebuilt
linux64-mpi) on 2026-12-28; every option here was accepted. Stage 2 also runs, on the
coarse cross-section grid only, and has not given a usable answer (see Two stages).

Solver choices, and why:
  * SU2_NONEQ + AIR-5, two-temperature (Park). Species order in SU2_NONEQ is
    N2, O2, NO, N, O, so the freestream mass fractions are (0.77, 0.23, 0, 0, 0).
    (Mutation++ uses a different order: N, O, NO, N2, O2.)
  * AUSM convective flux. NEMO accepts ROE, AUSM, AUSMPLUSUP2, AUSMPLUSM and MSW. The
    AUSM family is less prone than Roe to the carbuncle on blunt-body bow shocks. This was
    AUSMPLUSM until 2026-12-28: started from the same rough shock layer at CFL 0.5 on the
    coarse O-grid, AUSMPLUSM gave unphysical points from the second iteration on, and AUSM
    gave none in 100 iterations. AUSM is also what the NEMO test case viscwedge_mpp uses.
  * The cross slice starts from a rough shock layer, not freestream (init_shock_layer.py).
    Correction to the mesh diagnosis below: the old grid was too coarse where the shock
    belongs, but the shock never got that far. It had formed and was 0.4-0.6 mm off the wall
    after up to 25,000 iterations, because the 3-6e-6 m wall cells set the local time step.
    The same start on the O-grid stalls the same way (0.05 mm after 1,300 iterations).
    Coarse grid, first order, 30,000 iterations at CFL 20 (2026-12-28): standoff 0.814 m,
    stagnation q_w 0.1555 MW/m^2, total wall heat still rising 1.1 % over the last 5,000
    iterations. Earlier starts at 0.6 and 1.8 m both reached 0.814 m.
  * CFL after a seeded or interpolated start. The written value is 0.5: from the seeded
    start, CFL 2 threw 3e5 Pa spikes at the shoulder and CFL 10 diverged. A settled field
    on the same grid does take CFL 20. A field interpolated onto another grid does not:
    the medium and fine grids went unphysical within 80 iterations at CFL 20, and stayed
    clean when taken through 1,000 iterations at 0.5 and 1,000 at 5 first.
  * EULER_IMPLICIT at fixed CFL. NEMO allocates Jacobians for implicit runs.
    An explicit scheme at CFL 0.3 needs far more than 20k iterations on 3e-6 m
    wall cells.
    CFL adaptation is OFF, and that is not a fix. It was on until 2026-12-28, when
    the case diverged: on the 8,569-cell cross-section grid, CFL_ADAPT_PARAM=
    (0.5, 1.05, 0.05, 50.0) takes CFL from 0.5 to the ceiling of 50 in about 100
    iterations (1.05^94), which this flow will not take first-order from freestream.
    RMS density went from -1.65 to +8.6 by iteration 1 and SU2 exited on
    "Residual > 10^20" at iteration 1025.

    Capped adaptation was then tried on that grid, 2000 iterations each from
    freestream (2026-12-28), to see whether a modest ceiling would hold:
        CFL_ADAPT= NO, CFL 0.5                       rms[Rho_0] -2.35   <- in use
        adiabatic wall instead of isothermal         rms[Rho_0] -2.38
        cap 10, LINEAR_SOLVER_ITER 50, tol 1e-8      rms[Rho_0] -0.79
        cap 5, adaptation delayed to iteration 500   diverged, +7.9 at iter 1824
        cap 20                                       diverged, +12.6 at iter 1421
        cap 10                                       diverged, +14.7 at iter 657
    Every capped setting diverges, and the two that survive do not converge: the
    residual starts at -1.65 and the best of them reaches -2.35, a drop of 0.7
    orders in 2000 iterations. None of them, and no run on this grid so far,
    produces a bow shock: shock standoff measures 0.000 m and windward
    Pressure_Coefficient 0.10 to 0.42, against about 1.8 for a Mach 20 stagnation
    point. A control run with SOLVER= NEMO_EULER and a slip wall (no boundary
    layer, no wall heat transfer, the simplest blunt-body problem there is) also
    produces no shock, which rules out the CFL, the viscous wall and the
    isothermal boundary condition together.

    The diagnosis below was written before the seeded start was tried and is half right:
    see the correction above. The mesh was too coarse at the shock, and it has been
    replaced, but the new mesh started from freestream leaves the shock on the wall too.
    On the stagnation ray the structured boundary-layer block ends 0.31 m off the
    wall with cells growing 1.15x, and the unstructured mesh outside it jumps
    straight to 0.60 m (growth 12.9), then 0.50 m, then 11.5 m (growth 22.8).
    The bow shock has to stand 0.88-1.23 m off the wall, where this mesh has two
    cells; 110 of the 142 radial nodes on that ray sit inside the first 10 cm and
    4 lie between 0.5 and 1.5 m. The shock falls into the 11.5 m cell and is
    smeared away, which is also why the wall heat flux (15-20 MW/m^2) is a
    237 K -> 1500 K jump across one 6 um cell rather than shock-layer heating.
    The cell-size ratio across the mesh, 11.5 m to 6 um, is why any CFL above
    about 1 blew up on that grid. CFL_ADAPT_PARAM is
    still written so a ceiling can be set deliberately, and is inert while
    CFL_ADAPT is NO.
  * Where the wall heat flux is. Under NEMO, SURFACE_CSV ignores VOLUME_OUTPUT and
    writes conservative variables only; adding HEAT or HEAT_FLUX to the group list
    does not change it (all three tried against v8.6.0, 2026-12-28). The PARAVIEW
    file already carries Heat_Flux, Skin_Friction_Coefficient, Mach, Pressure and
    Temperature_tr/ve, so validation target 3 reads from there. It has a Y_Plus array too,
    but NEMO fills it with zeros; postprocess.py computes y+ from the solution instead. This case writes
    no surface_flow.csv at all, whatever other SU2 solvers do.
  * Two stages. Stage 1 is first order (MUSCL off), to get the bow shock in place without
    limiter trouble. Stage 2 restarts from it with MUSCL and the Venkatakrishnan limiter
    for the heat-flux answer. Stage 2 CFL is 0.5, for stability: 1.0 diverged on the coarse
    grid with the refined band ending at 2.5 m. At 0.5 that grid also went unphysical after
    about 3,900 iterations, while the grid with the 5 m band ran 18,000 without an
    unphysical point. That run still did not converge: rms[Rho_0] stayed near -2.5, total
    wall heat wandered between 0.95e6 and 1.01e6 with no trend, and q_w was not symmetric
    about the stagnation point (0.101 against 0.095 MW/m^2 at +30 and -30 degrees).
"""
from __future__ import annotations

import math
from pathlib import Path

from .atmosphere import atmosphere

TEMPLATE = """\
% Auto-generated by reentry.su2_case -- edit the generator, not this file.
% {point_note}
% Slice: {section_note}
% Stage {stage}: {stage_note}
SOLVER= NEMO_NAVIER_STOKES
MATH_PROBLEM= DIRECT
RESTART_SOL= {restart}
READ_BINARY_RESTART= {binary}

% ---- Gas model: 5-species air (N2, O2, NO, N, O), two-temperature (Park) ----
FLUID_MODEL= SU2_NONEQ
GAS_MODEL= AIR-5
GAS_COMPOSITION= {composition}
TRANSPORT_COEFF_MODEL= WILKE
FROZEN_MIXTURE= NO

% ---- Freestream ----
MACH_NUMBER= {mach:.4f}
AOA= 0.0
FREESTREAM_PRESSURE= {p:.6e}
FREESTREAM_TEMPERATURE= {T:.3f}
FREESTREAM_TEMPERATURE_VE= {T:.3f}
INIT_OPTION= TD_CONDITIONS
REF_DIMENSIONALIZATION= DIMENSIONAL

% ---- Boundaries (names from gmsh physical groups) ----
MARKER_ISOTHERMAL= ( wall, {t_wall:.1f} )
MARKER_FAR= ( farfield )
MARKER_PLOTTING= ( wall )
MARKER_MONITORING= ( wall )

% ---- Numerics ----
NUM_METHOD_GRAD= WEIGHTED_LEAST_SQUARES
CONV_NUM_METHOD_FLOW= AUSM
MUSCL_FLOW= {muscl}
SLOPE_LIMITER_FLOW= VENKATAKRISHNAN
VENKAT_LIMITER_COEFF= 0.05
TIME_DISCRE_FLOW= EULER_IMPLICIT
CFL_NUMBER= {cfl}
% Adaptation off since 2026-12-28: with it on the case diverged by iteration 1025.
% See the module docstring for the three settings tried and their residuals.
CFL_ADAPT= {cfl_adapt}
% (factor down, factor up, min, max, acceptable linear residual, start iteration)
% Inert while CFL_ADAPT is NO; kept so the ceiling is a deliberate choice.
CFL_ADAPT_PARAM= ( 0.5, 1.05, {cfl_min}, {cfl_max}, 0.001, 0 )
LINEAR_SOLVER= FGMRES
LINEAR_SOLVER_PREC= ILU
LINEAR_SOLVER_ERROR= 1E-4
LINEAR_SOLVER_ITER= 20
ITER= {iters}
CONV_RESIDUAL_MINVAL= -8

% ---- I/O ----
MESH_FILENAME= {mesh}
MESH_FORMAT= SU2
SOLUTION_FILENAME= {solution}
RESTART_FILENAME= {restart_out}
% CSV writes the volume solution as plain text. PARAVIEW is binary-appended XML, which
% needs meshio or a parser; the standoff measurement only wants rho and T on a line.
OUTPUT_FILES= (RESTART, CSV, PARAVIEW, SURFACE_CSV)
% Heat_Flux, Skin_Friction_Coefficient and Temperature_tr/ve are written to the PARAVIEW
% file by this group list already -- checked against v8.6.0 output, 2026-12-28. Y_Plus is
% there too but all zeros under NEMO.
% SURFACE_CSV ignores the group list under NEMO and writes conservative variables only,
% so read wall q_w (validation target 3) from the PARAVIEW file, not from surface.csv.
VOLUME_OUTPUT= (COORDINATES, SOLUTION, PRIMITIVE)
SCREEN_OUTPUT= (INNER_ITER, RMS_DENSITY_0, RMS_ENERGY, TOTAL_HEATFLUX)
HISTORY_OUTPUT= (ITER, RMS_RES, HEAT)
OUTPUT_WRT_FREQ= 500
"""

_STAGES = {
    1: {"muscl": "NO", "restart": "NO", "cfl": 0.5, "cfl_adapt": "NO",
        "cfl_min": 0.05, "cfl_max": 50.0, "iters": 5000,
        "note": "first order from freestream, to place the bow shock"},
    2: {"muscl": "YES", "restart": "YES", "cfl": 0.5, "cfl_adapt": "NO",
        "cfl_min": 0.1, "cfl_max": 50.0, "iters": 20000,
        "note": "second order (MUSCL + Venkatakrishnan), restarted from stage 1"},
}


def write_config(
    h: float, v: float, out: str | Path | None = None,
    section: str = "side", alpha_deg: float = 65.0, stage: int = 1,
    mesh: str | None = None, t_wall: float = 1500.0, iters: int | None = None,
) -> Path:
    """Write the stage-1 or stage-2 config for the side or cross-section slice.

    side:  full flight Mach, body rotated to alpha in the mesh, AOA = 0.
    cross: crossflow only, M_n = M sin(alpha). The spanwise V cos(alpha) is not in a
           2D run, so the total enthalpy is lower than flight and the stagnation-line
           q_w compares to the UNSWEPT cylinder correlation at V_n, not to the swept one.
    """
    if section not in ("side", "cross"):
        raise ValueError("section must be 'side' or 'cross'")
    st = atmosphere(h)
    s = _STAGES[stage]
    mach_flight = v / st.a
    if section == "cross":
        mach = mach_flight * math.sin(math.radians(alpha_deg))
        note = f"hull cross-section, crossflow M_n = M sin({alpha_deg:.0f} deg)"
    else:
        mach = mach_flight
        note = f"side view, stadium at alpha = {alpha_deg:.0f} deg"
    # The cross slice starts from a rough shock layer (scripts/init_shock_layer.py writes
    # init_cross.csv); see the module docstring. The side slice still starts from freestream.
    seeded = section == "cross" and stage == 1
    out = Path(out or f"cfd/su2/starship_2d_{section}_s{stage}.cfg")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(TEMPLATE.format(
        point_note=f"Trajectory point: h = {h / 1e3:.1f} km, V = {v:.0f} m/s, "
                   f"flight M = {mach_flight:.2f}",
        composition="(0.77, 0.23, 0.0, 0.0, 0.0)", mach=mach, p=st.p, T=st.T,
        section_note=note, stage=stage,
        stage_note="first order from a rough shock layer (init_cross.csv)" if seeded else s["note"],
        restart="YES" if seeded else s["restart"], binary="NO" if seeded else "YES",
        muscl=s["muscl"], cfl=s["cfl"], cfl_adapt=s["cfl_adapt"],
        cfl_min=s["cfl_min"], cfl_max=s["cfl_max"],
        iters=iters or s["iters"], t_wall=t_wall,
        mesh=mesh or f"mesh_starship_2d_{section}.su2",
        solution="init_cross" if seeded else f"restart_{section}_s1", restart_out=f"restart_{section}_s{stage}",
    ))
    return out


def write_case(h: float, v: float, section: str = "side", alpha_deg: float = 65.0,
               outdir: str | Path = "cfd/su2", **kw) -> list[Path]:
    """Both stages for one slice."""
    return [write_config(h, v, Path(outdir) / f"starship_2d_{section}_s{k}.cfg",
                         section=section, alpha_deg=alpha_deg, stage=k, **kw) for k in (1, 2)]
