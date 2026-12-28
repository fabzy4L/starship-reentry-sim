# CLAUDE.md — starship-reentry-sim

## What this is
A study of Starship's belly-first hypersonic reentry, built in three tiers of fidelity
that must agree with each other before anyone trusts the higher tier:

1. **Correlations** (`src/reentry/correlations.py`) — Sutton–Graves, Billig standoff,
   swept-cylinder heating, perfect-gas normal shock, radiative-equilibrium wall temp.
2. **Trajectory + surrogate field** (`trajectory.py`, `field.py`) — planar 3-DOF entry
   and an analytic temperature field. Fast, approximate, for intuition and sanity bounds.
3. **CFD** (`mesh.py` → gmsh, `su2_case.py` → SU2 NEMO, 5-species air, two-temperature).
   The real answer, once validated.

Owner: Fabian Alvarez-Primo (PhD, Materials Science and Engineering). Explain every solver
choice where it is made, with the reason, so someone reading the repo can check the case
without asking.

## Physics conventions (do not change silently)
- Freestream moves in **+x**. Belly faces **-x**. Angle of attack `alpha` = angle between
  the hull axis and +x. Sweep of the belly "leading edge" Λ = 90° − α.
- SI units everywhere. Temperatures in K. Heat flux in W/m² in code, MW/m² in reports.
- Two 2D slices of the hull (L = 50 m, R = 4.5 m):
  - **side**: the stadium seen from the side at α. In 2D planar it is an infinitely wide
    slab, so its windward face is flat. Use it for end caps and, later, flaps.
  - **cross**: the cross-section normal to the axis, a 4.5 m circle in the crossflow
    M sin α. This is the slice the swept-cylinder correlation describes. It lacks the
    spanwise V cos α, so compare its q_w with the *unswept* cylinder at V sin α.
  No flaps, no nose ogive yet. Anything that depends on flaps or 3D crossflow is out of scope.
- Vehicle mass, C_D, reference area and L/D in `VehicleConfig` are **assumptions**, not
  SpaceX data. Label them as such in any output.
- `field.py` is a **surrogate**, never present it as a flow solution.

## Study track (read before helping with anything in it)
This repo is also how Fabian keeps his physics and math sharp. [STUDY.md](STUDY.md) has the
units; `src/reentry/study.py`, `tests/test_study.py` and `study/` are his.
- Don't write or fix code there. Don't put solutions in comments, commits or chat.
- Hints go by the level he asks for (1: a question, 2: the principle by name, 3: the setup).
  A worked solution only when he says "show me".
- Review finished units: check the derivation and code, then ask him to explain one step
  back before calling it done.
- If a request elsewhere in the repo would solve a study unit for him (e.g. "add equilibrium
  air to field.py"), say so and ask whether he wants to do it as S7 first.

## Commands
```bash
pip install -e ".[dev]"            # add ",mesh" for gmsh (needs libglu1-mesa on Linux)
pytest -q                           # must stay green
python scripts/run_trajectory.py --su2     # peak heating -> cfd/su2/starship_2d_{side,cross}_s{1,2}.cfg
python scripts/plot_field.py --alpha 65    # surrogate field -> out/field.png
python scripts/make_mesh.py --section cross   # -> cfd/su2/mesh_starship_2d_cross.su2
python scripts/make_mesh.py --section side --alpha 65
python scripts/check_mesh.py cfd/su2/mesh_starship_2d_cross.su2   # markers, first cell, Re_cell
python scripts/analysis_runs.py            # regenerates ANALYSIS.md numbers + docs/figures
cd cfd/su2 && mpirun -n 4 SU2_CFD starship_2d_cross_s1.cfg && mpirun -n 4 SU2_CFD starship_2d_cross_s2.cfg
```

## Rules for working in this repo
- Every new correlation: cite source + validity range in the docstring, add a test
  against a published or hand-checked value.
- Never tune a correlation constant to make a plot look right. If tiers disagree,
  report the disagreement and its likely cause.
- `cfd/su2/*.cfg` is generated, so edit `su2_case.py`. SU2 option names drift between
  versions; check against the installed `SU2_CFD` and its
  `TestCases/nonequilibrium/` examples before claiming a config works. Stage 1 was run
  under SU2 v8.6.0 (prebuilt linux64-mpi, NEMO present) on 2026-12-28 and every option
  was accepted. `CFL_ADAPT` is `NO` because adaptation diverged at iteration 1025, and
  capping the ceiling at 5, 10 or 20 diverges too (tested 2026-12-28; `su2_case.py`
  docstring has every residual). Do not tune the CFL further: **no run on the current
  cross-section grid produces a bow shock at all**, including an inviscid slip-wall
  control, because the mesh has two cells where the shock has to stand. The mesh comes
  first; see the roadmap.
- Wall heat flux comes from the PARAVIEW file (`Heat_Flux`, with `Y_Plus`,
  `Skin_Friction_Coefficient` and `Temperature_tr`/`_ve`), not from `surface.csv`:
  under NEMO the surface writer ignores `VOLUME_OUTPUT` and emits conservative
  variables only. This case writes no `surface_flow.csv` at all, whatever other SU2
  solvers do, so anything reading SU2 output here targets `vol_solution.vtu`.
- Mesh quality gates before any production run: first-cell height giving cell Reynolds
  number ≲ 1 at the wall, y+ < 1, BL growth ratio ≤ 1.2, and a grid-convergence check
  (3 levels) on stagnation-line heat flux. One more gate, added 2026-12-28 after the
  grid that met the others still produced no shock: **resolution in the shock layer**,
  at least ~30 cells between the wall and twice the expected standoff, growth ≤ 1.2
  across the boundary-layer-to-outer-mesh join. The current grid puts 110 of 142 radial
  nodes inside the first 10 cm and 4 between 0.5 and 1.5 m, and jumps from 0.046 m to
  0.60 m to 11.5 m cells right where the shock belongs.
- Outputs go in `out/` (git-ignored). Never commit meshes > 20 MB or solver restarts.

## Validation targets (in order)
1. Normal-shock and atmosphere tests (done).
2. 2D cylinder in Mach ~10–25 nitrogen/air vs. published SU2 NEMO / LAURA cases:
   standoff distance and stagnation-line heat flux within ~10 %.
3. Cross-section slice at the peak-heating point: SU2 standoff vs Billig at M sin α
   (0.88–1.23 m with real-gas thinning) and stagnation-line q_w vs the unswept cylinder at
   V sin α (0.196 MW/m²). The swept-cylinder number (0.227) needs a 3D periodic slab.
4. Only then: flaps, Edney-type shock interaction studies, 3D.

## Roadmap / open work
- [ ] **Shock-layer mesh (blocks everything in the CFD tier).** `mesh.py` grades the
      boundary layer correctly (1.15 growth from 6 µm out to 0.31 m) and then hands off
      to an unstructured outer mesh with 0.5-11.5 m cells, so the bow shock at 0.88-1.23 m
      has two cells to form in and is smeared away. Refine out to ~2.5 m at growth ≤ 1.2
      and re-run stage 1 before touching the solver settings again.
- [x] `postprocess.py`: reads `Heat_Flux` off the wall in the SU2 PARAVIEW file,
      measures shock standoff on the stagnation ray and compares both against the
      target-3 numbers. Built-in reader for binary-appended VTK XML, `meshio` optional
      (`pip install -e ".[post]"`). This is what measured the zero standoff.
- [ ] Billig shock-shape fit vs. CFD shock location.
- [ ] Add flap geometry; study hinge-gap heating (Edney IV is a hypothesis, not a fact).
- [x] Coupled TPS conduction: tile (silica, ε≈0.85) + steel substrate 1D transient (`tps.py`, ANALYSIS_tps.md; material values assumed).
- [ ] Equilibrium air from partition functions (N2, O2, NO, N, O), STUDY.md S6–S7 (Fabian's): post-shock T,
      composition and density ratio; replaces the hand-set `T_SHOCK_MAX` and the 30–50 %
      standoff thinning rule.
- [ ] 3D periodic slab of the swept cylinder (closes the spanwise gap in target 3).
- [ ] Bank-angle modulation instead of constant bank.
- [ ] Mars/lunar-return velocities (>10 km/s): shock-layer radiation becomes significant;
      the current model ignores it.
