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

Owner: Primo (PhD, biomedical materials science). Strong on materials and thermal, new to
CFD tooling. Explain solver choices when you make them; don't hide them.

## Physics conventions (do not change silently)
- Freestream moves in **+x**. Belly faces **-x**. Angle of attack `alpha` = angle between
  the hull axis and +x. Sweep of the belly "leading edge" Λ = 90° − α.
- SI units everywhere. Temperatures in K. Heat flux in W/m² in code, MW/m² in reports.
- Geometry is a 2D side-view **stadium** (L = 50 m, R = 4.5 m). No flaps, no nose ogive
  yet. Any result that depends on flaps or 3D crossflow is out of scope for this geometry.
- Vehicle mass, C_D, reference area and L/D in `VehicleConfig` are **assumptions**, not
  SpaceX data. Label them as such in any output.
- `field.py` is a **surrogate**, never present it as a flow solution.

## Commands
```bash
pip install -e ".[dev]"            # add ",mesh" for gmsh (needs libGLU on Linux)
pytest -q                           # must stay green
python scripts/run_trajectory.py --su2     # peak-heating point -> cfd/su2/starship_2d.cfg
python scripts/plot_field.py --alpha 65    # surrogate field -> out/field.png
python scripts/make_mesh.py --alpha 65     # hybrid BL mesh -> cfd/su2/mesh_starship_2d.su2
cd cfd/su2 && mpirun -n 4 SU2_CFD starship_2d.cfg
```

## Rules for working in this repo
- Every new correlation: cite source + validity range in the docstring, add a test
  against a published or hand-checked value.
- Never tune a correlation constant to make a plot look right. If tiers disagree,
  report the disagreement and its likely cause.
- `cfd/su2/*.cfg` is generated, so edit `su2_case.py`. SU2 option names drift between
  versions; check against the installed `SU2_CFD` and its
  `TestCases/nonequilibrium/` examples before claiming a config works.
- Mesh quality gates before any production run: first-cell height giving cell Reynolds
  number ≲ 1 at the wall, y+ < 1, BL growth ratio ≤ 1.2, and a grid-convergence check
  (3 levels) on stagnation-line heat flux.
- Outputs go in `out/` (git-ignored). Never commit meshes > 20 MB or solver restarts.

## Validation targets (in order)
1. Normal-shock and atmosphere tests (done).
2. 2D cylinder in Mach ~10–25 nitrogen/air vs. published SU2 NEMO / LAURA cases:
   standoff distance and stagnation-line heat flux within ~10 %.
3. Stadium at α = 65°: compare SU2 stagnation-line q_w to the swept-cylinder correlation.
4. Only then: flaps, Edney-type shock interaction studies, 3D.

## Roadmap / open work
- [ ] `postprocess.py`: read SU2 `surface_flow.csv`, plot q_w(s) vs correlation.
- [ ] Billig shock-shape fit vs. CFD shock location.
- [ ] Add flap geometry; study hinge-gap heating (Edney IV is a hypothesis, not a fact).
- [ ] Coupled TPS conduction: tile (silica, ε≈0.85) + steel substrate 1D transient.
- [ ] Mars/lunar-return velocities (>10 km/s): shock-layer radiation becomes significant;
      the current model ignores it.
