# starship-reentry-sim

Belly-first hypersonic reentry of a Starship-like lifting cylinder, from back-of-envelope
correlations up to a thermochemical non-equilibrium CFD case. Write-up of the first pass:
[ANALYSIS.md](ANALYSIS.md).

| Tier | Module | Output |
|---|---|---|
| Correlations | `reentry.correlations` | stagnation heating, standoff, shock jumps, wall T, wall cell Re |
| Trajectory | `reentry.trajectory` | V–h path, q(t), g(t), peak-heating point |
| Surrogate field | `reentry.field` | analytic T field + O-grid overlay (`out/field.png`) |
| CFD setup | `reentry.mesh`, `reentry.su2_case` | gmsh hybrid BL mesh + SU2 NEMO configs (two slices, two stages) |

## Study track

[STUDY.md](STUDY.md): seven units (shocks, atmosphere, entry dynamics, stagnation heating,
tile conduction, statistical thermodynamics, equilibrium shock) worked by hand and in code,
with checks in `tests/test_study.py`. Claude coaches there and doesn't write the answers.

## Software

| Need | What | Notes |
|---|---|---|
| Correlations, trajectory, field | Python ≥ 3.10, numpy, scipy, matplotlib | `pip install -e ".[dev]"` |
| Meshing | gmsh (`pip install -e ".[mesh]"`) | On Linux also `sudo apt install libglu1-mesa` |
| CFD | SU2 v8 with NEMO | Prebuilt binaries at su2code.github.io include `SU2_NONEQ`; Mutation++ needs a source build |
| Parallel runs | MPI | MS-MPI on Windows, OpenMPI on Linux/WSL |
| Viewing results | ParaView | `vol_solution.vtu` carries `Heat_Flux`, `Y_Plus` and `Mach`; read it from Python with meshio. The NEMO `surface.csv` holds conservative variables only |

SU2 runs on CPU. A 2D case runs on a laptop.

## Quick start
```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev,mesh]"
pytest -q
python scripts/run_trajectory.py --su2            # peak heating -> 4 cfgs in cfd/su2/
python scripts/plot_field.py
python scripts/make_mesh.py --section cross       # hull cross-section (validation slice)
python scripts/make_mesh.py --section side        # side view at alpha
python scripts/check_mesh.py cfd/su2/mesh_starship_2d_cross.su2
python scripts/analysis_runs.py                   # numbers and figures in ANALYSIS.md
python scripts/tps_analysis.py                    # tile + steel skin conduction, ANALYSIS_tps.md
```
Then, in `cfd/su2/`: run stage 1, then stage 2 (it restarts from stage 1).
```bash
mpirun -n 4 SU2_CFD starship_2d_cross_s1.cfg
mpirun -n 4 SU2_CFD starship_2d_cross_s2.cfg
```

## Default run

Assumed 120 t, L/D 0.25, α 65°, γ₀ −1.2°, no bank: peak swept-cylinder stagnation-line heating
≈ 0.23 MW/m² at ≈ 64 km, radiative-equilibrium tile surface ≈ 1,470 K. Deceleration peaks twice
(2.4 g, then 3.0 g) because constant L/D with no bank gives a phugoid; `--bank 60` removes it and
gives one peak of 4.3 g with 12 % more heating. See [ANALYSIS.md](ANALYSIS.md).

**Caveat:** vehicle parameters are assumptions; the surrogate field is not a flow solution; the SU2
configs were checked against SU2 source, not yet run.
