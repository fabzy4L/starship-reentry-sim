# starship-reentry-sim

Belly-first hypersonic reentry of a Starship-like lifting cylinder, from back-of-envelope
correlations up to a thermochemical non-equilibrium CFD case. Write-ups: [ANALYSIS.md](ANALYSIS.md)
(trajectory, correlations, CFD) and [ANALYSIS_tps.md](ANALYSIS_tps.md) (tile and stainless skin).

**Status, 2026-12-29:** the correlations and trajectory reproduce from scripts. The hull CFD is first order and
not grid-converged. The same setup has been compared with one shock-tunnel experiment: standoff and pressure
within 5 %, heat flux 17 % low. It is work in progress, not a result to use.

| Tier | Module | Output |
|---|---|---|
| Correlations | `reentry.correlations` | stagnation heating, standoff, shock jumps, wall T, wall cell Re |
| Trajectory | `reentry.trajectory` | V–h path, q(t), g(t), peak-heating point |
| Surrogate field | `reentry.field` | analytic T field + O-grid overlay (`out/field.png`) |
| CFD setup | `reentry.mesh`, `reentry.su2_case` | gmsh meshes (cross-section: quads through the shock layer; side view: hybrid boundary layer) + SU2 NEMO configs (two slices, two stages) |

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
| Viewing results | ParaView | `vol_solution.vtu` carries `Heat_Flux` and `Mach`; `scripts/postprocess.py` reads it. `Y_Plus` is in the file too, but NEMO writes it as all zeros, so the script computes y+ itself. The NEMO `surface.csv` holds conservative variables only |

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
python scripts/init_shock_layer.py cfd/su2/mesh_starship_2d_cross.su2 cfd/su2/starship_2d_cross_s1.cfg --standoff 1.2 --out cfd/su2/init_cross.csv
python scripts/analysis_runs.py                   # trajectory and correlation numbers in ANALYSIS.md
python scripts/sensitivity.py                     # what the assumed inputs do to the results
python scripts/tps_analysis.py                    # tile + steel skin conduction, ANALYSIS_tps.md
python scripts/entry_environment.py               # surface pressure and heating against time, for coupon tests
```
`init_shock_layer.py` writes the rough shock layer the cross-section case starts from. From a uniform
freestream the shock stays stuck to the wall, so stage 1 needs that file. Then, in `cfd/su2/`: run
stage 1, then stage 2 (it restarts from stage 1).
```bash
mpirun -n 4 SU2_CFD starship_2d_cross_s1.cfg
mpirun -n 4 SU2_CFD starship_2d_cross_s2.cfg
```
`python scripts/cfd_results.py coarse=DIR medium=DIR fine=DIR` turns finished runs into the CFD table, the
conservation checks and the figure in ANALYSIS.md.

## Default run

Assumed 120 t, L/D 0.25, α 65°, γ₀ −1.2°, no bank: peak swept-cylinder stagnation-line heating
≈ 0.23 MW/m² at ≈ 64 km, radiative-equilibrium tile surface ≈ 1,470 K. Deceleration peaks twice
(2.4 g, then 3.0 g) because constant L/D with no bank gives a phugoid; `--bank 60` removes it and
gives one peak of 4.3 g with 12 % more heating. See [ANALYSIS.md](ANALYSIS.md).

**Wind-tunnel check:** the same setup on a 45 mm cylinder tested in the HEG shock tunnel, where
standoff and heat flux were measured. Conditions and sources are in `reentry.heg`; results are in
[ANALYSIS.md](ANALYSIS.md).

```bash
python scripts/make_heg_case.py --mesh --scale 1       # cfgs and grid in cfd/su2/heg/
python scripts/check_mesh.py cfd/su2/heg/mesh_heg.su2 --case heg
python scripts/init_shock_layer.py cfd/su2/heg/mesh_heg.su2 cfd/su2/heg/heg_s1.cfg --standoff 0.012 --out cfd/su2/heg/init_heg.csv
python scripts/cfd_results.py --case heg coarse=DIR medium=DIR   # after runs: table, checks, figure
```

**Caveat:** vehicle parameters are assumptions; the surrogate field is not a flow solution; SU2
stage 1 has been run on the cross-section only (v8.6.0), its results are not grid-converged, and
stage 2 has not yet given a usable solution. The side view has not been run.

## Licence

[MIT](LICENSE).
