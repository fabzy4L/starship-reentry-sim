# starship-reentry-sim

Belly-first hypersonic reentry of a Starship-like lifting cylinder, from back-of-envelope
correlations up to a thermochemical non-equilibrium CFD case.

| Tier | Module | Output |
|---|---|---|
| Correlations | `reentry.correlations` | stagnation heating, standoff, shock jumps, wall T |
| Trajectory | `reentry.trajectory` | V–h path, q(t), g(t), peak-heating point |
| Surrogate field | `reentry.field` | analytic T field + O-grid overlay (`out/field.png`) |
| CFD setup | `reentry.mesh`, `reentry.su2_case` | gmsh hybrid BL mesh + SU2 NEMO config |

## Quick start
```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev,mesh]"
pytest -q
python scripts/run_trajectory.py --su2
python scripts/plot_field.py
python scripts/make_mesh.py
```
SU2 (with NEMO) is installed separately: <https://su2code.github.io>. Open the folder in
Claude Code; `CLAUDE.md` and the `/trajectory`, `/cfd-case`, `/validate` commands load
automatically.

Default run (assumed 120 t, L/D 0.25, γ₀ = −1.2°): peak stagnation-line heating ≈ 0.23 MW/m²
at ≈ 64 km, radiative-equilibrium tile surface ≈ 1,470 K, peak ≈ 3 g.

**Caveat:** vehicle parameters are assumptions; the surrogate field is not a flow solution.
