# Plan: tile and stainless hull, thermal and metallurgical

2026-12-21. One builder. Read `CLAUDE.md` first and follow it. Do not commit or push.

Rules:
- Do NOT touch: `STUDY.md`, `src/reentry/study.py`, `tests/test_study.py`, `study/`, existing
  modules' behaviour, `ANALYSIS.md`. You may add one line to `README.md` and one roadmap tick in
  `CLAUDE.md` (the coupled TPS item), nothing else in those files.
- Fabian's study unit S5 is an explicit FTCS solver for one slab with a fixed surface
  temperature. Do not write that. Use a different method here: implicit (backward Euler or
  Crank–Nicolson) finite volumes over several layers with a nonlinear radiating surface, solved
  by Newton or by lagging the radiation term with iteration. In the write-up say that S5 is
  Fabian's separate explicit solver and that the two can be checked against each other.
- Python: `/tmp/claude-0/s/528645389306/scratchpad/venv/bin/python` (install this repo editable
  into it first: `pip install -e /home/user/starship-reentry-sim`). `pytest -q` green, `ruff`
  clean on your files.
- Every constant sourced (author, year, DOI or handbook) and verified, or labelled assumed with a
  range. Never invent a source or number. Vehicle numbers are assumptions, as in the repo.
- Write-up rules: first person as Fabian ("Fabian Alvarez-Primo, 2026-12-21."), IMRaD headings,
  numbers not adjectives, no banned words, no em-dashes, no bold in body, Declarations section
  (Claude Code assistance). Every number from the script's JSON. Estimates, never "validated".
- Report back in under 300 words.

Files: `src/reentry/tps.py`, `scripts/tps_analysis.py`, `tests/test_tps.py`,
`out/` for run output, `docs/tps_results.json`, `docs/figures/tps_*.png`, `ANALYSIS_tps.md`.

1. Stack (outside to inside): silica tile, strain-isolation/felt or air gap, austenitic
   stainless skin, then a back boundary. Properties: tile k, ρ, c (temperature-dependent if a
   source gives it; otherwise constant, assumed ranges); felt/gap; 304L stainless k, ρ, c
   (handbook, temperature-dependent if sourced). Thicknesses are assumed ranges (tile a few cm,
   skin about 4 mm); say Starship's actual stack is not public.
2. Outer boundary: q_in(t) − ε σ T⁴, with q_in from `reentry.trajectory.simulate()` (stagnation-
   line swept-cylinder heating, the hottest windward line). Optionally apply a hot-wall
   correction factor (1 − h_w/h_0) with h_0 = V²/2 + c_p T∞ and h_w = c_p T_w; state the source
   and show both. Back boundary: two cases, adiabatic (empty main tank) and held near a cryogen
   temperature (header-tank region, ~90–112 K, assumed).
3. Outputs: surface temperature history (compare with the radiative-equilibrium value already in
   the repo, 1,474 K peak), tile bond-line and steel temperature histories, peak steel
   temperature and when it occurs (often after peak heating), sensitivity to tile thickness and
   bank angle (0° and 60°, using the existing `bank_deg`).
4. Metallurgy of the skin:
   - Time the steel spends in the sensitization range (commonly given as roughly 425–815 or
     425–850 °C for austenitic stainless; verify a source or label assumed).
   - Additivity (Scheil's rule) of time spent along a carbide-precipitation C-curve: implement
     the sum Σ Δt / t_c(T) with t_c(T) as a function the user supplies; include one assumed
     C-curve shape for 304 vs 304L (label it assumed and illustrative) and report the consumed
     fraction for each trajectory case.
   - Yield strength against temperature: if you can verify a handbook table for 304L, report
     the yield ratio at the peak steel temperature; otherwise skip and say so.
   - Cryogenic side: total thermal contraction of 304 stainless from 293 K to 90 K (NIST
     cryogenic data, verify) and the statement that FCC austenitic steels show no
     ductile-to-brittle transition (cite a source).
5. Tests: energy conservation of the implicit solver (no-flux slab keeps its heat), steady state
   of a two-layer wall against the series-resistance hand solution, convergence of the surface
   temperature to radiative equilibrium for a thin, insulated tile under constant flux, and
   the Scheil sum on a hand case.
6. `ANALYSIS_tps.md` with figures `docs/figures/tps_temperatures.png` and
   `docs/figures/tps_sensitivity.png`.
