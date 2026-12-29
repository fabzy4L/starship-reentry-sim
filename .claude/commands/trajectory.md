---
description: Run an entry trajectory and report peak heating, g-load and wall temperature
argument-hint: [gamma0_deg] [L/D] [alpha_deg]
---
Run `python scripts/run_trajectory.py --gamma0 ${1:--1.2} --ld ${2:-0.25} --alpha ${3:-65} --su2`.

Report peak heat flux (MW/m²), altitude and velocity at peak heating, peak g, and peak
radiative-equilibrium wall temperature in a short table. State that vehicle parameters are
assumptions. Compare the peak wall temperature with 1,590 ± 79 K, NASA TPSX's predicted
multiple-use limit for Shuttle LI-900 tile, and say that Starship's own limit is not public. Show `out/trajectory.png`.
