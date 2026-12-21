---
description: Run an entry trajectory and report peak heating, g-load and wall temperature
argument-hint: [gamma0_deg] [L/D] [alpha_deg]
---
Run `python scripts/run_trajectory.py --gamma0 ${1:--1.2} --ld ${2:-0.25} --alpha ${3:-65} --su2`.

Report peak heat flux (MW/m²), altitude and velocity at peak heating, peak g, and peak
radiative-equilibrium wall temperature in a short table. State that vehicle parameters are
assumptions. If peak wall temperature exceeds ~1,650 K, say the silica tiles would be
over their reuse limit at that point. Show `out/trajectory.png`.
