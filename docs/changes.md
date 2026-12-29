# Problems found and what changed

From the first review of this repo (2026-12-21) and the CFD work of 2026-12-28. Moved out of
[ANALYSIS.md](../ANALYSIS.md) on 2026-12-29, wording unchanged except for link paths.

1. The planned validation compared two different bodies. The CFD mesh was the side view, run 2D
   planar, which the solver treats as an infinitely wide slab with a flat windward face. The
   swept-cylinder correlation describes the 4.5 m circular cross-section. I added a cross-section
   mesh and case. A 2D cross-section run carries only the crossflow V sin α, so its total enthalpy is
   lower than flight, and its stagnation-line q_w should be compared with 0.196 MW/m², not 0.227. The
   remaining 14 % is the spanwise flow, which needs a 3D periodic slab of the swept cylinder.
2. The SU2 case would not have started. `CONV_NUM_METHOD_FLOW= AUSMPWPLUS` is not an accepted value
   in current SU2. The NEMO solver takes ROE, AUSM, AUSMPLUSUP2, AUSMPLUSM and MSW. It was
   set to AUSMPLUSM, then to AUSM on 2026-12-28: from the same start AUSMPLUSM gave unphysical points
   from the second iteration and AUSM gave none.
   Gas model, species order (N2, O2, NO, N, O) and output field names were correct.
3. The case was set to run explicit at CFL 0.3 for 20,000 iterations, second order from the first
   step. Now two stages, both implicit at fixed CFL: first order from a rough shock layer to
   place the shock, then a restart with MUSCL for the heat flux. Adaptive CFL was tried and diverged.
4. The first cell was too tall. 1e-5 m gives Re_cell ≈ 2.6 against a gate of ≲ 1. Now 3e-6 m
   (0.79), confirmed by measuring the generated meshes.
5. The surrogate standoff (1.6 m) sat only 9 % below perfect-gas Billig while its comment said
   real-gas thinned. It is now computed from Billig with 30 % thinning, 1.23 m. This changes the
   surrogate picture, not any correlation.
6. The surrogate field had gas colder than freestream in a stripe above and below the end caps,
   and a wake with hard edges ([before](figures/surrogate_field_a65_before.png),
   [after](figures/surrogate_field_a65.png)). Profiles now scale on the temperature rise above
   freestream, and the wake fades sideways.
7. The farfield box was ±45 m tall around a body that reaches ±23 m, so the bow shock would leave
   through the top and bottom. Now ±110 m for the side view.
8. gmsh's rounded rectangle left 9 mm straight edges at the cap joins. The stadium is now built
   exactly from a rectangle and two disks; wall edges are 0.147–0.150 m everywhere.

Side-view mesh after the changes: 66,255 nodes, 5.0 MB. Cross-section mesh since 2026-12-28: 14,875,
41,107 and 129,659 nodes at scales 2, 1 and 0.5.

## 2026-12-29 review

9. The CFD numbers had no data behind them in the repo. `scripts/cfd_results.py` now writes
   `docs/cfd_results.json` and the figure from the SU2 output, and records file hashes.
10. Assumed ranges were stated but never run. `scripts/sensitivity.py` runs them.
11. The wall-temperature comparison used 1,650 K as the tile reuse limit, with no source. NASA's TPSX
    database gives 1,590 ± 79 K for Shuttle LI-900 tile.
12. `tps.PROPERTY_STATUS` gave the tile conductivity as 0.04 W/(m K) at 300 K; the formula gives 0.032. The
    model used the formula, so no result changes.
13. Fine-grid q_w at 30°, 45° and 60° was read at the nearest node, up to half a node spacing (0.5°) off. It is now interpolated,
    which moves those values by up to 2 %.
