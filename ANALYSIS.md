# Belly-first entry of a Starship-like vehicle: correlation checks and CFD case preparation

Fabian Alvarez-Primo, 2026-12-21. Every number here comes from `scripts/analysis_runs.py`
(results in [docs/analysis_results.json](docs/analysis_results.json)) and the mesh scripts. Vehicle
parameters are assumptions, not SpaceX data.

## Introduction

The question is how hot the windward tiles get on a belly-first entry, and whether a 2D CFD case can
be set up that checks the engineering correlations before anyone trusts it. The repo has three tiers:
correlations (Sutton–Graves, Billig, swept-cylinder heating, radiative equilibrium), a planar 3-DOF
trajectory with an analytic surrogate field, and an SU2 NEMO case (5-species air, two-temperature).
This pass reviewed each tier, checked the CFD inputs against the SU2 source, and fixed what did not
hold up. No CFD solution has been run yet.

## Methods

Trajectory: planar 3-DOF over a spherical, non-rotating Earth, U.S. Standard Atmosphere 1976.
Assumed vehicle: 120 t, C_D 1.3, reference area 400 m², L/D 0.25, angle of attack 65°, tile
emissivity 0.85. Entry at 120 km, 7.6 km/s, flight-path angle −1.2°. Bank angle held constant at
0°, 30° and 60°.

Heating: Sutton–Graves stagnation-point flux on a 4.5 m sphere, scaled by 1/√2 to an infinite
cylinder, then by cos^1.5 Λ for sweep (Λ = 90° − α = 25°). Wall temperature from radiative
equilibrium with no conduction into the TPS, which reads high.

Shock standoff: Billig (1967) for a cylinder at the crossflow Mach number, M sin α, with a 30–50 %
real-gas thinning band.

Mesh: gmsh hybrid mesh, structured quad boundary layer (growth 1.15, 0.4 m thick) and triangles
out to a farfield box. Two slices: the side view (stadium, 50 m × 9 m, at α) and the hull
cross-section (a 4.5 m circle in the crossflow). Wall cell Reynolds number estimated as
Re_cell = ρ_w a_w Δy / μ_w, with Newtonian wall pressure ρ∞V_n², wall at 1,500 K and Sutherland
viscosity. The first-cell height was measured from each mesh, not taken from the input.

SU2 inputs: option names, accepted values and species order were checked against SU2 `master`
source on 2026-12-21 (`config_template.cfg`, `option_structure.hpp`, `CDriver.cpp`,
`CSU2TCLib.cpp`, `CNEMOCompOutput.cpp`) and the NEMO test case `viscwedge_mpp`. SU2 itself was not
run.

## Results

### Trajectory

| Bank | Peak q (MW/m²) | Altitude at peak q | V at peak q | Wall T at peak | Peak g | Altitude at peak g |
|---|---|---|---|---|---|---|
| 0° | 0.227 | 63.5 km | 6.86 km/s | 1,474 K | 3.0 | 43.3 km |
| 30° | 0.234 | 62.7 km | 6.80 km/s | 1,485 K | 3.1 | 41.8 km |
| 60° | 0.255 | 60.1 km | 6.63 km/s | 1,517 K | 4.3 | 52.4 km |

At 0° bank the lift pulls the vehicle back up after the first dive. Altitude holds near 60 km and the
deceleration has two peaks, 2.4 g at about 290 s and 3.0 g at about 490 s
([figure](docs/figures/trajectory_bank_sweep.png)). The 3.0 g figure in the original README is the
second of these, so it depends on flying with no bank. At 60° bank the phugoid is gone, and peak
heating rises 12 % and peak g to 4.3. In all three cases the radiative-equilibrium wall stays under
about 1,650 K, the silica-tile reuse limit this repo uses (`/trajectory` command); the real limit for these tiles should be checked against a source before relying on it.

### Tier cross-checks at the peak-heating point (63.5 km, M 22.2, crossflow M 20.1)

| Quantity | Value |
|---|---|
| Swept-cylinder stagnation-line q (what the trajectory reports) | 0.227 MW/m² |
| Unswept cylinder at full V | 0.264 MW/m² |
| Unswept cylinder at crossflow V sin α (what a 2D cross-section run sees) | 0.196 MW/m² |
| Billig standoff, perfect gas | 1.76 m |
| Billig with 30–50 % real-gas thinning | 0.88–1.23 m |
| Surrogate standoff, before / after | 1.60 m / 1.23 m |
| Perfect-gas post-shock T at crossflow M | 18,900 K |
| Surrogate peak gas T (set by hand) | 6,700 K |
| Re_cell at Δy = 1e-5 m / 3e-6 m | 2.6 / 0.79 |
| Δy for Re_cell = 1 | 3.8e-6 m |

### Problems found and what changed

1. The planned validation compared two different bodies. The CFD mesh was the side view, run 2D
   planar, which the solver treats as an infinitely wide slab with a flat windward face. The
   swept-cylinder correlation describes the 4.5 m circular cross-section. I added a cross-section
   mesh and case. A 2D cross-section run carries only the crossflow V sin α, so its total enthalpy is
   lower than flight, and its stagnation-line q_w should be compared with 0.196 MW/m², not 0.227. The
   remaining 14 % is the spanwise flow, which needs a 3D periodic slab of the swept cylinder.
2. The SU2 case would not have started. `CONV_NUM_METHOD_FLOW= AUSMPWPLUS` is not an accepted value
   in current SU2. The NEMO solver takes ROE, AUSM, AUSMPLUSUP2, AUSMPLUSM and MSW. Now AUSMPLUSM,
   an AUSM variant aimed at hypersonic flows, with AUSM as the fallback the NEMO test cases use.
   Gas model, species order (N2, O2, NO, N, O) and output field names were correct.
3. The case was set to run explicit at CFL 0.3 for 20,000 iterations, second order from the first
   step. Now two stages, both implicit with adaptive CFL: first order from freestream to place the
   shock, then a restart with MUSCL for the heat flux.
4. The first cell was too tall. 1e-5 m gives Re_cell ≈ 2.6 against a gate of ≲ 1. Now 3e-6 m
   (0.79), confirmed by measuring the generated meshes.
5. The surrogate standoff (1.6 m) sat only 9 % below perfect-gas Billig while its comment said
   real-gas thinned. It is now computed from Billig with 30 % thinning, 1.23 m. This changes the
   surrogate picture, not any correlation.
6. The surrogate field had gas colder than freestream in a stripe above and below the end caps,
   and a wake with hard edges ([before](docs/figures/surrogate_field_a65_before.png),
   [after](docs/figures/surrogate_field_a65.png)). Profiles now scale on the temperature rise above
   freestream, and the wake fades sideways.
7. The farfield box was ±45 m tall around a body that reaches ±23 m, so the bow shock would leave
   through the top and bottom. Now ±110 m for the side view.
8. gmsh's rounded rectangle left 9 mm straight edges at the cap joins. The stadium is now built
   exactly from a rectangle and two disks; wall edges are 0.147–0.150 m everywhere.

Side-view mesh after the changes: 66,255 nodes, 5.0 MB. Cross-section mesh: 18,003 nodes, 1.0 MB.
Tests: 15 pass.

## Discussion

The correlation tier and trajectory hold up: the constants match their sources, and the 0.23 MW/m²
and 1,470 K numbers reproduce. The weak points were all in the step from correlations to CFD: a
geometry that could not answer the validation question, a config that SU2 would reject, and a wall
spacing too coarse for heat flux. Each of those would have cost a CFD run or produced a mismatch that
looked like physics.

The largest open number is the post-shock temperature. Perfect gas gives 18,900 K at the crossflow
Mach number; the surrogate uses 6,700 K, set by hand as an equilibrium-air estimate. The difference
is energy taken up by dissociation and vibration. It can be computed from statistical thermodynamics:
partition functions for N2, O2, NO, N and O give the equilibrium composition, and with the
Rankine–Hugoniot relations give the equilibrium shock state. That calculation would also give the
density ratio that sets the real-gas standoff, replacing the 30–50 % rule of thumb.

## Limitations

- Vehicle mass, drag coefficient, reference area and L/D are assumptions.
- Constant bank only. Real entries modulate bank to manage heating and range.
- Stagnation-line heating only, laminar, cold-wall correlation, no catalytic-wall or radiative
  heating terms. Radiative-equilibrium wall temperature ignores conduction into the TPS.
- The surrogate field is a picture built from correlations, not a flow solution.
- SU2 option names were checked against source, not against an installed `SU2_CFD`. The first run
  is the real check.
- 2D only. No flaps, no nose ogive, no 3D crossflow.

## Next steps

1. Run the cross-section case in SU2 (stage 1, then 2) and compare standoff with 0.88–1.23 m and
   stagnation-line q_w with 0.196 MW/m². Three grid levels (`make_mesh.py --scale 2, 1, 0.5`).
2. Equilibrium air from partition functions: post-shock T, composition and density ratio at the
   peak-heating point.
3. 3D periodic slab of the swept cylinder to close the 14 % spanwise gap.
4. `postprocess.py` for the SU2 PARAVIEW file (`vol_solution.vtu`), which is where
   `Heat_Flux` lands; the NEMO `surface.csv` holds conservative variables only.

## Declarations

Code review, the fixes and this write-up were done with Claude Code (Anthropic) as an assistant.
All numbers were produced by the scripts in this repository and can be regenerated with
`python scripts/analysis_runs.py`.
