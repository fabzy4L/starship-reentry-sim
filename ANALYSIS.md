# Belly-first entry of a Starship-like vehicle: correlation checks and CFD case preparation

Fabian Alvarez-Primo, 2026-12-21, CFD results added 2026-12-28. The correlation and trajectory
numbers come from `scripts/analysis_runs.py` (results in
[docs/analysis_results.json](docs/analysis_results.json)), the mesh numbers from the mesh scripts, and
the CFD numbers from SU2 output read with `scripts/postprocess.py`. Vehicle parameters are assumptions, not SpaceX data.

## Introduction

The question is how hot the windward tiles get on a belly-first entry, and whether a 2D CFD case can
be set up that checks the engineering correlations before anyone trusts it. The repo has three tiers:
correlations (Sutton–Graves, Billig, swept-cylinder heating, radiative equilibrium), a planar 3-DOF
trajectory with an analytic surrogate field, and an SU2 NEMO case (5-species air, two-temperature).
This pass reviewed each tier, checked the CFD inputs against the SU2 source, and fixed what did not
hold up. On 2026-12-28 the cross-section case was run in SU2, first order; those results are below and
are not grid-converged. The side view has not been run.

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

Mesh: two gmsh slices, the side view (stadium, 50 m × 9 m, at α) and the hull cross-section (a 4.5 m
circle in the crossflow). The side view is a structured quad boundary layer (growth 1.15, 0.4 m thick)
with triangles out to a farfield box. The cross-section was rebuilt on 2026-12-28 with graded quads
from the wall to 5 m off it, growth at most 1.2, and at least 30 cells between the wall and twice the
expected standoff. `check_mesh.py` tests this at four angles from the stagnation point to 90°. Wall cell Reynolds number estimated as
Re_cell = ρ_w a_w Δy / μ_w, with Newtonian wall pressure ρ∞V_n², wall at 1,500 K and Sutherland
viscosity. The first-cell height was measured from each mesh, not taken from the input.

SU2 inputs: option names, accepted values and species order were checked against SU2 `master`
source on 2026-12-21 (`config_template.cfg`, `option_structure.hpp`, `CDriver.cpp`,
`CSU2TCLib.cpp`, `CNEMOCompOutput.cpp`) and the NEMO test case `viscwedge_mpp`, and on 2026-12-28 by
running SU2 v8.6.0.

SU2 runs: cross-section at Mach 20.1, 237 K, 13.5 Pa, isothermal 1,500 K wall, non-catalytic. Stage 1
starts from a rough shock layer written by `init_shock_layer.py`, because a run started from freestream
leaves the shock on the wall. Standoff is where the temperature on the stagnation ray passes half its
rise.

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

### CFD on the cross-section, first order (2026-12-28 and 29)

| Grid | Cells | Iterations at CFL 20 | Standoff | Stagnation q_w | State |
|---|---|---|---|---|---|
| Coarse | 15,762 | 30,000 | 0.814 m | 0.1555 MW/m² | wall heat still rising 1.1 % per 5,000 iterations |
| Medium | 43,141 | 20,000 | 0.758 m | 0.1580 MW/m² | wall heat still rising 1.0 % per 5,000 iterations |
| Fine | 134,506 | 10,000 | 0.715 m | 0.1540 MW/m² | stopped here, wall heat rising 0.35 % per 1,000 iterations |
| Target | | | 0.88–1.23 m | 0.196 MW/m² | |

The grids have not converged. Standoff falls with each refinement, away from the Billig band: 7.5 %,
14 % and 19 % below its lower end. Part of that is how far the shock is smeared. Measured at half the
wall pressure instead of half the temperature rise, the standoff is 0.743, 0.716 and 0.698 m, so the two
measures are 0.071 m apart on the coarse grid and 0.017 m on the fine one. The coarse 0.814 m should not
be quoted on its own. More iterations did not move the standoff: the medium grid gave 0.758 m at 13,384 and
at 20,000 iterations, the fine grid 0.716 m at 2,502 and 0.715 m at 10,000. The change from one grid to the
next shrinks only from 0.056 to 0.043 m, too slowly to extrapolate to a grid-independent value.

Stagnation q_w is 19–21 % below the correlation on all three grids and moves by 2.6 % between them, with no
steady trend. The wall heat was still rising when each run ended, so these values are probably a little low.

| Angle from stagnation | 0° | 15° | 30° | 45° | 60° | 75° | 90° |
|---|---|---|---|---|---|---|---|
| Coarse q_w (MW/m²) | 0.1555 | 0.1437 | 0.1109 | 0.0712 | 0.0377 | 0.0190 | 0.0090 |
| Medium q_w (MW/m²) | 0.1580 | 0.1450 | 0.1119 | 0.0717 | 0.0384 | 0.0188 | 0.0085 |
| Fine q_w (MW/m²) | 0.1540 | 0.1401 | 0.1066 | 0.0694 | 0.0372 | 0.0183 | 0.0075 |

Earlier output showed a second heating peak near 75–78°, up to 0.14 MW/m² and higher than the
stagnation value. It was left over from start-up. Two coarse runs from the same starting field, one with
the refined band ending 2.5 m off the wall and one with it ending at 5 m, both started with 0.130 MW/m²
near 78° and both fell to about 0.016. At 78° the shock stands 2.7 m off the wall, outside the shorter band,
and the peak still went away there, so the band edge was not the cause.

Second order (stage 2) ran on the coarse grid only. After 18,000 iterations at CFL 0.5 the density
residual was still near −2.5 and q_w was not symmetric about the stagnation point, so no stage 2 number
is reported.

### Problems found and what changed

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
   and a wake with hard edges ([before](docs/figures/surrogate_field_a65_before.png),
   [after](docs/figures/surrogate_field_a65.png)). Profiles now scale on the temperature rise above
   freestream, and the wake fades sideways.
7. The farfield box was ±45 m tall around a body that reaches ±23 m, so the bow shock would leave
   through the top and bottom. Now ±110 m for the side view.
8. gmsh's rounded rectangle left 9 mm straight edges at the cap joins. The stadium is now built
   exactly from a rectangle and two disks; wall edges are 0.147–0.150 m everywhere.

Side-view mesh after the changes: 66,255 nodes, 5.0 MB. Cross-section mesh since 2026-12-28: 14,875,
41,107 and 129,659 nodes at scales 2, 1 and 0.5.

## Discussion

The correlation tier and trajectory hold up: the constants match their sources, and the 0.23 MW/m²
and 1,470 K numbers reproduce. The weak points were all in the step from correlations to CFD: a
geometry that could not answer the validation question, a config that SU2 would reject, and a wall
spacing too coarse for heat flux. Each of those would have cost a CFD run or produced a mismatch that
looked like physics.

The CFD standoff and q_w both come in low. The saved fields were checked for the likely reasons on
2026-12-29, without a new run.

For the standoff, the target is the first suspect. The solution conserves what it should: the mass
flowing through the shock layer matches the mass entering it to 3.1, 1.5 and 0.75 % at 15° on the coarse,
medium and fine grids, halving with each refinement, and total enthalpy is constant through the layer. The
standoff also agrees with the solution's own gas density. Hornung's cylinder fit, Δ/R = 2.14 ε(1 + ε/2)
[1], where ε is the freestream density over the average density along the stagnation line, lands within 5 %
of the fine-grid shock position at half density rise (0.688 m). His earlier linear fit, 2.32 ε, lands within
1 %. At γ = 1.4 both fits reproduce Billig's perfect-gas constant of 0.386. This shows the standoff is
consistent with the density, not that the density is right.

The 30–50 % thinning rule has support, and the fine grid is outside it. The cylinder tested in the HEG
shock tunnel (45 mm radius, air) had measured standoffs of 10.3 mm at 5,956 m/s and 11.9 mm at 4,776 m/s
[2], which is 44 % and 35 % below Billig. Hornung's calculations for cylinders in dissociating nitrogen at
5.6 and 6.9 km/s [5] fall steadily as the reactions get faster relative to the flow, from 1.15 with no
reaction to about 0.58 at equilibrium, in units of Δ/2R times the density ratio across the shock itself.
That is a limit of about 50 %. The fine grid here is 59 % below Billig. The hull is much closer to
equilibrium than HEG, with 13 times the density times radius, which moves it in the right direction, but
nitrogen that arrives partly dissociated is not cold air, so this does not show that 59 % is right. The
equilibrium-air calculation below would test it independently of SU2.

For q_w, the 0.196 MW/m² target reproduces from the original Sutton–Graves form [3], which gives 0.198 for a
cold wall. That correlation assumes a fully catalytic wall and a wall enthalpy much smaller than the
stream's [4]. At the 1500 K wall used here it gives 0.18, so the fine grid is about 15 % low rather than
21 %. The non-catalytic wall could account for a gap of that size. In the faster HEG case one group ran the
same code with both walls: the non-catalytic heating was 5.97 MW/m² and the fully catalytic one about 7.3,
23 % more, against 7.4 measured [6]. In the slower case the difference was about 13 %. Other groups' results
for non-catalytic walls reach 7.0 [6] and 7.24 (SU2-NEMO) [2], so the spread between codes is as large as the
wall effect. The first-order scheme and the unfinished rise in wall heat remain candidates too, and nothing
here separates the three. The targets are left as they were. The wall setting is also a materials question:
silica tile is close to non-catalytic, and whether hot oxidized steel is has not been settled, which [ANALYSIS_tps.md](ANALYSIS_tps.md) takes up
for a lost tile.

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
- The CFD results are first order, on a non-catalytic wall, and not grid-converged. Wall
  heat was still rising slowly on all three grids when the runs ended.
- 2D only. No flaps, no nose ogive, no 3D crossflow.

## Next steps

1. Run the HEG cylinder (`reentry.heg`, set up but not run) through the same setup. Measured there:
   10.3 mm standoff and 7.4–7.6 MW/m². Published non-catalytic runs give 6.0–7.2 MW/m², so a result well
   below 6 would point at this setup.
2. Get stage 2 to converge on the cross-section case, starting with the coarse grid, and settle how
   much of the q_w gap comes from the non-catalytic wall.
3. Equilibrium air from partition functions: post-shock T, composition and density ratio at the
   peak-heating point.
4. 3D periodic slab of the swept cylinder to close the 14 % spanwise gap.

## Declarations

Code review, the fixes and this write-up were done with Claude Code (Anthropic) as an assistant.
The correlation and trajectory numbers can be regenerated with `python scripts/analysis_runs.py`; the
CFD numbers need the SU2 runs described above.

## References

1. Hornung, H. G. (2019), Hypersonic flow over a wedge in the detached shock range, arXiv:1906.06604. The
   linear fit is from reference 5.
2. Dhib, R. et al. (2026), arXiv:2611.19410, Tables 2 and 3 and section 8.1. Measurements from Karl et al.
   (2003), SU2-NEMO values from Maier et al. (2021), Aerospace 8(7), 193, both as quoted there.
3. Sutton, K. and Graves, R. A. (1971), NASA TR R-376, K = 0.1113 for air (Table II).
4. NASA TFAWS 2012 aerothermodynamics course, stagnation-point heating, slides 17 and 18.
5. Hornung, H. G. (1972), J. Fluid Mech. 53, 149–176, Figs. 10 and 11 and Table 3. Values read from the
   figure.
6. Knight, D. et al. (2012), Prog. Aerosp. Sci. 48–49, 8–26, Tables 2 and 5 and Figs. 13 and 16. The
   catalytic values are read from the figures.
