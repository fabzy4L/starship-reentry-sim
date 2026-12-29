# Belly-first entry of a Starship-like vehicle: correlation checks and CFD case preparation

Fabian Alvarez-Primo, 2026-12-21, CFD results added 2026-12-28, revised 2026-12-29. Vehicle parameters are
assumptions, not SpaceX data. Where the numbers come from:

| Numbers | Script | Data |
|---|---|---|
| Trajectory, correlations | `scripts/analysis_runs.py` | [analysis_results.json](docs/analysis_results.json) |
| Sensitivity to assumed inputs | `scripts/sensitivity.py` | [sensitivity_results.json](docs/sensitivity_results.json) |
| CFD, hull | `scripts/cfd_results.py`, from SU2 output | [cfd_results.json](docs/cfd_results.json) |
| CFD, shock-tunnel cylinder | `scripts/cfd_results.py --case heg` | [heg_results.json](docs/heg_results.json) |

`tests/test_documents.py` checks the tables below against those files.

## Abstract

A Starship-like vehicle entering belly first is estimated with a planar trajectory and engineering
correlations, and its hull cross-section is computed with SU2 NEMO (5-species air, two temperatures). With
assumed vehicle data the peak stagnation-line heating is 0.227 MW/m² and the radiative-equilibrium tile
temperature 1,474 K; varying each assumption alone gives 0.186 to 0.262 MW/m² and 1,401 to 1,527 K. The CFD
is first order and not grid-converged. On the finest of three grids the shock stands 0.715 m off the wall
against a 0.88–1.23 m estimate, and the heating is 0.154 MW/m² against 0.196 from the correlation, or 0.183
when the correlation is corrected for the 1,500 K wall. The solution conserves mass and enthalpy, and its
standoff agrees with a published fit when given the computed density, so the standoff estimate is as much in
question as the solution. The heating gap is not explained. The same setup was run on a 45 mm cylinder
measured in the HEG shock tunnel. On the medium grid it gives a standoff of 9.8 mm against 10.3 measured, and
6.2 MW/m² against 7.4 to 7.6, inside the 6.0 to 7.2 range of published solutions with the same kind of wall.

## Introduction

The question is how hot the windward tiles get on a belly-first entry, and whether a 2D CFD case can
be set up that checks the engineering correlations before anyone trusts it. The repo has three tiers:
correlations (Sutton–Graves, Billig, swept-cylinder heating, radiative equilibrium), a planar 3-DOF
trajectory with an analytic surrogate field, and an SU2 NEMO case (5-species air, two-temperature).
The cross-section case has been run in SU2, first order. The side view has not been run. What was found
wrong along the way and changed is in [docs/changes.md](docs/changes.md).

## Methods

Trajectory: planar 3-DOF over a spherical, non-rotating Earth, U.S. Standard Atmosphere 1976.
Assumed vehicle: 120 t, C_D 1.3, reference area 400 m², L/D 0.25, angle of attack 65°, tile
emissivity 0.85. Entry at 120 km, 7.6 km/s, flight-path angle −1.2°. Bank angle held constant at
0°, 30° and 60°.

Heating: Sutton–Graves stagnation-point flux on a 4.5 m sphere, scaled by 1/√2 to an infinite
cylinder, then by cos^1.5 Λ for sweep (Λ = 90° − α = 25°). Wall temperature from radiative
equilibrium with no conduction into the TPS, which reads high.

Shock standoff: Billig (1967) [8] for a cylinder at the crossflow Mach number, M sin α, with a 30–50 %
real-gas thinning band.

Mesh: two gmsh slices, the side view (stadium, 50 m × 9 m, at α) and the hull cross-section (a 4.5 m
circle in the crossflow). The side view is a structured quad boundary layer (growth 1.15, 0.4 m thick)
with triangles out to a farfield box. The cross-section was rebuilt on 2026-12-28 with graded quads
from the wall to 5 m off it, growth at most 1.2, and at least 30 cells between the wall and twice the
expected standoff. `check_mesh.py` tests this at four angles from the stagnation point to 90°.
Wall cell Reynolds number is estimated as Re_cell = ρ_w a_w Δy / μ_w, with Newtonian wall pressure ρ∞V_n², wall at 1,500 K and Sutherland
viscosity. The first-cell height was measured from each mesh, not taken from the input.

SU2 inputs: option names, accepted values and species order were checked against SU2 `master`
source on 2026-12-21 (`config_template.cfg`, `option_structure.hpp`, `CDriver.cpp`,
`CSU2TCLib.cpp`, `CNEMOCompOutput.cpp`) and the NEMO test case `viscwedge_mpp`, and on 2026-12-28 by
running SU2 v8.6.0.

SU2 runs: cross-section at Mach 20.1, 237 K, 13.5 Pa, isothermal 1,500 K wall, non-catalytic, first order
with the AUSM flux. The first coarse run started from a rough shock layer written by `init_shock_layer.py`,
because a run started from freestream leaves the shock on the wall. The coarse run reported here continued
from a field of that kind at CFL 20. The medium and fine runs started from the settled coarse field,
interpolated, with 1,000 iterations at CFL 0.5 and 1,000 at 5 before CFL 20, so the three are not
independent starts. Two coarse runs seeded at 0.6 m and 1.8 m both reached 0.814 m. Settings that failed are in
[docs/su2_run_log.md](docs/su2_run_log.md).

Standoff is where the temperature on the stagnation ray passes half its rise, unless stated. Mass
conservation is checked on rays: the flow crossing a ray from the wall to a point outside the shock is
compared with what the freestream carries below that point.

Shock-tunnel check: the HEG cylinder, condition I (45 mm radius, 5,956 m/s, partly dissociated air, 300 K
wall), with the hull's numerics and its grid recipe scaled by 1/100 (`reentry.heg`). The first cell is
0.066 µm, for the same wall cell Reynolds number as the hull. The coarse grid was seeded with the shock at 12 mm
and at 7 mm; the medium grid started from the coarse result. Each run went through CFL 0.5, 2 and 5 before 20.
Second order was then tried from the settled first-order fields.

Sensitivity: each assumed input is moved alone to the ends of an assumed range. This shows which input
matters. It is not an uncertainty estimate, because the inputs are not independent.

## Results

### Trajectory

| Bank | Peak q (MW/m²) | Altitude at peak q | V at peak q | Wall T at peak | Peak g | Altitude at peak g |
|---|---|---|---|---|---|---|
| 0° | 0.227 | 63.5 km | 6.86 km/s | 1,474 K | 3.0 | 43.3 km |
| 30° | 0.234 | 62.7 km | 6.80 km/s | 1,485 K | 3.1 | 41.8 km |
| 60° | 0.255 | 60.1 km | 6.63 km/s | 1,517 K | 4.3 | 52.4 km |

At 0° bank the lift pulls the vehicle back up after the first dive. Altitude holds near 60 km and the
deceleration has two peaks, 2.4 g at about 290 s and 3.0 g at about 490 s
([figure](docs/figures/trajectory_bank_sweep.png)). At 60° bank the phugoid is gone, and peak heating rises 12 % and
peak g to 4.3. For comparison, NASA's TPSX database predicts a multiple-use limit of 1,590 ± 79 K for Shuttle
LI-900 tile [7]. The 0° and 30° cases are below that range and the 60° case is inside it. What Starship's
tiles can take is not public.

Sensitivity of the 0° case, one input at a time:

| Input | Range (assumed) | Peak q (MW/m²) | Wall T at peak (K) |
|---|---|---|---|
| Entry speed | 7.4 to 7.8 km/s | 0.246 to 0.186 | 1,503 to 1,401 |
| Mass | 100 to 160 t | 0.208 to 0.262 | 1,441 to 1,527 |
| L/D | 0.15 to 0.35 | 0.249 to 0.209 | 1,508 to 1,443 |
| C_D | 1.1 to 1.5 | 0.247 to 0.212 | 1,504 to 1,448 |
| Reference area | 350 to 450 m² | 0.243 to 0.215 | 1,498 to 1,453 |
| Entry angle | −1.6° to −1.0° | 0.242 to 0.221 | 1,497 to 1,463 |
| Sweep exponent | 1.1 to 1.5 | 0.236 to 0.227 | 1,488 to 1,474 |
| Emissivity | 0.80 to 0.90 | 0.227 | 1,496 to 1,453 |

Entry speed and mass matter most. The vehicle data move the heating by about as much as the gap between the
correlation and the CFD below, so the CFD comparison is made at one fixed condition.

### Tier cross-checks at the peak-heating point (63.5 km, M 22.2, crossflow M 20.1)

| Quantity | Value |
|---|---|
| Swept-cylinder stagnation-line q (what the trajectory reports) | 0.227 MW/m² |
| Unswept cylinder at full V | 0.264 MW/m² |
| Unswept cylinder at crossflow V sin α (what a 2D cross-section run sees) | 0.196 MW/m² |
| The same from the 1971 form [3], 300 K wall / 1,500 K wall | 0.196 / 0.183 MW/m² |
| Billig standoff, perfect gas | 1.76 m |
| Billig with 30–50 % real-gas thinning | 0.88–1.23 m |
| Surrogate standoff | 1.23 m |
| Perfect-gas post-shock T at crossflow M | 18,900 K |
| Surrogate peak gas T (set by hand) | 6,700 K |
| Re_cell at Δy = 1e-5 m / 3e-6 m | 2.6 / 0.79 |
| Δy for Re_cell = 1 | 3.8e-6 m |

### CFD on the cross-section, first order

![Pressure on the stagnation line and wall heat flux on three grids](docs/figures/cfd_cross_section.png)

| Grid | Cells | Iterations at CFL 20 | rms density residual (log10) | Wall heat, last 1,000 iterations | Standoff | Stagnation q_w |
|---|---|---|---|---|---|---|
| Coarse | 15,762 | 30,000 | −5.19 | +0.18 % | 0.814 m | 0.1555 MW/m² |
| Medium | 43,141 | 20,000 | −5.59 | +0.17 % | 0.758 m | 0.1580 MW/m² |
| Fine | 134,506 | 10,015 | −5.86 | +0.35 % | 0.715 m | 0.1540 MW/m² |
| Estimate | | | | | 0.88–1.23 m | 0.196 MW/m² |

The grids have not converged. Standoff falls with each refinement, away from the estimate: 7.3 %, 14 % and
19 % below its lower end. The cell size halves between levels, so a first-order scheme in its asymptotic range
would show an observed order of 1; the standoff gives 0.38, and no grid-independent value is extrapolated from
it. Part of the change is how far the shock is smeared. At half the wall pressure instead of half the
temperature rise the standoff is 0.743, 0.716 and 0.698 m, so the two measures are 0.071 m apart on the coarse
grid and 0.018 m on the fine one. More iterations did not move it: the medium grid gave 0.758 m at 13,384 and
at 20,000 iterations.

Stagnation q_w is 19–22 % below the correlation on all three grids and moves by 2.6 % between them, with no
steady trend. Total wall heat was still rising when each run ended, so these values are probably a little low.

| Angle from stagnation | 0° | 15° | 30° | 45° | 60° | 75° | 90° |
|---|---|---|---|---|---|---|---|
| Coarse q_w (MW/m²) | 0.1555 | 0.1437 | 0.1109 | 0.0712 | 0.0377 | 0.0190 | 0.0090 |
| Medium q_w (MW/m²) | 0.1580 | 0.1450 | 0.1119 | 0.0717 | 0.0384 | 0.0188 | 0.0085 |
| Fine q_w (MW/m²) | 0.1540 | 0.1404 | 0.1074 | 0.0680 | 0.0367 | 0.0182 | 0.0075 |

Checks that do not depend on the correlations:

| Check | Coarse | Medium | Fine |
|---|---|---|---|
| Mass flow across the layer over mass flow in, 15° | 1.031 | 1.015 | 1.008 |
| The same at 90° | 1.013 | 1.006 | 1.003 |
| Standoff (half density rise) over Hornung's fit [1] | 1.10 | 1.06 | 1.05 |
| Standoff (half density rise) over his linear fit [5] | 1.05 | 1.01 | 1.00 |

Total enthalpy on the stagnation line between 0.1 and 0.5 m off the wall is constant to about 1 part in 10⁶ on
all three.

An earlier heating peak near 75–78° was left over from start-up. Two coarse runs from the same field, one with
the refined band ending 2.5 m off the wall and one at 5 m, both started with 0.130 MW/m² near 78° and both fell
to about 0.016.

Second order (stage 2) ran on the coarse grid only. After 18,000 iterations at CFL 0.5 the density residual
was still near −2.5 and q_w was not symmetric about the stagnation point, so no stage 2 number is reported. A
run with a recombining wall was still losing 2 % of its wall heat per 1,000 iterations when it ended at 40,000,
so it gives no number either.

### CFD on the HEG shock-tunnel cylinder

![Pressure on the stagnation line and wall heat flux for the HEG cylinder](docs/figures/heg_cylinder.png)

| Run | Cells | Iterations, last stage | rms density residual (log10) | Wall heat, last 1,000 iterations | Standoff | Stagnation q_w | Stagnation pressure |
|---|---|---|---|---|---|---|---|
| HEG coarse, seeded at 12 mm | 17,739 | 7,000 | −5.53 | +0.80 % | 10.45 mm | 6.00 MW/m² | 53.4 kPa |
| HEG coarse, seeded at 7 mm | 17,739 | 7,000 | −5.53 | +0.81 % | 10.45 mm | 6.00 MW/m² | 53.4 kPa |
| HEG medium | 51,991 | 9,000 | −6.16 | +0.27 % | 9.80 mm | 6.17 MW/m² | 53.1 kPa |
| HEG medium, second order | 51,991 | 1,500 | −3.44 | +0.12 % | 9.66 mm | 6.08 MW/m² | 53.0 kPa |
| Published CFD, non-catalytic [2, 6] | | | | | 9.4 mm | 5.97–7.24 MW/m² | 49.6–52.6 kPa |
| Measured [2, 6] | | | | | 10.3 mm | 7.4–7.6 MW/m² | 52.2 kPa |

Both starts reach the same standoff and heat flux on the coarse grid. On the medium grid the standoff is 5 %
below the measurement and 4 % above the published solution, the pressure is 2 % above the measurement, and q_w is
17 % below it. The close agreement of the coarse standoff with the measurement does not survive refinement.
Two grids do not show convergence, and there is no fine grid.

The second-order run on the medium grid held together, which none did on the hull, and moved the standoff by
0.14 mm and q_w by 0.10 MW/m². Its residual stalled near −3.4, so it is not converged either. On the coarse
grid second order diverged at CFL 5.

## Discussion

The trajectory and correlation numbers reproduce from the scripts, and the correlations agree with
independent sources where one was found: Billig's cylinder constant with Hornung's calculations [1, 5], and
the short Sutton–Graves form with the original one [3]. That checks the formulas, not their fitness for this
vehicle.

The CFD standoff and q_w both come in below the estimates.

For the standoff, the target is the first suspect. The solution conserves what it should: the mass
flowing through the shock layer matches the mass entering it to 3.1, 1.5 and 0.8 % at 15° on the coarse,
medium and fine grids, halving with each refinement, and total enthalpy is constant through the layer. The
standoff also agrees with the solution's own gas density. Hornung's cylinder fit, Δ/R = 2.14 ε(1 + ε/2)
[1], where ε is the freestream density over the average density along the stagnation line, comes out about 5 %
below the fine-grid shock position at half density rise (0.688 m). His earlier linear fit, 2.32 ε, lands within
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

For q_w, the 0.196 MW/m² target reproduces from the original Sutton–Graves form [3], which gives 0.196 for a
300 K wall. That correlation assumes a fully catalytic wall and a wall enthalpy much smaller than the
stream's [4]. At the 1,500 K wall used here it gives 0.183, so the fine grid is about 16 % low rather than
22 %. The non-catalytic wall could account for a gap of that size. In the faster HEG case one group ran the
same code with both walls: the non-catalytic heating was 5.97 MW/m² and the fully catalytic one about 7.3,
23 % more, against 7.4 measured [6]. In the slower case the difference was about 13 %. Other groups' results
for non-catalytic walls reach 7.0 [6] and 7.24 (SU2-NEMO) [2], so the spread between codes is as large as the
wall effect. The first-order scheme and the unfinished rise in wall heat remain candidates too. The targets
are left as they were.

The HEG runs narrow this down a little. The setup gives a heat flux inside the published non-catalytic range,
near its low end and 15 % below the published SU2-NEMO value, so it is not grossly wrong, but the difference from
SU2-NEMO is unexplained. The correlation used for the hull gives 5.88 MW/m² for HEG, with the measured pressure
and enthalpy. The medium grid is 5 % above that, where the hull run is 16 % below its own value. If the setup
simply read low by a fixed fraction, both would miss the same way. They do not, so the hull's shortfall has a
cause that acts there and not in HEG, or the correlation itself fails by different amounts in the two flows:
HEG has a Reynolds number 36 times lower and a stream that is already partly dissociated. These runs cannot tell
which. Going to second order changed the HEG heat flux by less than 2 %, which makes the first-order
scheme a less likely explanation for a 16 % gap, if the hull behaves the same way. The wall setting is also a materials
question, taken up for a lost tile in [ANALYSIS_tps.md](ANALYSIS_tps.md).

The largest open number is the post-shock temperature. Perfect gas gives 18,900 K at the crossflow
Mach number; the surrogate uses 6,700 K, set by hand as an equilibrium-air estimate. The difference
is energy taken up by dissociation and vibration. It can be computed from statistical thermodynamics:
partition functions for N2, O2, NO, N and O give the equilibrium composition, and with the
Rankine–Hugoniot relations give the equilibrium shock state. That calculation would also give the
density ratio that sets the real-gas standoff, replacing the 30–50 % rule of thumb.

## Limitations

- The setup has been compared with one experiment, at one condition, on two grids. It matches the standoff and
  pressure within 5 % and is 17 % low on heat flux. That does not carry over to the hull, which is 100 times
  larger, much closer to equilibrium and has a hotter wall.
- The CFD results are first order, on a non-catalytic wall, and not grid-converged. Wall heat was still rising
  slowly on all three grids when the runs ended, and the finer grids started from the coarse solution.
- Vehicle mass, drag coefficient, reference area and L/D are assumptions. The sensitivity ranges are too.
- The 30–50 % real-gas thinning behind the standoff estimate is a rule of thumb. The measurements that support
  it are on a body 100 times smaller.
- Constant bank only. Real entries modulate bank to manage heating and range.
- Stagnation-line heating only, laminar, cold-wall correlation, fully catalytic, no radiative heating from the
  gas. Radiative-equilibrium wall temperature ignores conduction into the TPS.
- The surrogate field is a picture built from correlations, not a flow solution.
- 2D only. No flaps, no nose ogive, no 3D crossflow.
- Several sources were read only as quoted by later papers; the reference list says which.

## Conclusions

With assumed vehicle data the predicted peak stagnation-line heating is 0.227 MW/m² and the tile surface
1,474 K, and entry speed and mass move those the most. The first-order CFD of the hull cross-section gives a
bow shock that conserves mass and enthalpy, stands closer than estimated and heats the wall less than the
correlation. The standoff is consistent with the computed density. Neither gap is explained yet, and the CFD
should not be used for design or to correct the correlations before it has been run second order and on
converged grids. Against the one shock-tunnel case tried, the same setup lands within 5 % on standoff and
pressure and 17 % low on heat flux, in line with other published solutions that use this kind of wall.

## Next steps

1. HEG cylinder: a fine grid, and a recombining wall, which one published pair of runs puts at 23 % more heat
   flux. That is the cheapest place to measure the wall effect, because the answer is known.
2. Second order on the hull, from the settled medium grid through CFL 0.5, 2 and 5, the path that held in
   HEG. The hull attempts so far were on the coarse grid.
3. Equilibrium air from partition functions: post-shock T, composition and density ratio at the
   peak-heating point.
4. 3D periodic slab of the swept cylinder to close the 14 % spanwise gap.

## Declarations

Code review, the fixes and this write-up were done with Claude Code (Anthropic) as an assistant.
The trajectory, correlation and sensitivity numbers can be regenerated in under a minute. The CFD numbers need
the SU2 runs described above; the solutions are not in the repo, and `docs/cfd_results.json` records their
SHA-256 hashes.

## References

1. Hornung, H. G. (2019), Hypersonic flow over a wedge in the detached shock range, arXiv:1906.06604. The
   linear fit is from reference 5.
2. Dhib, R. et al. (2026), arXiv:2611.19410, Tables 2 and 3 and section 8.1. Measurements from Karl et al.,
   AIAA 2003-4252, not read directly. SU2-NEMO values from Maier et al. (2021), Aerospace 8(7), 193, as quoted
   there.
3. Sutton, K. and Graves, R. A. (1971), NASA TR R-376, K = 0.1113 for air (Table II).
4. NASA TFAWS 2012 aerothermodynamics course, stagnation-point heating, slides 17 and 18.
5. Hornung, H. G. (1972), J. Fluid Mech. 53, 149–176, Figs. 10 and 11 and Table 3. Values read from the
   figure.
6. Knight, D. et al. (2012), Prog. Aerosp. Sci. 48–49, 8–26, Tables 2 and 5 and Figs. 13 and 16. The
   catalytic values are read from the figures.
7. NASA TPSX Material Properties Database, LI-900 Rigid Tile, tpsx.arc.nasa.gov/Material?id=1, multiple-use
   temperature limit (listed there as predicted, material softens above 1,644 K).
8. Billig, F. S. (1967), J. Spacecraft Rockets 4(6), 822–823. Not read directly: the cylinder constants were
   checked as quoted in arXiv:2609.17593, eq. 8.
