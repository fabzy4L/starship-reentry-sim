# Tile and stainless skin, 1D thermal and metallurgical estimate

Fabian Alvarez-Primo, 2026-12-21. Every number below comes from `docs/tps_results.json`, produced by `scripts/tps_analysis.py`.

Corrected 2026-12-24. Bond-line temperatures were read at the centre of the last tile cell; they are now the temperature at the tile/felt interface, which lowers the bond-line peaks in the tables below by up to 94 K (1 cm tile, bank 60). The hot-wall factor also returned full heating below about 400 m/s when the wall was hotter than the gas; it now returns zero. That moves tiled skin peaks by 0.14 K or less.

## Introduction

The trajectory model in this repo gives a radiative-equilibrium wall temperature of 1,474 K at peak heating (bank 0, 0.227 MW/m²). That value assumes no heat goes into the structure. This note puts a conduction model behind it: a silica tile, a felt or gap layer and a 304L stainless skin, to estimate the bond-line and steel temperatures, when the steel peaks, and whether the skin spends time in the carbide sensitization range. Starship's actual stack is not public. Thicknesses, tile properties and the steel curves here are assumed ranges, not SpaceX data.

## Methods

Stack, outside to inside: silica tile (assumed 0.2 to 6 cm, base 4 cm), felt/gap 3 mm, 304L skin 4 mm. A one-dimensional stagnation-line column, so a lower bound on lateral effects and an upper bound on nothing else.

Solver: backward Euler finite volumes with a massless surface node carrying q_in(t) − εσT⁴ (ε = 0.85, sink at 0 K), Newton iteration on the full system (tridiagonal Jacobian). The cell state is enthalpy, so energy is conserved to solver tolerance whatever the property laws. Time step 1 s; 0.5 s changes peak surface temperature by 0.02 K and peak skin temperature by 0.005 K. This is not the explicit single-slab, fixed-surface-temperature solver of STUDY.md unit S5, which is my own separate exercise. That solver and this one overlap on a single layer with constant properties and a fixed surface temperature, so the two can be checked against each other.

Heating: q_in(t) is the swept-cylinder stagnation-line flux from `reentry.trajectory.simulate()` at 65° angle of attack, constant bank 0 or 60°. It is a cold-wall value. The hot-wall case multiplies it by (h0 − h_w)/(h0 − h_300 K), with h0 = V²/2 + cp T∞, h = cp T and constant cp = 1,005 J/(kg K) (assumed). The proportionality of stagnation heating to (h0 − h_w) is from Fay and Riddell (1958), doi:10.2514/8.7517. T_w in the factor is the previous step's surface temperature. The factor is zero when h0 ≤ h_w; convective cooling is not modelled. Both cold-wall and hot-wall runs are in the JSON. Heating is set to zero after the trajectory ends at 10 km (assumed). The model runs to 6,000 s.

Back boundary: adiabatic (empty main tank), or held at 100 K (header-tank region; 90 to 112 K, assumed). In the held case the boundary is an infinite sink, so the heat drawn is reported as a flux and not limited by boiling.

Materials: all values are assumed, labelled in `tps.PROPERTY_STATUS`. None was checked against a primary table in this session. Tile k = 0.03 + 6e-11 T³ W/(m K), ρ = 144 kg/m³, c = 750 + 0.35 (T − 300) J/(kg K); felt k = 0.10; 304L k = 14.9 + 0.0126 (T − 300), ρ = 7,900, c = 500 + 0.15 (T − 300). Ranges: tile k ×0.5 to ×2, tile ρ 140 to 350 kg/m³, steel properties ±10 %.

Metallurgy: sensitization range taken as 425 to 815 °C (698 to 1,088 K), an assumed literature-typical range (commonly quoted up to about 850 °C), not verified here. Time in range uses the mean skin temperature. Scheil additivity, Σ Δt / t_c(T), after Scheil (1935), doi:10.1002/srin.193500186, which gave it for austenite decomposition; applying it to carbide precipitation under a changing temperature is an approximation. The C-curve is ln t_c = ln t_nose + ((T − T_nose)/110 K)², T_nose = 900 K, infinite outside the range. Assumed and illustrative: t_nose = 600 s for 304 and 60,000 s for 304L. A sum of 1 marks onset.

Bond-line temperature is the tile/felt interface value from the two adjacent half-cell conductances.

Tests (`tests/test_tps.py`): energy conservation of a no-flux slab, constant-flux energy balance, two-layer steady state against the series-resistance solution, convergence of the surface to radiative equilibrium for a thin insulated tile, first-order time-step convergence, and a Scheil hand case.

## Results

Trajectory (from the repo): peak flux 0.227 MW/m² at t = 267 s (bank 0), 0.255 MW/m² at 270 s (bank 60); trajectory ends at 679 s and 547 s. Radiative-equilibrium peaks 1,474 K and 1,517 K.

Surface, 4 cm tile, adiabatic back, hot-wall heating: peak 1,440 K at 268 s (bank 0), 1,481 K at 270 s (bank 60). Cold-wall heating gives 1,458 K and 1,501 K. The surface peak sits 34 K below the radiative-equilibrium value for bank 0 in the hot-wall case, and 16 K below in the cold-wall case.

Bond line and steel, 4 cm tile, adiabatic back, hot wall:

| Case | Bond line peak | Skin mean peak | Time of skin peak |
|---|---|---|---|
| bank 0 | 285 K at 2,075 s | 285 K | 2,820 s |
| bank 60 | 279 K at 1,993 s | 279 K | 2,727 s |

The steel peaks 2,500 s after peak heating, from soak-through with no loss path. Starting from 250 K, it rises about 35 K.

Tile thickness, adiabatic back, hot wall, bank 0 (bank 60 in brackets):

| Tile | Bond line peak | Skin mean peak | Time of skin peak |
|---|---|---|---|
| 0.2 cm | 1,108 K (1,157) | 580 K (529) | 533 s (431) |
| 0.5 cm | 789 K (828) | 460 K (426) | 573 s (468) |
| 1 cm | 546 K (567) | 375 K (353) | 692 s (605) |
| 2 cm | 364 K (362) | 318 K (307) | 1,196 s (1,141) |
| 4 cm | 285 K (279) | 285 K (279) | 2,820 s (2,727) |
| 6 cm | 272 K (268) | 272 K (268) | 4,741 s (4,551) |

Bank 60 gives a hotter surface and bond line but a lower skin peak for thin tiles, because the heating pulse ends earlier (547 s against 679 s) and the adiabatic skin has less time to soak. For the 0.2 to 6 cm range the skin mean never reaches the lower sensitization limit of 698 K.

Back held at 100 K: the skin mean stays within 105 K for tiles of 0.2 cm and thicker (peak 104.6 K at 0.2 cm, bank 0). The back flux peaks at 28.8 kW/m² for 0.2 cm and 5.5 kW/m² for 4 cm (bank 0), the 4 cm value being set by the start-up gradient between the 250 K felt and the 100 K skin, and the thin-tile values by the heating pulse. A real tank would boil off this heat. These runs cannot say anything about the cryogen.

Tile lost (bare 304L skin, ε = 0.5 assumed, adiabatic back, hot wall): skin peaks at 1,431 K at 340 s (bank 0) and 1,458 K at 324 s (bank 60), and spends 513 s and 510 s in the sensitization range. Scheil sums: 304, 0.38 and 0.38; 304L, 0.0038 and 0.0038. With t_nose a factor 10 shorter for 304 the sum is 3.8 (onset passed); a factor 10 longer, 0.038. With the back held at 100 K the bare skin reaches only 171 K (bank 0), with a back flux of 227 kW/m², which is the infinite-sink artefact above.

For every tiled case the time in range is 0 s and the Scheil sums are 0.

Yield strength against temperature: not reported. I did not have a verified handbook table for 304L.

Cryogenic side: with an assumed total contraction of 0.26 to 0.29 % from 293 K to 90 K for 304 stainless (NIST cryogenic data not reachable this session, so this is a range to be checked, not a value), a 9 m diameter hull ring shrinks by 23 to 26 mm. Austenitic stainless steels have a face-centred cubic structure and are reported not to show a ductile-to-brittle transition on cooling. The literature I would check this against is McHenry, "The Properties of Austenitic Stainless Steel at Cryogenic Temperatures", doi:10.1007/978-1-4613-3730-0_1, and Read and Reed, Cryogenics 1981, doi:10.1016/0011-2275(81)90175-2. I confirmed that both records exist; I did not read their text for this claim.

## Discussion

With a tile of 2 cm or more under these assumed properties the steel stays below 320 K and nowhere near sensitization, so the metallurgical question only opens if the tile is thin or missing. The tile-loss case puts about 510 s in the range, and the answer then depends on the C-curve, which is assumed: a Scheil sum of 0.38 for 304 sits between no onset and onset within a one-decade change in t_nose (0.038 to 3.8). The 304L value is two orders below under the assumed factor of 100 on t_nose. That factor is illustrative, and the real ratio should come from measured TTS data for the actual heat.

The surface material also changes the heating, which this model leaves out. Behind the shock the air is partly dissociated, and a surface that helps the atoms recombine takes up the energy they release. Tauber's NASA review (NTRS 19900008232) reports the Shuttle orbiter tiles as non-catalytic and describes metals as catalytic. The Sutton–Graves heating used here assumes a fully catalytic wall for both. That probably overstates the heating of an intact silica tile. For scale only: in a shock-tunnel cylinder test at 6 km/s, one group's non-catalytic heating was 18 % below its fully catalytic value (Knight et al. 2012, see [ANALYSIS.md](ANALYSIS.md)). Heating 18 % lower would bring the radiative-equilibrium tile temperature from 1,474 K to about 1,400 K. Whether a bare skin gets the same relief depends on its oxide.

Published values of γ, the fraction of oxygen atoms striking a surface that recombine there, are mixed on this (review: Materials 2023, 16(5), 1774). The glass coating used on silica tiles rises from 0.008 at room temperature to 0.023 near 1,500 K. PM1000, a nickel-chromium superalloy, gives 0.21 to 0.23 at 1,499 to 1,611 K and 0.31 when pre-oxidized, about ten times the coating. But another study in the same review found steel alloys active and chromium oxide about as inert as quartz, and chromium oxide is what stainless steel is expected to grow. Stainless steel itself has been measured mostly at or near room temperature, with values from 0.002 to 0.35. No value was found for oxidized 304L near 1,400 K. So losing a tile may cost more than the comparison above shows, or not, and the sign rests on that missing number.

Timing: the steel peak comes about 160 s to 4,500 s after peak surface heating, later for thicker tiles, so a thermal check made at peak heating misses it.

## Limitations

- Material properties, thicknesses, felt layer, back-boundary temperature and initial temperatures are assumed. Tile conductivity at reduced pressure and tile-to-tile gaps are not modelled.
- One-dimensional, stagnation-line heating only. Flaps, hinge gaps, seams and lateral conduction are out of scope.
- Constant-cp hot-wall factor, no shock-layer radiation, no tile oxidation, melting or ablation of the bare skin (1,431 to 1,458 K is close to the service limit of the alloy, so the bare-skin numbers are only a bound).
- The held-temperature back boundary is an infinite sink and gives unphysical back fluxes for thin or missing tiles.
- Scheil additivity on carbide precipitation is an approximation, the C-curves are not measured, and the sensitization range is not verified.
- No yield-strength result. The contraction value is an unverified range.
- Heating is zero after 10 km.

## Conclusions

Under assumed properties the model estimates a surface peak of 1,440 K (bank 0) and 1,481 K (bank 60) on a 4 cm tile, a steel skin peak of 285 K and 279 K occurring at 2,820 s and 2,727 s, and no time in the sensitization range for any tile of 0.2 cm or thicker. With the tile lost, the skin is estimated at 1,431 K to 1,458 K, with 510 s in the range and an assumed-curve Scheil sum of 0.38 for 304 and 0.0038 for 304L. These are estimates from assumed inputs and have not been checked against measurements.

## Declarations

Code, tests and this write-up were produced with Claude Code assistance, under my direction. The model structure, the assumed values and the interpretation are for me to check. No experiment was run.
