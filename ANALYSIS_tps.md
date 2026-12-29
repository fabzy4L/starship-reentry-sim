# Tile and stainless skin, 1D thermal and metallurgical estimate

Fabian Alvarez-Primo, 2026-12-21, revised 2026-12-29. The results come from `docs/tps_results.json`, produced by `scripts/tps_analysis.py`, and the sensitivity tables from `docs/sensitivity_results.json`, produced by `scripts/sensitivity.py`. `tests/test_documents.py` checks the tables against those files.

Corrected 2026-12-24. Bond-line temperatures were read at the centre of the last tile cell; they are now the temperature at the tile/felt interface, which lowers the bond-line peaks in the tables below by up to 94 K (1 cm tile, bank 60). The hot-wall factor also returned full heating below about 400 m/s when the wall was hotter than the gas; it now returns zero. That moves tiled skin peaks by 0.14 K or less.

## Introduction

The trajectory model in this repo gives a radiative-equilibrium wall temperature of 1,474 K at peak heating (bank 0, 0.227 MW/m²). That value assumes no heat goes into the structure. This note puts a conduction model behind it: a silica tile, a felt or gap layer and a 304L stainless skin, to estimate the bond-line and steel temperatures, when the steel peaks, and whether the skin spends time in the carbide sensitization range. Starship's actual stack is not public. Thicknesses, tile properties and the steel curves here are assumed ranges, not SpaceX data.

## Methods

Stack, outside to inside: silica tile (assumed 0.2 to 6 cm, base 4 cm), felt/gap 3 mm, 304L skin 4 mm. A one-dimensional column at the stagnation line, so lateral conduction is ignored.

Solver: backward Euler finite volumes with a massless surface node carrying q_in(t) − εσT⁴ (ε = 0.85, sink at 0 K), Newton iteration on the full system (tridiagonal Jacobian). The cell state is enthalpy, so energy is conserved to solver tolerance whatever the property laws. Time step 1 s; 0.5 s changes peak surface temperature by 0.02 K and peak skin temperature by 0.005 K. This is not the explicit single-slab, fixed-surface-temperature solver of STUDY.md unit S5, which is my own separate exercise. That solver and this one overlap on a single layer with constant properties and a fixed surface temperature, so the two can be checked against each other.

Heating: q_in(t) is the swept-cylinder stagnation-line flux from `reentry.trajectory.simulate()` at 65° angle of attack, constant bank 0 or 60°. It is a cold-wall value. The hot-wall case multiplies it by (h0 − h_w)/(h0 − h_300 K), with h0 = V²/2 + cp T∞, h = cp T and constant cp = 1,005 J/(kg K) (assumed). The proportionality of stagnation heating to (h0 − h_w) is from Fay and Riddell (1958), doi:10.2514/8.7517. T_w in the factor is the previous step's surface temperature. The factor is zero when h0 ≤ h_w; convective cooling is not modelled. Both cold-wall and hot-wall runs are in the JSON. Heating is set to zero after the trajectory ends at 10 km (assumed). The model runs to 6,000 s.

Back boundary: adiabatic (empty main tank), or held at 100 K (header-tank region; 90 to 112 K, assumed). In the held case the boundary is an infinite sink, so the heat drawn is reported as a flux and not limited by boiling.

Materials: values are assumed unless a source is given in `tps.PROPERTY_STATUS`. NASA's TPSX database entry for Shuttle LI-900 tile gives, at standard conditions, a density of 144 kg/m³, a through-thickness conductivity of 0.048 ± 0.009 W/(m K) and a specific heat of 628 ± 84 J/(kg K). The density here matches; the conductivity formula gives 0.032 at 300 K and the specific heat 750, both inside the ranges run below. The steel values have not been checked against a table. Tile k = 0.03 + 6e-11 T³ W/(m K), ρ = 144 kg/m³, c = 750 + 0.35 (T − 300) J/(kg K); felt k = 0.10; 304L k = 14.9 + 0.0126 (T − 300), ρ = 7,900, c = 500 + 0.15 (T − 300). Ranges: tile k ×0.5 to ×2, tile ρ 140 to 350 kg/m³, steel properties ±10 %.

Metallurgy: sensitization range taken as 425 to 815 °C (698 to 1,088 K), a commonly quoted range. The Nickel Institute and IMOA guide *Practical Guidelines for the Fabrication of Austenitic Stainless Steels* gives 425 to 900 °C for chromium carbide in 200 and 300 series grades (section 3.3); both are run below. Time in range uses the mean skin temperature. Scheil additivity, Σ Δt / t_c(T), after Scheil (1935), doi:10.1002/srin.193500186, which gave it for austenite decomposition; applying it to carbide precipitation under a changing temperature is an approximation. The C-curve is ln t_c = ln t_nose + ((T − T_nose)/110 K)², T_nose = 900 K, infinite outside the range. Assumed and illustrative: t_nose = 600 s for 304 and 60,000 s for 304L. The same guide gives about one hour at the fastest temperature for 304 with 0.042 % carbon (section 12.1.7), so 600 s is the short end. A sum of 1 marks onset.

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

### Sensitivity

One input at a time, bank 0, adiabatic back, hot-wall heating. The ranges are assumed, and they show which input matters, not the uncertainty of the result.

4 cm tile in place:

| Change | Surface peak | Skin mean peak |
|---|---|---|
| Base | 1,440 K | 285 K |
| Tile k × 0.5 / × 2 | 1,444 / 1,433 K | 266 / 317 K |
| Tile density 350 kg/m³ | 1,431 K | 281 K |
| Tile c −20 % / +20 % | 1,442 / 1,438 K | 285 / 284 K |
| Felt k 0.05 / 0.3 W/(m K) | 1,440 / 1,440 K | 284 / 285 K |
| Steel c −10 % / +10 % | 1,440 / 1,440 K | 288 / 282 K |
| Heating × 0.82 | 1,370 K | 281 K |
| Cells halved in every layer | 1,440 K | 285 K |

Tile lost, bare 304L:

| Change | Skin mean peak | Time in 425–815 °C | Time in 425–900 °C | Scheil sum, 304, 10 min nose | 1 h nose |
|---|---|---|---|---|---|
| Base | 1,431 K | 513 s | 560 s | 0.38 | 0.063 |
| Heating × 0.82 | 1,319 K | 519 s | 574 s | 0.39 | 0.064 |
| Emissivity 0.3 / 0.8 | 1,549 / 1,322 K | 822 / 347 s | 892 / 404 s | 0.61 / 0.26 | 0.10 / 0.043 |
| Emissivity 0.9, already oxidized | 1,294 K | 323 s | 386 s | 0.24 | 0.039 |
| 316L oxidizing, 3G, 300 Pa | 1,375 K | 376 s | 425 s | 0.28 | 0.047 |
| 316L oxidizing, 6G, 2,000 Pa | 1,354 K | 353 s | 406 s | 0.26 | 0.043 |
| 316L oxidizing, 10G, 300 Pa | 1,408 K | 413 s | 459 s | 0.31 | 0.051 |
| 316L oxidizing, 4G | 1,334 K | 339 s | 395 s | 0.25 | 0.042 |
| 10G scaled to 304L, × 0.9 | 1,425 K | 444 s | 489 s | 0.33 | 0.055 |
| Emissivity 0.37, clean 304L throughout | 1,501 K | 676 s | 734 s | 0.50 | 0.083 |
| Skin 3 mm / 5 mm | 1,520 / 1,349 K | 392 / 636 s | 430 / 695 s | 0.29 / 0.47 | 0.049 / 0.079 |
| Steel c −10 % / +10 % | 1,466 / 1,397 K | 464 / 561 s | 507 / 613 s | 0.35 / 0.42 | 0.058 / 0.070 |

The factor 0.82 is the ratio of non-catalytic to fully catalytic heating in one shock-tunnel computation (see the discussion). The 316L rows use emissivity measured while the steel oxidized in low-pressure air, rising from 0.36–0.45 when first measured near 1,160 to 1,220 K to 0.7–0.85 near 1,450 K (Barka 2018, HAL tel-02052241, Table 5.15), held at the value for the highest temperature reached because the oxide stays. The author gives 5 % precision. The 0.9 row is that author's recommendation for steel already oxidized in air plasma, derived from normal emissivity, not measured directly.

For 304L itself the thesis quotes two things from other work (section 5.3.1, read there and not in the originals). Clean 304L in argon has a total hemispherical emissivity of about 0.37 at 1,500 to 1,600 K. After 5 hours in air at 973 K, 304L reads 0.45 and 316L 0.50 at 5 µm, so the lowest 316L sample is also run at 0.9 of its value. A skin that stayed clean would spend 676 s in the range, but steel this hot in air does not stay clean.

The heating factor changes the peak temperature of a bare skin by 112 K and the time in the sensitization range by about 1 %.

## Discussion

With a tile of 2 cm or more under these assumed properties the steel stays below 320 K and nowhere near sensitization, so the metallurgical question only opens if the tile is thin or missing. The tile-loss case puts about 510 s in the range, and the answer then depends on the C-curve, which is assumed: a Scheil sum of 0.38 for 304 sits between no onset and onset within a one-decade change in t_nose (0.038 to 3.8). The 304L value is two orders below under the assumed factor of 100 on t_nose. That factor is illustrative, and the real ratio should come from measured TTS data for the actual heat.

The tile-lost case is an upper bound for a single tile. It puts the full stagnation-line heating on the steel, but the steel sits at the bottom of a gap as deep as the tile. In a NASA plasma-arc test of a tile array with one tile missing, the highest heat flux in the gap was 63 % of the upstream value (NTRS 19760004043, abstract). In Mach 10 tests of rectangular cavities the floor of short ones was cooler still. Full heating is closer to the case of several tiles lost in a line. How the gap length changes the heating at these edge conditions has not been computed.

The surface material also changes the heating. Behind the shock the air is partly dissociated, and a surface that helps the atoms recombine takes up the energy they release. Tauber's NASA review (NTRS 19900008232) reports the Shuttle orbiter tiles as non-catalytic and describes metals as catalytic. The Sutton–Graves heating used here assumes a fully catalytic wall for both, which probably overstates the heating of an intact silica tile. In a shock-tunnel cylinder test at 6 km/s, one group's non-catalytic heating was 18 % below its fully catalytic value (Knight et al. 2012, see [ANALYSIS.md](ANALYSIS.md)). Used as a scale, that lowers the tile surface peak from 1,440 to 1,370 K.

For a bare skin the direction is not known. Published values of γ, the fraction of oxygen atoms striking a surface that recombine there, are mixed (review: Materials 2023, 16(5), 1774). The glass coating used on silica tiles rises from 0.008 at room temperature to 0.023 near 1,500 K. PM1000, a nickel-chromium superalloy, gives 0.21 to 0.23 at 1,499 to 1,611 K and 0.31 when pre-oxidized, about ten times the coating. But another study in the same review found steel alloys active and chromium oxide about as inert as quartz, and the oxide on hot stainless is a mixture: 304L and 316L in air plasma at 980 to 1,650 K grew Fe2O3, Cr2O3 and mostly MnCr2O4 (Barka 2018, doctoral thesis, Perpignan, HAL tel-02052241, section 5.2). No value was found for oxidized 304L near 1,400 K. For the sensitization estimate this gap matters little: 18 % less heating changes the time in the range by about 1 %, because the skin crosses the range on the way up and again on the way down whatever its peak. It matters for the peak temperature. The emissivity of the bare steel matters more: 0.3 to 0.8 moves the time in range from 822 to 347 s. The 316L values, including the one scaled to 304L, put it at 323 to 444 s with a peak of 1,294 to 1,425 K, so the base case, with 0.5, is likely to overstate both.

With the published one-hour nose instead of the assumed ten minutes, the Scheil sum for 304 stays at about 0.10 or less in every case run. On that curve a single entry would not sensitize the skin. The curve is for constant temperature, and Solomon (1978), doi:10.5006/0010-9312-34.6.183, is reported to find that such data underestimate sensitization during cooling (abstract only), so for 304 this is an indication, not a margin. Repeated entries with a lost tile are a different question, and so is what the carbides already formed do on the next cooling.

Timing: the steel peak comes about 160 s to 4,500 s after peak surface heating, later for thicker tiles, so a thermal check made at peak heating misses it.

## Limitations

- Material properties, thicknesses, felt layer, back-boundary temperature and initial temperatures are assumed. Tile conductivity at reduced pressure and tile-to-tile gaps are not modelled.
- The tile-lost case applies full surface heating to the steel, which is an upper bound for one missing tile.
- One-dimensional, stagnation-line heating only. Flaps, hinge gaps, seams and lateral conduction are out of scope.
- Constant-cp hot-wall factor, no shock-layer radiation, no tile oxidation, melting or ablation of the bare skin (1,431 to 1,458 K is close to the service limit of the alloy, so the bare-skin numbers are only a bound).
- The held-temperature back boundary is an infinite sink and gives unphysical back fluxes for thin or missing tiles.
- Scheil additivity on carbide precipitation is an approximation. The C-curves are assumed shapes tied to one published time, not measured curves for this steel.
- The catalytic factor of 0.82 comes from one computation at other conditions. It is a scale for the effect, not a prediction for this vehicle.
- No yield-strength result. The contraction value is an unverified range.
- Heating is zero after 10 km.

## Conclusions

Under assumed properties the model estimates a surface peak of 1,440 K (bank 0) and 1,481 K (bank 60) on a 4 cm tile, a steel skin peak of 285 K and 279 K occurring at 2,820 s and 2,727 s, and no time in the sensitization range for any tile of 0.2 cm or thicker. With the tile lost and full surface heating on the steel, an upper bound for one tile, the skin is estimated at 1,431 K to 1,458 K, with 510 s in the range and an assumed-curve Scheil sum of 0.38 for 304 and 0.0038 for 304L; the published nose time brings the 304 value to 0.06. The time in range depends most on the emissivity of the bare steel and hardly at all on how much its surface recombines dissociated air. These are estimates from assumed inputs and have not been checked against measurements.

## Declarations

Code, tests and this write-up were produced with Claude Code assistance, under my direction. The model structure, the assumed values and the interpretation are for me to check. No experiment was run.
