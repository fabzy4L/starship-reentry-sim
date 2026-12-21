# Study track

Fabian, started 2026-12-21. The point is to rebuild working fluency in the physics under this
repo by doing it by hand and in code, not to get the answers fastest. Each unit has a
derivation on paper, a function to write in [src/reentry/study.py](src/reentry/study.py), and
a check in [tests/test_study.py](tests/test_study.py). A unit's tests skip until its function
stops raising `NotImplementedError`, so `pytest -q` stays green while the work is in progress.

Log time, what was hard and what to revisit in [study/LOG.md](study/LOG.md).

## How Claude helps

The work is mine. Claude is a tutor and reviewer here, not the author.

1. I try first: on paper, then in code. No asking before a real attempt.
2. When stuck, I ask for a hint by level and Claude stays at that level:
   - **Hint 1**: a question that points at what I'm missing.
   - **Hint 2**: the principle or equation by name, and where it enters.
   - **Hint 3**: the setup (the equations written down, not solved).
   - **Show me**: the worked solution, only when I say those words. Then I redo it from
     scratch the next day without looking.
3. Claude does not write code in `src/reentry/study.py` or `tests/test_study.py`, apart from
   the stubs and checks already there.
4. After I finish a unit, Claude reviews the derivation and code, and asks me to explain one
   step back in my own words before the unit counts as done.
5. Checks are given as numbers to hit, not as code to copy.

## Units

Ordered so each one uses the last. Track M unit M2 (thermodynamics and kinetics) and the
refresher topics thermo, transport and differential equations in `study-vault` cover the same
ground.

### S1 Shocks, from conservation laws

- Paper: derive the normal-shock jump relations from mass, momentum and energy across a
  control volume. Then the oblique shock (θ–β–M) relation from the normal component.
- Code: `oblique_shock_beta(mach, theta)` (weak solution) and `max_deflection(mach)`.
- Check: M = 2, θ = 10° gives β = 39.31°. Maximum deflection at M = 2 is 22.97°.
- Question: the belly meets the flow at 65°. Why is its shock detached at any Mach number?

### S2 Atmosphere, from hydrostatics

- Paper: hydrostatic balance plus the ideal-gas law gives an exponential atmosphere. What
  sets the scale height?
- Code: `scale_height(T)`.
- Check: 6,948 m at 237.36 K (the temperature at the peak-heating point).
- Question: compare the exponential model with `reentry.atmosphere` from 40 to 80 km.
  Where and why do they part?

### S3 Entry dynamics, the ODEs

- Paper: derive the planar equations in `trajectory._rhs` from Newton's law in polar
  coordinates. Where does the V/r term come from, and what does it mean physically?
  Then Allen and Eggers' ballistic solution (no lift, constant γ, exponential atmosphere).
- Code: `allen_eggers_peak(v_entry, gamma_entry, beta, H)` returning peak deceleration and
  its altitude.
- Check: 7.6 km/s, γ = −20°, β = 230.8 kg/m² (the repo's vehicle), H = 7 km gives
  519 m/s² (52.9 g) at 32.8 km.
- Question: run `simulate()` with L/D = 0 and γ₀ = −20°. Explain the gap to Allen–Eggers.

### S4 Stagnation heating, boundary-layer scaling

- Paper only. Show why stagnation heating scales as √(ρ/R)·V³: the Fay–Riddell form, the
  Newtonian velocity gradient du/dx = (1/R)·√(2(p_s − p∞)/ρ_s), and the enthalpy difference.
  Then why a cylinder gets 1/√2 of a sphere, and where cosⁿΛ comes from for sweep.
- Check: your scaling has to reproduce `test_sutton_graves_scaling` without looking at the code.

### S5 Tile conduction, finite differences

- Paper: the 1D heat equation, the explicit (FTCS) scheme, and its stability limit.
- Code: `tile_temperature_fd(...)` for a slab whose surface steps to a fixed temperature.
- Check: against the semi-infinite erf solution. α = 5e-7 m²/s, surface stepped from 300
  to 1,500 K, at x = 5 mm and t = 60 s: 922 K, within 1 %.
- Then break it on purpose: raise the time step past the limit and watch what happens.
- Next: replace the fixed surface with the radiating boundary q_in − εσT⁴ and drive it with
  the trajectory's q(t). `src/reentry/tps.py` (2026-12-21) does this with an implicit
  multilayer solver, so my explicit version has an independent result to agree with: compare
  surface and back-face temperatures for a single tile layer.

### S6 Statistical thermodynamics, partition functions

- Paper: translational, rotational, vibrational and electronic partition functions for a
  diatomic. Energy and cp from ln Q. The equilibrium constant for O2 ⇌ 2O and N2 ⇌ 2N from
  the partition functions and the dissociation energy.
- Code: `e_vib(T, theta_v, R)` and `kp_dissociation(T, species)`.
- Check: e_vib goes to R·T at high temperature and to 0 at low temperature (the tests check
  both limits). For K_p, look up NIST-JANAF values yourself at 2,000, 4,000 and 6,000 K and
  write them into `tests/test_study.py`. Careful with what JANAF tabulates.

### S7 Capstone, equilibrium normal shock

- No stub; design it. Iterate the Rankine–Hugoniot relations with an equilibrium
  composition (S6) at the peak-heating point (63.5 km, crossflow 6.22 km/s).
- Output: post-shock temperature, composition and density ratio.
- Compare with the surrogate's hand-set 6,700 K and with the 30–50 % standoff-thinning rule.
  If it holds up, it replaces both in `field.py`. That is my code going into the model.

### S8 3D periodic slab of the swept hull

- Needs the 2D cross-section run done first (target 3 in `CLAUDE.md`).
- Paper: the independence principle for an infinite swept cylinder. Why does the inviscid
  crossflow not depend on the spanwise velocity V cos α, and why do the boundary layer and
  the total enthalpy still feel it? How long must a periodic slab be along the axis, and
  how many cells deep, for the answer not to depend on that length?
- Mesh: extrude the 2D cross-section mesh along the hull axis into a slab a few cells deep,
  with periodic markers on the two end faces. gmsh's BoundaryLayer field is 2D only, so the
  extrusion is how the wall spacing carries into 3D. Check that the installed SU2 NEMO
  solver accepts periodic markers before building it.
- Run: full flight V with the axis swept at Λ = 25°, same wall and gas model as the 2D case.
- Check: stagnation-line q_w against the 2D cross-section run and against the
  swept-cylinder correlation. The correlation gives 0.227 MW/m² at n = 1.5 and
  0.236 MW/m² at n = 1.1 in cos^n Λ. Which n does your run support?
- Question: the 2D run sees 0.196 MW/m² by the correlations. How much of the gap to the
  slab is enthalpy and how much is boundary-layer crossflow?
