---
description: Cross-check the three fidelity tiers against each other
---
Run `pytest -q`. Then, at the peak-heating point, compare:
- Billig standoff (cylinder) vs. surrogate `STANDOFF_REF` vs. CFD shock location if a
  solution exists in `cfd/su2/`.
- Swept-cylinder q (trajectory) vs. CFD stagnation-line q_w if available.
Report each pair with the % difference and the most likely physical reason for any gap
(real-gas thinning, wall catalysis, grid resolution). Do not adjust constants to close gaps.
