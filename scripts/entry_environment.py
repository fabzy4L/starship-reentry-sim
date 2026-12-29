"""The gas a windward surface sees during entry, for setting up furnace or plasma tests.

Writes docs/entry_environment.csv (every 5 s) and docs/entry_environment.json (summary), for the
0 and 60 deg bank trajectories. Surface pressure is Newtonian, p_inf + rho (V sin alpha)^2, the
estimate used elsewhere in this repo; the cross-section CFD puts the stagnation value about 3 %
below it. Heat flux is the cold-wall, fully catalytic swept-cylinder value. The air at the
surface is partly dissociated; how much is not given here. Vehicle parameters are assumptions,
not SpaceX data.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from reentry.atmosphere import atmosphere
from reentry.trajectory import VehicleConfig, simulate

BANKS = (0.0, 60.0)


def environment(bank_deg: float) -> dict[str, np.ndarray]:
    veh = VehicleConfig(bank_deg=bank_deg)
    r = simulate(veh)
    st = [atmosphere(h) for h in r.h]
    p_inf, rho = np.array([s.p for s in st]), np.array([s.rho for s in st])
    vn = r.v * math.sin(math.radians(veh.alpha_deg))
    return {"t_s": r.t, "h_km": r.h / 1e3, "v_m_s": r.v, "q_cold_wall_W_m2": r.q_conv,
            "surface_pressure_Pa": p_inf + rho * vn**2}


def summary(e: dict[str, np.ndarray]) -> dict:
    q, p, t = e["q_cold_wall_W_m2"], e["surface_pressure_Pa"], e["t_s"]
    hot = q > 0.5 * q.max()
    return {"pressure_at_peak_heating_kPa": float(p[q.argmax()] / 1e3),
            "pressure_range_above_half_peak_heating_kPa": [float(p[hot].min() / 1e3), float(p[hot].max() / 1e3)],
            "seconds_above_half_peak_heating": float(np.ptp(t[hot])),
            "peak_heating_MW_m2": float(q.max() / 1e6)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outdir", default="docs")
    out = Path(ap.parse_args().outdir)
    runs = {b: environment(b) for b in BANKS}
    result = {f"bank_{b:g}": summary(e) for b, e in runs.items()}
    (out / "entry_environment.json").write_text(json.dumps(result, indent=2) + "\n")
    names = list(runs[0.0])
    with open(out / "entry_environment.csv", "w", newline="\n") as f:
        f.write(",".join(["bank_deg", *names]) + "\n")
        for b, e in runs.items():
            for t in np.arange(0.0, e["t_s"][-1], 5.0):
                f.write(",".join([f"{b:g}", *(f"{np.interp(t, e['t_s'], e[n]):.6g}" for n in names)]) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
