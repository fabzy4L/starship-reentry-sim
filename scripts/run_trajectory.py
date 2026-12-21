"""Integrate an entry trajectory, report peak heating/g, plot, and optionally
write an SU2 case at the peak-heating point."""
from __future__ import annotations

import argparse
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from reentry.su2_case import write_config
from reentry.trajectory import EntryConditions, VehicleConfig, simulate


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gamma0", type=float, default=-1.2, help="entry flight-path angle [deg]")
    ap.add_argument("--v0", type=float, default=7600.0)
    ap.add_argument("--ld", type=float, default=0.25)
    ap.add_argument("--alpha", type=float, default=65.0)
    ap.add_argument("--su2", action="store_true", help="write SU2 cfg at peak heating")
    ap.add_argument("--outdir", default="out")
    a = ap.parse_args()

    res = simulate(
        VehicleConfig(lift_to_drag=a.ld, alpha_deg=a.alpha),
        EntryConditions(v0=a.v0, gamma0_deg=a.gamma0),
    )
    peak = res.peak()
    print(json.dumps(peak, indent=2))

    os.makedirs(a.outdir, exist_ok=True)
    fig, ax = plt.subplots(1, 3, figsize=(14, 4), dpi=130)
    ax[0].plot(res.v / 1e3, res.h / 1e3); ax[0].set(xlabel="V [km/s]", ylabel="h [km]", title="Altitude-velocity")
    ax[1].plot(res.t, res.q_conv / 1e6); ax[1].set(xlabel="t [s]", ylabel="q [MW/m²]", title="Stagnation-line heat flux")
    ax[2].plot(res.t, res.g_load); ax[2].set(xlabel="t [s]", ylabel="g", title="Sensed deceleration")
    for x in ax:
        x.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(f"{a.outdir}/trajectory.png")
    with open(f"{a.outdir}/peak.json", "w") as f:
        json.dump(peak, f, indent=2)

    if a.su2:
        path = write_config(peak["alt_at_peak_q_km"] * 1e3, peak["v_at_peak_q_km_s"] * 1e3)
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
