"""Reproduce every number and figure in ANALYSIS_tps.md.

Runs the tile / felt / 304L-skin 1D transient (src/reentry/tps.py) on the baseline trajectory
and the 60 deg bank trajectory, with an adiabatic and a cryogen-held back boundary, cold-wall and
hot-wall corrected heating, and a tile-thickness sweep. Writes docs/tps_results.json and
docs/figures/tps_*.png.
"""
from __future__ import annotations

import argparse
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from reentry import tps
from reentry.trajectory import EntryConditions, VehicleConfig, simulate

BANKS = (0.0, 60.0)
BACKS = ("adiabatic", "fixed")
TILES_CM = (0.2, 0.5, 1.0, 2.0, 4.0, 6.0)
K2C = 273.15


def metallurgy(w: tps.WallResult) -> dict:
    skin = w.layer_mean(w.skin)
    lo, hi = tps.SENSITIZATION_RANGE_K
    c304 = tps.ccurve(**tps.CCURVE_304)
    c304l = tps.ccurve(**tps.CCURVE_304L)
    i = int(np.argmax(skin))
    out = {
        "peak_skin_mean_K": float(skin[i]),
        "t_peak_skin_s": float(w.t[i]),
        "peak_skin_hot_face_K": float(w.layer_face(w.skin, "first").max()),
        "time_in_sensitization_range_s": tps.time_in_range(w.t, skin, lo, hi),
        "scheil_304": tps.scheil_sum(w.t, skin, c304),
        "scheil_304L": tps.scheil_sum(w.t, skin, c304l),
    }
    for f in (0.1, 10.0):
        p = dict(tps.CCURVE_304)
        p["t_nose"] *= f
        out[f"scheil_304_tnose_x{f:g}"] = tps.scheil_sum(w.t, skin, tps.ccurve(**p))
    return out


def summarise(w: tps.WallResult, traj) -> dict:
    i = int(np.argmax(w.T_surf))
    bond = w.layer_face(0, "last") if len(w.layers) > 1 else w.layer_face(0, "first")
    d = {
        "peak_surface_K": float(w.T_surf[i]),
        "t_peak_surface_s": float(w.t[i]),
        "peak_bondline_K": float(bond.max()),
        "t_peak_bondline_s": float(w.t[int(np.argmax(bond))]),
        "t_end_trajectory_s": float(traj.t[-1]),
        "energy_balance_residual_J_m2": float(w.energy_in - w.energy_out_back - w.stored),
        "net_surface_energy_J_m2": float(w.energy_in),
        "peak_back_flux_kW_m2": float(w.peak_back_flux / 1e3),
        "unconverged_steps": int(w.unconverged_steps),
    }
    d.update(metallurgy(w))
    return d


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="docs")
    a = ap.parse_args()
    figdir = os.path.join(a.outdir, "figures")
    os.makedirs(figdir, exist_ok=True)

    trajs = {b: simulate(VehicleConfig(bank_deg=b), EntryConditions()) for b in BANKS}
    res: dict = {"assumptions": tps.PROPERTY_STATUS, "baseline": {}, "sweep": {}, "checks": {}}
    res["trajectory"] = {
        str(b): {"peak_q_MW_m2": t.peak()["peak_q_MW_m2"], "radiative_equilibrium_peak_K": t.peak()["peak_t_wall_K"],
                 "t_peak_q_s": float(t.t[int(np.argmax(t.q_conv))]), "t_end_s": float(t.t[-1])}
        for b, t in trajs.items()
    }

    walls = {}
    for b in BANKS:
        for back in BACKS:
            for hw in (False, True):
                for tile in TILES_CM:
                    w, tr = tps.run_case(b, tile / 100.0, back, hw, traj=trajs[b])
                    key = f"bank{b:g}_{back}_{'hot' if hw else 'cold'}wall_tile{tile:g}cm"
                    res["sweep"][key] = summarise(w, tr)
                    if tile == 4.0:
                        res["baseline"][key] = res["sweep"][key]
                    walls[key] = w

    # tile lost: bare 304L skin, same trajectory
    for b in BANKS:
        for back in BACKS:
            w, tr = tps.run_case(b, 0.0, back, True, traj=trajs[b], bare=True)
            key = f"bank{b:g}_{back}_hotwall_bare"
            res["sweep"][key] = summarise(w, tr)
            walls[key] = w

    # time-step check on one case (4 cm, bank 0, adiabatic, hot wall)
    w1, tr = tps.run_case(0.0, 0.04, "adiabatic", True, dt=1.0, traj=trajs[0.0])
    w2, _ = tps.run_case(0.0, 0.04, "adiabatic", True, dt=0.5, traj=trajs[0.0])
    res["checks"]["dt_1_vs_0p5"] = {
        "peak_surface_K": [float(w1.T_surf.max()), float(w2.T_surf.max())],
        "peak_skin_mean_K": [float(w1.layer_mean(w1.skin).max()), float(w2.layer_mean(w2.skin).max())],
    }
    res["checks"]["contraction_293_to_90K_assumed_percent"] = [100 * c for c in tps.CONTRACTION_293_TO_90K_ASSUMED]
    res["checks"]["hull_diameter_shrink_mm_assumed"] = [c * 9.0 * 1e3 for c in tps.CONTRACTION_293_TO_90K_ASSUMED]
    res["checks"]["sensitization_range_K_assumed"] = list(tps.SENSITIZATION_RANGE_K)
    res["checks"]["ccurves_assumed"] = {"304": tps.CCURVE_304, "304L": tps.CCURVE_304L}

    with open(os.path.join(a.outdir, "tps_results.json"), "w") as f:
        json.dump(res, f, indent=2)

    # ---- figure 1: temperature histories, thick and thin tile
    fig, axs = plt.subplots(1, 2, figsize=(11, 4), sharey=False)
    for ax, tile in zip(axs, (4.0, 0.5)):
        w = walls[f"bank0_adiabatic_hotwall_tile{tile:g}cm"]
        tr = trajs[0.0]
        ax.plot(tr.t, tr.t_wall, "k:", label="radiative equilibrium (cold-wall q)")
        ax.plot(w.t, w.T_surf, label="tile surface")
        ax.plot(w.t, w.layer_face(0, "last"), label="tile bond line")
        ax.plot(w.t, w.layer_mean(w.skin), label="steel skin (mean)")
        ax.axhspan(*tps.SENSITIZATION_RANGE_K, color="0.9", label="sensitization range (assumed)")
        ax.set_xlabel("time since entry interface [s]")
        ax.set_ylabel("temperature [K]")
        ax.set_title(f"{tile:g} cm tile, bank 0, adiabatic back, hot-wall q")
        ax.set_xlim(0, 6000)
    axs[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "tps_temperatures.png"), dpi=150)
    plt.close(fig)

    # ---- figure 2: sensitivity
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    for b in BANKS:
        for back, ls in (("adiabatic", "-"), ("fixed", "--")):
            ys = [res["sweep"][f"bank{b:g}_{back}_hotwall_tile{t:g}cm"] for t in TILES_CM]
            lab = f"bank {b:g} deg, {'adiabatic' if back == 'adiabatic' else 'back held 100 K'}"
            axs[0].plot(TILES_CM, [y["peak_skin_mean_K"] for y in ys], ls, marker="o", label=lab)
            axs[1].plot(TILES_CM, [max(y["scheil_304"], 1e-12) for y in ys], ls, marker="o", label=lab)
    axs[0].axhspan(*tps.SENSITIZATION_RANGE_K, color="0.9")
    axs[0].axhline(res["sweep"]["bank0_adiabatic_hotwall_bare"]["peak_skin_mean_K"], color="r", lw=0.8,
                   label="tile lost, bank 0, adiabatic")
    axs[0].set_ylabel("peak steel skin mean temperature [K]")
    axs[1].set_ylabel("Scheil sum, assumed 304 C-curve")
    axs[1].set_yscale("log")
    axs[1].axhline(1.0, color="k", lw=0.8)
    for ax in axs:
        ax.set_xlabel("tile thickness [cm]")
        ax.set_xscale("log")
    axs[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "tps_sensitivity.png"), dpi=150)
    plt.close(fig)
    print("wrote", os.path.join(a.outdir, "tps_results.json"))


if __name__ == "__main__":
    main()
