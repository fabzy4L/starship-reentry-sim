"""How much the reported numbers move across the assumed ranges, one input at a time.

Writes docs/sensitivity_results.json and prints the tables used in ANALYSIS.md and
ANALYSIS_tps.md. Every range is an assumption unless its note gives a source. One-at-a-time runs
show which input matters; they are not an uncertainty estimate, because the inputs are not
independent and their distributions are unknown.
"""
from __future__ import annotations

import argparse
import json
import math
import warnings
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import partial
from pathlib import Path

import numpy as np

from reentry import tps
from reentry.correlations import radiative_equilibrium_temp
from reentry.trajectory import EntryConditions, VehicleConfig, simulate

TRAJECTORY = {  # input: (low, high)
    "mass": (100e3, 160e3),
    "cd": (1.1, 1.5),
    "ref_area": (350.0, 450.0),
    "lift_to_drag": (0.15, 0.35),
    "v0": (7400.0, 7800.0),
    "gamma0_deg": (-1.6, -1.0),
    "emissivity": (0.80, 0.90),
    "sweep_exponent": (1.1, 1.5),  # correlations.swept_cylinder: 1.1-1.5 by source; base 1.5
}


def trajectory_case(name: str | None = None, value: float | None = None) -> dict:
    veh, ec, n = VehicleConfig(), EntryConditions(), 1.5
    if name == "sweep_exponent":
        n = value
    elif name in ("v0", "gamma0_deg"):
        ec = replace(ec, **{name: value})
    elif name:
        veh = replace(veh, **{name: value})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        r = simulate(veh, ec)
    p = r.peak()
    q = p["peak_q_MW_m2"] * math.cos(math.radians(90 - veh.alpha_deg)) ** (n - 1.5)
    return {"peak_q_MW_m2": q, "peak_t_wall_K": radiative_equilibrium_temp(q * 1e6, veh.emissivity),
            "peak_g": p["peak_g"], "reached_10_km": r.reached_h_end}


def scaled(mat: tps.Material, k: float = 1.0, c: float = 1.0, rho: float | None = None) -> tps.Material:
    return replace(mat, k0=mat.k0 * k, k1=mat.k1 * k, k3=mat.k3 * k, c0=mat.c0 * c, c1=mat.c1 * c,
                   rho=rho or mat.rho)


def stack(tile=tps.TILE, felt=tps.FELT, steel=tps.STEEL_304L, skin_m=0.004, fine=1) -> list[tps.Layer]:
    base = tps.default_stack(0.04, skin_m=skin_m)
    return [replace(layer, mat=m, n=layer.n * fine) for layer, m in zip(base, (tile, felt, steel))]


# Tile in place, 4 cm, bank 0, adiabatic back, hot-wall heating
TILED = {
    "base": {},
    "tile k x0.5": {"layers": stack(tile=scaled(tps.TILE, k=0.5))},
    "tile k x2": {"layers": stack(tile=scaled(tps.TILE, k=2.0))},
    "tile density 350 kg/m3": {"layers": stack(tile=scaled(tps.TILE, rho=350.0))},
    "tile c -20 %": {"layers": stack(tile=scaled(tps.TILE, c=0.8))},
    "tile c +20 %": {"layers": stack(tile=scaled(tps.TILE, c=1.2))},
    "felt k 0.05": {"layers": stack(felt=scaled(tps.FELT, k=0.5))},
    "felt k 0.3": {"layers": stack(felt=scaled(tps.FELT, k=3.0))},
    "steel c -10 %": {"layers": stack(steel=scaled(tps.STEEL_304L, c=0.9))},
    "steel c +10 %": {"layers": stack(steel=scaled(tps.STEEL_304L, c=1.1))},
    "heating x0.82": {"q_scale": 0.82},
    "cells halved": {"layers": stack(fine=2)},
}


# Total hemispherical emissivity of 316L while it oxidizes in low-pressure air, against temperature [K].
# L. Barka, doctoral thesis, Perpignan 2018 (HAL tel-02052241), Table 5.15 (printed p. 154), read from
# the page. The author gives 5 % precision. Table 5.16 lists 4G at 2000 Pa, Table 5.15 at 300 Pa.
# 10G was cooled from 1280 to 1251 K during the test and its emissivity rose from 0.42 to 0.46 while
# it cooled, so only its points at a new highest temperature are used.
EMISSIVITY_316L = {
    "3G, 300 Pa": ((1163, 1279, 1367, 1468, 1548), (0.38, 0.63, 0.70, 0.82, 0.82)),
    "6G, 2000 Pa": ((1208, 1294, 1327, 1389, 1456, 1501), (0.50, 0.67, 0.75, 0.80, 0.85, 0.83)),
    "10G, 300 Pa": ((1220, 1280, 1409, 1507, 1579), (0.36, 0.42, 0.635, 0.72, 0.77)),
    "4G": ((1159, 1179, 1204, 1285, 1494, 1564), (0.45, 0.71, 0.73, 0.82, 0.80, 0.88)),
}
# 304L over 316L, both oxidized 5 h in air at 973 K: spectral emissivity at 5 um 0.45 against 0.50
# (Cao et al. 2013, as quoted by Barka, p. 142). The only side-by-side comparison found.
RATIO_304L = 0.45 / 0.50


def oxidizing(sample: str, T_hot: float, factor: float = 1.0) -> float:
    """Emissivity at the hottest temperature reached so far; held at the end values outside the data."""
    return factor * float(np.interp(T_hot, *EMISSIVITY_316L[sample]))


def steel_only(**kw) -> list[tps.Layer]:
    return [stack(**kw)[-1]]


# Tile lost: bare 304L skin, same trajectory. 0.82 is non-catalytic over fully catalytic heating
# in one HEG computation (5.97 / 7.3, Knight et al. 2012, Fig. 13), used only as a scale.
BARE = {
    "base": {},
    "heating x0.82": {"q_scale": 0.82},
    "emissivity 0.3": {"bare_emissivity": 0.3},
    "emissivity 0.8": {"bare_emissivity": 0.8},
    "emissivity 0.9, already oxidized": {"bare_emissivity": 0.9},
    **{f"316L oxidizing, {s}": {"bare_emissivity": partial(oxidizing, s)} for s in EMISSIVITY_316L},
    "10G scaled to 304L": {"bare_emissivity": partial(oxidizing, "10G, 300 Pa", factor=RATIO_304L)},
    "emissivity 0.37, clean 304L": {"bare_emissivity": 0.37},
    "skin 3 mm": {"layers": steel_only(skin_m=0.003)},
    "skin 5 mm": {"layers": steel_only(skin_m=0.005)},
    "steel c -10 %": {"layers": steel_only(steel=scaled(tps.STEEL_304L, c=0.9))},
    "steel c +10 %": {"layers": steel_only(steel=scaled(tps.STEEL_304L, c=1.1))},
}


def tiled_case(kw: dict) -> dict:
    w, _ = tps.run_case(0.0, 0.04, hot_wall=True, **kw)
    skin = w.layer_mean(w.skin)
    return {"peak_surface_K": float(w.T_surf.max()), "peak_skin_K": float(skin.max()),
            "peak_bondline_K": float(w.layer_face(0, "last").max())}


def bare_case(kw: dict) -> dict:
    kw = dict(kw)
    layers = kw.pop("layers", None)
    if layers is None:
        w, _ = tps.run_case(0.0, hot_wall=True, bare=True, **kw)
    else:  # run_case strips the stack itself when bare, so hand it the steel with its emissivity
        w, _ = tps.run_case(0.0, hot_wall=True, bare=True, layers=layers, **kw)
    skin = w.layer_mean(w.skin)
    lo, hi = tps.SENSITIZATION_RANGE_K
    slow = {**tps.CCURVE_304, "t_nose": tps.T_NOSE_304_PUBLISHED_S}
    return {"peak_skin_K": float(skin.max()),
            "time_in_range_s": tps.time_in_range(w.t, skin, lo, hi),
            "time_in_425_900C_s": tps.time_in_range(w.t, skin, lo, 900 + 273.15),
            "scheil_304_10min_nose": tps.scheil_sum(w.t, skin, tps.ccurve(**tps.CCURVE_304)),
            "scheil_304_1h_nose": tps.scheil_sum(w.t, skin, tps.ccurve(**slow))}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outdir", default="docs")
    a = ap.parse_args()
    points = [(None, None)] + [(k, v) for k, r in TRAJECTORY.items() for v in r]
    with ProcessPoolExecutor(max_workers=4) as ex:
        traj = list(ex.map(trajectory_case, *zip(*points)))
        tiled = dict(zip(TILED, ex.map(tiled_case, TILED.values())))
        bare = dict(zip(BARE, ex.map(bare_case, BARE.values())))
    out = {"note": "one input at a time from the base case; ranges are assumptions",
           "trajectory": {"base" if k is None else f"{k}={v:g}": r for (k, v), r in zip(points, traj)},
           "tile_4cm": tiled, "bare_skin": bare}
    Path(a.outdir, "sensitivity_results.json").write_text(json.dumps(out, indent=2) + "\n")
    for part in ("trajectory", "tile_4cm", "bare_skin"):
        print(part)
        for k, r in out[part].items():
            print(f"  {k:26s}", "  ".join(f"{n}={v:.4g}" for n, v in r.items()))


if __name__ == "__main__":
    main()
