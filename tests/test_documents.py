"""The tables in the write-ups against the committed results they quote."""
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
ANALYSIS = (ROOT / "ANALYSIS.md").read_text(encoding="utf-8")
TPS = (ROOT / "ANALYSIS_tps.md").read_text(encoding="utf-8")


def load(name):
    return json.loads((ROOT / "docs" / name).read_text(encoding="utf-8"))


def row(text, start, nth=0):
    """Numbers in the nth table row that opens with `start`, after its first cell."""
    rows = [ln for ln in text.splitlines() if ln.startswith(f"| {start}")]
    cells = rows[nth].strip().strip("|").split("|")[1:]
    text = " ".join(cells).replace(",", "").replace("−", "-").replace("–", " ")
    return [float(x) for x in re.findall(r"[-+]?\d+\.?\d*", re.sub(r"m²|m/s", "", text))]


def agree(printed, exact):
    """Printed value equals the exact one to the digits it is given with (half a unit, plus rounding)."""
    decimals = len(f"{printed}".split(".")[1]) if printed != int(printed) else 0
    return abs(printed - exact) <= 0.5001 * 10 ** -decimals


@pytest.mark.parametrize("bank", [0, 30, 60])
def test_trajectory_table(bank):
    r = next(b for b in load("analysis_results.json")["bank_sweep"] if b["bank_deg"] == bank)
    got = row(ANALYSIS, f"{bank}° |")
    want = [r[k] for k in ("peak_q_MW_m2", "alt_at_peak_q_km", "v_at_peak_q_km_s", "peak_t_wall_K",
                           "peak_g", "alt_at_peak_g_km")]
    assert all(map(agree, got, want)), (got, want)


@pytest.mark.parametrize("label, name", [
    ("Entry speed", "v0"), ("Mass |", "mass"), ("L/D", "lift_to_drag"), ("C_D", "cd"),
    ("Reference area", "ref_area"), ("Entry angle", "gamma0_deg"), ("Sweep exponent", "sweep_exponent"),
])
def test_trajectory_sensitivity_table(label, name):
    runs = {k: v for k, v in load("sensitivity_results.json")["trajectory"].items() if k.startswith(f"{name}=")}
    low, high = runs.values()
    got = row(ANALYSIS, label)[-4:]
    want = [low["peak_q_MW_m2"], high["peak_q_MW_m2"], low["peak_t_wall_K"], high["peak_t_wall_K"]]
    assert all(map(agree, got, want)), (got, want)


@pytest.mark.parametrize("grid", ["coarse", "medium", "fine"])
def test_cfd_tables(grid):
    r = load("cfd_results.json")["runs"][grid]
    got = row(ANALYSIS, f"{grid.capitalize()} |")
    want = [r["cells"], r["iterations"], r["rms_rho0"], r["wall_heat_change_last_1000_percent"],
            r["standoff_m"]["half_temperature_rise"], r["q_stagnation_MW_m2"]]
    # the row prints four decimals for q_w, so 0.1580 comes back as 0.158: compare it at four
    assert all(map(agree, got[:-1], want[:-1])), (got, want)
    assert got[-1] == pytest.approx(want[-1], abs=5.1e-5)
    assert row(ANALYSIS, f"{grid.capitalize()} q_w") == pytest.approx(list(r["q_wall_MW_m2"].values()), abs=5.1e-5)


@pytest.mark.parametrize("label, group, run", [
    ("HEG coarse, seeded at 12 mm", "runs", "coarse"),
    ("HEG coarse, seeded at 7 mm", "other_runs", "coarse, seeded at 7 mm"),
    ("HEG medium |", "runs", "medium"),
    ("HEG medium, second order", "other_runs", "medium, second order"),
])
def test_heg_table(label, group, run):
    r = load("heg_results.json")[group][run]
    want = [r["cells"], r["iterations"], r["rms_rho0"], r["wall_heat_change_last_1000_percent"],
            1e3 * r["standoff_m"]["half_temperature_rise"], r["q_stagnation_MW_m2"], r["p_stagnation_kPa"]]
    tolerance = (0, 0, 5.1e-3, 5.1e-3, 5.1e-3, 5.1e-3, 0.051)
    for got, exact, tol in zip(row(ANALYSIS, label), want, tolerance):
        assert abs(got - exact) <= tol, (label, got, exact)


def test_cfd_checks_table():
    runs = load("cfd_results.json")["runs"].values()
    for label, get in (
        ("Mass flow across the layer", lambda r: r["mass_flow_ratio"]["15"]),
        ("The same at 90°", lambda r: r["mass_flow_ratio"]["90"]),
    ):
        assert row(ANALYSIS, label)[-3:] == pytest.approx([get(r) for r in runs], abs=5.1e-4)
    for label, key in (("Standoff (half density rise) over Hornung", "2.14e(1+e/2)"),
                       ("Standoff (half density rise) over his", "2.32e")):
        assert row(ANALYSIS, label)[-3:] == pytest.approx(
            [r["standoff_over_hornung"][key] for r in runs], abs=5.1e-3)


@pytest.mark.parametrize("label, names", [
    ("Base", ["base"]), ("Heating × 0.82", ["heating x0.82"]),
    ("Emissivity 0.3 / 0.8", ["emissivity 0.3", "emissivity 0.8"]),
    ("Skin 3 mm / 5 mm", ["skin 3 mm", "skin 5 mm"]),
    ("Emissivity 0.9, already", ["emissivity 0.9, already oxidized"]),
    ("316L oxidizing, 3G", ["316L oxidizing, 3G, 300 Pa"]),
    ("316L oxidizing, 6G", ["316L oxidizing, 6G, 2000 Pa"]),
    ("316L oxidizing, 10G", ["316L oxidizing, 10G, 300 Pa"]),
    ("316L oxidizing, 4G", ["316L oxidizing, 4G"]),
    ("10G scaled to 304L", ["10G scaled to 304L"]),
    ("Emissivity 0.37, clean", ["emissivity 0.37, clean 304L"]),
    ("Steel c −10 % / +10 %", ["steel c -10 %", "steel c +10 %"]),
])
def test_bare_skin_sensitivity_table(label, names):
    runs = [load("sensitivity_results.json")["bare_skin"][n] for n in names]
    got = row(TPS, label, nth=1 if label.startswith(("Base", "Heating", "Steel")) else 0)
    want = [r[k] for k in runs[0] for r in runs]
    assert len(got) == len(want)
    for g, w in zip(got, want):
        assert abs(g - w) <= (0.51 if g > 10 else 0.0051), (label, got, want)


def test_tile_thickness_table():
    sweep = load("tps_results.json")["sweep"]
    for cm in ("0.2", "0.5", "1", "2", "4", "6"):
        r0, r60 = (sweep[f"bank{b}_adiabatic_hotwall_tile{cm}cm"] for b in (0, 60))
        want = [r[k] for k in ("peak_bondline_K", "peak_skin_mean_K", "t_peak_skin_s") for r in (r0, r60)]
        assert row(TPS, f"{cm} cm |") == pytest.approx(want, abs=0.51)
