"""
Groin on minus groin off, per GIS domain near Buxton, against what CoastSat says the groin needs to do.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/waves/HAT_groin_difference_figure.py

Hannah, 2026-12-11: a groin should flip the sign over ~3 domains each side. Hs 3.0, high-angle 0.49, asymmetry 0.55,
1996-2009. "Needed" = CoastSat minus groin off. Writes figures/groin_difference_on_minus_off.png.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-11
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

_HAT = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT))
sys.path.insert(0, str(_HAT / "input_prep" / "7-source-sink" / "2-calibrate"))
sys.path.insert(0, str(_HAT / "hatteras_ms" / "experiments" / "storms"))
import be_edge_domain_solve as solver  # noqa: E402
import HAT_beach_slope_sensitivity as B  # noqa: E402
from hatteras_paths import WORKSPACE  # noqa: E402

EXP = WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-10-wave-grid-on-C"
CELL = "Hs3_asym0p55_ahf0p49"
G = np.arange(1, 17)
RUNS = {"Drift 1.0, fillet on GIS 6 only": ("groinfit_nocheck", f"{CELL}_g1", "#33a02c", "--"),
        "Drift 1.0, fillet 1/2, 1/3, 1/6 on GIS 6-8": ("groinwide", f"{CELL}_g1_t0p5-0p333-0p167", "#33a02c", "-"),
        "Drift 1.0, fillet even on GIS 6-8": ("groinwide", f"{CELL}_g1_t0p333-0p333-0p334", "#6a3d9a", "-"),
        "Drift 0.6, fillet 1/2, 1/3, 1/6 on GIS 6-8": ("groinwide", f"{CELL}_g0p6_t0p5-0p333-0p167", "#b2df8a", "-"),
        "Barrier 1.0, 1 groin": ("barrier", f"{CELL}_g1_L400_R300", "#ff7f00", ":")}


def change(sub, name):
    rd = sorted((EXP / "runs" / sub / name).rglob("*_run_metadata.json"))[0].parent
    mc = solver.read_model_net_change(rd)
    return np.array([mc[i] for i in G])


def main():
    off = change("nogroin", CELL)
    obs = B.coastsat()
    need = np.array([obs.get(i, np.nan) for i in G]) - off
    fig, ax = plt.subplots(figsize=(11, 6), layout="constrained")
    ax.axhline(0, color="0.3", lw=1)
    ax.axvline(5.5, color="#c1121f", ls=":", lw=1.5)
    ax.plot(G, need, color="#1f78b4", lw=2.5, marker="s", ms=7, label="Needed: CoastSat − groin off")
    for lab, (sub, name, col, ls) in RUNS.items():
        d = change(sub, name) - off
        ax.plot(G, d, color=col, ls=ls, lw=2.2, marker="o", ms=6, label=lab)
        print(lab, np.round(d, 0), "S", round(d[:5].sum()), "N", round(d[5:8].sum()), "up", round(d[8:14].sum()))
    print("needed", np.round(need, 0))
    ax.set_xticks(G)
    ax.set_xlabel("GIS domain (south → north)")
    ax.set_ylabel("Groin on − groin off, 1996–2009 (m, + = seaward)")
    ax.set_title("What the groin changes near Buxton, against what CoastSat says it should change",
                 loc="left", fontsize=13, fontweight="bold")
    ax.annotate("groin", (5.5, 1), xycoords=("data", "axes fraction"), xytext=(4, -14),
                textcoords="offset points", color="#c1121f", fontsize=10)
    ax.grid(alpha=.3)
    ax.legend(fontsize=10, loc="upper right")
    fig.text(.01, -.03, "Hs 3.0, high-angle 0.49, asymmetry 0.55. Groin sits between GIS 5 and 6; drift is from the "
             "north, so north = updrift.", fontsize=9.5, color="0.35")
    out = EXP / "figures" / "groin_difference_on_minus_off.png"
    fig.savefig(out, dpi=140, facecolor="white", bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
