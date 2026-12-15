#!/usr/bin/env python3
"""
One figure for both halves of the stress test of the current groin design.

    python stress_figure.py   ->  figures/stress_current_design.png on the workspace twin

Top: the straight-coast rig at Buxton's angles (-30 to -5 deg), worst sand error over 100 years against strength and
against each wave setting. Bottom: the full model at Buxton, 1996-2009: fit, sand made and groin face angle, one change
at a time from the current design. Reads tables/rig_runs.csv (rig_stress.py) and tables/full_model.csv
(full_model_stress.py).

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-15
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(next(p for p in HERE.parents if (p / "hatteras_paths.py").exists())))
from hatteras_paths import workspace_twin  # noqa: E402

BASE = dict(ahf=0.49, asym=0.55, Hs=3.0)
NAMES = dict(ahf="High-angle fraction", asym="Wave asymmetry", Hs="Wave height Hs (m)")
GREEN, RED, BLUE, ORANGE = "#41ab5d", "#d7301f", "#2171b5", "#d94801"


def main():
    out = workspace_twin(HERE)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    rig, full = pd.read_csv(out / "tables" / "rig_runs.csv"), pd.read_csv(out / "tables" / "full_model.csv")
    rig = rig[rig.theta0.between(-30, -5) & (rig.design == "current")].assign(err=lambda d: d.net_vs_nogroin_m.abs())
    fig, axs = plt.subplots(2, 4, figsize=(21, 10.5), layout="constrained")

    base = rig[(rig.family == "strength") & (rig.strength == 0.8)].err.max()
    s = rig[(rig.family == "strength") & (rig.strength > 0)].groupby("strength").err.max()
    panels = [("Groin strength", s, 0.8)]
    for p, label in NAMES.items():
        w = rig[(rig.family == "waves") & rig.case.str.startswith(p + "=")]
        w = w.assign(v=w.case.str.split("=").str[1].astype(float)).groupby("v").err.max()
        w[BASE[p]] = base
        panels.append((label, w.sort_index(), BASE[p]))
    for ax, (label, y, now) in zip(axs[0], panels):
        ax.axvline(now, color=ORANGE, lw=9, alpha=.25)
        ax.plot(y.index, y.clip(lower=1), color=BLUE, marker="o", lw=2.2)
        ax.axhline(100, color=RED, ls="--", lw=1.3)
        ax.set(yscale="log", ylim=(1, 2e5), xlabel=label)
        ax.grid(alpha=.3)
    axs[0, 0].set_ylabel("Worst sand made or lost in 100 years\n(m of summed shoreline, log scale)")
    axs[0, 0].set_title("Idealized coast at Buxton's angles (band: current design; dashed: 100 m)", loc="left", fontsize=12)

    full = full.assign(label=[("CURRENT  " if k == 0 else "") + f"s {r.strength:g}, {r.asym:g} / {r.ahf:g}"
                              for k, r in enumerate(full.itertuples())])
    y = np.arange(len(full))[::-1]
    colour = [ORANGE if k == 0 else "#9ecae1" for k in range(len(full))]
    cols = [("rmse1_8", "Fit: RMSE GIS 1–8 (m)", None), ("sand_vs_off", "Sand made vs groin off (m)", None),
            ("face_max", "Steepest groin face (°)", 45), ("sand_check_fails", "Years the sand check would fail (of 13)", None)]
    for ax, (c, label, limit) in zip(axs[1], cols):
        ax.barh(y, full[c], color=colour)
        for yy, v in zip(y, full[c]):
            if np.isfinite(v):
                ax.text(v, yy, f" {v:.0f}", va="center", ha="left" if v >= 0 else "right", fontsize=9)
        if limit:
            ax.axvline(limit, color=RED, ls="--", lw=1.3)
        ax.axvline(0, color="0.4", lw=.8)
        ax.set_xlabel(label)
        ax.set_yticks(y, full.label if ax is axs[1, 0] else [])
        ax.margins(x=.12)
    axs[1, 0].set_title("Full model at Buxton, 1996–2009 (strength, asymmetry / high-angle)", loc="left", fontsize=12)
    fig.suptitle("Stress test of the current groin design (strength 0.80, loss tapered to GIS 9)", x=.01, ha="left",
                 fontsize=16, fontweight="bold")
    path = out / "figures" / "stress_current_design.png"
    fig.savefig(path, dpi=125, facecolor="white", bbox_inches="tight")
    print(path)


if __name__ == "__main__":
    main()
