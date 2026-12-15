"""
Position change for the holding groin (no trapping, full-length block on BRIE's diffusion at the face), 1996-2009.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/waves/HAT_groin_hold_figure.py

Hannah, 2026-12-15: "show me the position change plot when the runs finish". Top: whole island. Bottom: GIS 1-20.
Groin off, the fillet spread (0.75; trap 1/2 1/3 1/6, loss 0 1/2 1/2) and hold 0.7 / 0.85 (barrier mode, notrap,
bypass length 2000 m so the block never ramps down). Hs 3.0, high-angle 0.49, asymmetry 0.55. Unsmoothed: model per
domain, CoastSat domain medians. Writes figures/groin_hold_1996_2009.png and tables/groin_hold_1996_2009.csv.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-15
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import HAT_groin_difference_figure as F  # noqa: E402

C = F.CELL
G = np.arange(1, 91)
RUNS = [("Groin off", f"nogroin/{C}", "#fdc38d", 2.6),
        ("Fillet spread 0.75", "groinspread96/f0p5-0p333-0p167_l0-0p5-0p5", "#d94801", 2.6),
        ("Hold 70%", f"barrier/{C}_g0p7_L2000_R300_notrap", "#41ab5d", 2.0),
        ("Hold 85%", f"barrier/{C}_g0p85_L2000_R300_notrap", "#4a1486", 2.0)]   # hold 1.0 stopped: face past 45 deg


def change(sub):
    rd = sorted((F.EXP / "runs" / sub).rglob("*_run_metadata.json"))[0].parent
    mc = F.solver.read_model_net_change(rd)
    return np.array([mc[i] for i in G])


def main():
    obs = F.B.coastsat()
    og = np.array([obs.get(i, np.nan) for i in G])
    runs = [(n, change(s), c, w) for n, s, c, w in RUNS]
    off = runs[0][1]
    rows = []
    fig, axs = plt.subplots(2, 1, figsize=(15, 12), layout="constrained")
    for ax, top in zip(axs, (90, 20)):
        ax.axhline(0, color="0.4", lw=1, ls="--")
        ax.axvline(5.5, color="#c1121f", ls=":", lw=1.8, label="Groin")
        ax.plot(G, og, color="#6baed6", lw=3.2, label="CoastSat (domain median)")
        for n, p, c, w in runs:
            ax.plot(G, p, color=c, lw=w, label=n)
        ax.set_xlim(0.5, top + 0.5)
        ax.set_xlabel("GIS domain (south → north)", fontsize=12)
        ax.set_ylabel("Shoreline position change (m)", fontsize=12)
        ax.grid(alpha=.3)
    axs[0].set_title("Whole island", loc="left", fontsize=13)
    axs[1].set_title("Buxton, GIS 1–20", loc="left", fontsize=13)
    axs[1].set_xticks(range(1, 21))
    for n, p, _, _ in runs:
        e = p - og
        rows.append(dict(run=n, rmse_gis1_8=np.sqrt(np.nanmean(e[:8] ** 2)), rmse_gis1_16=np.sqrt(np.nanmean(e[:16] ** 2)),
                         rmse_gis1_90=np.sqrt(np.nanmean(e ** 2)), sand_vs_off_m=p.sum() - off.sum(),
                         max_diff_gis21_90=np.abs(p - off)[20:].max(),
                         **{f"d{g}": p[g - 1] for g in range(1, 14)}))
    h, lab = axs[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="outside lower center", ncol=4, fontsize=12, frameon=False)
    fig.suptitle("Shoreline position change, 1996–2009: holding groin against the fillet spread",
                 x=.01, ha="left", fontsize=15, fontweight="bold")
    out = F.EXP / "figures" / "groin_hold_1996_2009.png"
    fig.savefig(out, dpi=130, facecolor="white", bbox_inches="tight")
    t = pd.DataFrame(rows)
    t.to_csv(F.EXP / "tables" / "groin_hold_1996_2009.csv", index=False)
    print("CoastSat GIS 1-13", np.round(og[:13], 1))
    print(t.round(1).to_string(index=False))
    print(out)


if __name__ == "__main__":
    main()
