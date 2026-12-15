"""
The fillet-spread groin with GIS 6's loss shared out to GIS 9, to close the ~20 m updrift gap, 1996-2009.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/waves/HAT_groin_longer_fillet.py run
    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/waves/HAT_groin_longer_fillet.py score

Hannah, 2026-12-15: "the current design overall does ok I am just trying to reduce the ~20m gap updrift". Trapped sand
stays 1/2, 1/3, 1/6 on GIS 6, 7, 8. cascade/groin.py shares the loss across the face over GIS 6-8 only, so the child
process patches GroinManager._apply_spread to take all of it from GIS 7, 8, 9 in the shares of GROIN_LOSS_BEYOND;
groin.py is not edited. The run's own metadata therefore still lists spread_weights 0, 1/2, 1/2: the true shares are
in groin_loss_shares.json beside it. Shares were screened in an offline replay of BRIE's step first (tuned on this
window). Hs 3.0, high-angle 0.49, asymmetry 0.55; sand-balance check skipped, as in the other fillet runs.
Runs to runs/groinlonger/; writes figures/groin_longer_fillet.png and tables/groin_longer_fillet.csv.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-15
"""
from __future__ import annotations

import json
import os
import runpy
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

# name: (folder, strength, loss shares on GIS 7, 8, 9, colour)
CASES = {"Strength 0.85, loss on GIS 7–8": ("s0p85_l1-1-0", 0.85, (0.5, 0.5, 0.0), "#41ab5d"),
         "Strength 0.75, loss tapered to GIS 9": ("s0p75_l3-2-1", 0.75, (1 / 2, 1 / 3, 1 / 6), "#c51b8a"),
         "Strength 0.80, loss tapered to GIS 9": ("s0p8_l3-2-1", 0.80, (1 / 2, 1 / 3, 1 / 6), "#4a1486"),
         "Strength 0.80, loss 0.4, 0.4, 0.2 to GIS 9": ("s0p8_l2-2-1", 0.80, (0.4, 0.4, 0.2), "#e6ab02")}


def child():
    """The unchanged runner, with the loss taken from the three domains beyond the updrift pad."""
    from cascade.groin import GroinManager
    shares = json.loads(os.environ["GROIN_LOSS_BEYOND"])
    assert len(shares) == 3 and abs(sum(shares) - 1) < 1e-9

    def apply_spread(self, dx_m, spread_loss_m):
        if spread_loss_m == 0.0:
            return
        pad, step = self._spread_pads[0], self._spread_pads[1] - self._spread_pads[0]
        dx_m[pad] -= spread_loss_m
        for k, w in enumerate(shares, start=1):
            dx_m[pad + step * k] += w * spread_loss_m

    GroinManager._apply_spread = apply_spread
    hindcast = Path(os.environ["GROIN_REAL_HINDCAST"])
    os.chdir(hindcast.parent)
    sys.path.insert(0, str(hindcast.parent))
    sys.argv = [str(hindcast)]
    runpy.run_path(str(hindcast), run_name="__main__")


def run():
    import HAT_wave_grid_on_C as W
    os.environ["GROIN_REAL_HINDCAST"] = str(W.HINDCAST)
    W.HINDCAST = Path(__file__).resolve()
    e = W.ends_for(3.0)

    def go(case):
        folder, s, shares, _ = case
        rd = W.launch(f"groinlonger/{folder}", "edgeBE", 3.0, 0.55, 0.49, f"1={e[0]:.4f},90={e[1]:.4f}",
                      {"HAT_GROIN_STRENGTH": repr(s), "HAT_GROIN_TRAP_WEIGHTS": "0.5,0.333,0.167",
                       "HAT_GROIN_SPREAD_WEIGHTS": "0,0.5,0.5", "CASCADE_GROIN_SKIP_SAND_CHECK": "1",
                       "GROIN_LOSS_BEYOND": json.dumps(shares)})
        (rd / "groin_loss_shares.json").write_text(json.dumps({"loss_shares_gis7_8_9": shares, "strength": s}))

    with ThreadPoolExecutor(4) as ex:
        list(ex.map(go, CASES.values()))


def score():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    import HAT_groin_difference_figure as F
    g90 = np.arange(1, 91)

    def change(sub):
        rd = sorted((F.EXP / "runs" / sub).rglob("*_run_metadata.json"))[0].parent
        mc = F.solver.read_model_net_change(rd)
        return np.array([mc[i] for i in g90])

    obs = F.B.coastsat()
    og = np.array([obs.get(i, np.nan) for i in g90])
    runs = [("Groin off", change(f"nogroin/{F.CELL}"), "#fdc38d"),
            ("Current: strength 0.75, loss on GIS 7–8", change("groinspread96/f0p5-0p333-0p167_l0-0p5-0p5"), "#d94801")]
    runs += [(n, change(f"groinlonger/{c[0]}"), c[3]) for n, c in CASES.items()]
    off, rows = runs[0][1], []
    fig, axs = plt.subplots(2, 1, figsize=(15, 12), layout="constrained")
    for ax, top, title in zip(axs, (90, 20), ("Whole island", "Buxton, GIS 1–20")):
        ax.axhline(0, color="0.4", lw=1, ls="--")
        ax.axvline(5.5, color="#c1121f", ls=":", lw=1.8, label="Groin")
        ax.plot(g90, og, color="#6baed6", lw=3.4, label="CoastSat (domain median)")
        for n, p, c in runs:
            ax.plot(g90, p, color=c, lw=2.2, label=n)
        ax.set(xlim=(0.5, top + 0.5), xlabel="GIS domain (south → north)", ylabel="Shoreline position change (m)")
        ax.set_title(title, loc="left", fontsize=13)
        ax.grid(alpha=.3)
    axs[1].set_xticks(range(1, 21))
    for n, p, _ in runs:
        e = p - og
        rows.append(dict(run=n, gap_gis6_8=e[5:8].mean(), rmse_gis1_8=np.sqrt(np.nanmean(e[:8] ** 2)),
                         rmse_gis1_16=np.sqrt(np.nanmean(e[:16] ** 2)), sand_vs_off_m=p.sum() - off.sum(),
                         max_diff_gis21_90=np.abs(p - off)[20:].max(), **{f"d{g}": p[g - 1] for g in range(1, 14)}))
    h, lab = axs[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="outside lower center", ncol=3, fontsize=11.5, frameon=False)
    fig.suptitle("Shoreline position change, 1996–2009: closing the updrift gap", x=.01, ha="left", fontsize=15,
                 fontweight="bold")
    out = F.EXP / "figures" / "groin_longer_fillet.png"
    fig.savefig(out, dpi=130, facecolor="white", bbox_inches="tight")
    t = pd.DataFrame(rows)
    t.to_csv(F.EXP / "tables" / "groin_longer_fillet.csv", index=False)
    print("CoastSat GIS 1-13", np.round(og[:13], 1))
    print(t.round(1).to_string(index=False))
    print(out)


if __name__ == "__main__":
    if "GROIN_LOSS_BEYOND" in os.environ:
        child()
    elif sys.argv[1:] == ["run"]:
        run()
    else:
        score()
