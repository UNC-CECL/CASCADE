"""
Shoreline position change per domain, C (the new default) against Barrier3D's default C1/C2 and CoastSat, both periods.

    python scripts/real-world-cases/Hatteras/input_prep/13-barrier3d-parameters/1-dune-loss-c1c2/3-model-tests/HAT_c1c2_position_change_figure.py

Hannah, 2026-12-10: "Can you show me the shoreline position change between C and the default?". Same runs as
HAT_c1c2_A_vs_C_figure.py. Model per domain, CoastSat domain medians, unsmoothed; NCDOT hot spots in orange.
Writes c1c2-validation/figures/c1c2_position_change_C_vs_default.png.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-10
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import HAT_c1c2_A_vs_C_figure as F  # noqa: E402

V, B = F.V, F.B
SHOW = ("default", "C")
# -----------------------------------------------------------------------------


def load(start):
    runs = F.RUNS[start]
    B.run_folder = lambda n: runs[n][0]
    B.log_file = lambda n: runs[n][1]
    B.START, B.STORM_YEARS = start, V.STORM_YEARS[start]
    obs = V.coastsat(start)
    out = {}
    for k in SHOW:
        row, dom = B.one_run(0, k, obs)
        out[k] = (row, pd.DataFrame(dom).set_index("gis"))
    return obs, out


def main():
    fig, axs = plt.subplots(2, 1, figsize=(15, 9), layout="constrained")
    for ax, start in zip(axs, (1996, 2009)):
        obs, res = load(start)
        g = np.arange(1, 91)
        for name, (lo, hi) in B.HOTSPOTS.items():
            ax.axvspan(lo - .5, hi + .5, color=B.HOTSPOT_C, alpha=.10, lw=0)
            ax.text((lo + hi) / 2, 1.0, name, transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                    color=B.HOTSPOT_C, fontsize=9.5, fontweight="bold")
        ax.axhline(0, color="0.6", lw=.8)
        ax.plot(list(obs), list(obs.values()), "s", color="k", ms=4.5, label="CoastSat (domain median)", zorder=5)
        for k in SHOW:
            row, dom = res[k]
            ax.plot(g, dom.position_change_m.reindex(g), F.LS[k], color=F.COL[k], lw=2.2 if k == "C" else 1.8,
                    marker="o", ms=3, label=f"{F.LAB[k]}: RMSE {row['pos_rmse_island']:.1f} m")
        d = res["C"][1].position_change_m - res["default"][1].position_change_m
        per = f"{start}–{V.PERIOD_END[start]}"
        ax.set_title(f"({'ab'[start == 2009]}) {per}" + (" (fitted period)" if start == 1996 else " (test period)")
                     + f": C minus default, island mean {d.mean():+.1f} m, range {d.min():+.0f} to {d.max():+.0f} m",
                     loc="left", fontsize=11, pad=16)
        ax.set_xlim(.5, 90.5)
        ax.set_ylabel(f"Shoreline position change\n{per} (m; + seaward)")
        ax.grid(alpha=.3)
        ax.legend(fontsize=9, loc="lower right", ncol=3)
        print(f"{per}: RMSE default {res['default'][0]['pos_rmse_island']:.1f}, C {res['C'][0]['pos_rmse_island']:.1f}; "
              f"C - default mean {d.mean():+.1f} m; hot spots: " +
              ", ".join(f"{n} {d.loc[lo:hi].mean():+.1f}" for n, (lo, hi) in B.HOTSPOTS.items()))
    axs[1].set_xlabel("Model domain (D1–90, south to north; 500 m each)")
    fig.suptitle("Shoreline position change: dune-lowering rule C against Barrier3D's default C1/C2, and CoastSat",
                 fontsize=13, fontweight="bold", x=.01, ha="left")
    fig.text(.01, -.015, "Model per domain, CoastSat domain medians, unsmoothed. 1996–2009: crest start, NC-12 relocated "
             "1999, Buxton ridge maintained; 2009–2025: 2009 window-crest dunes. Dune collision off, beach slope 0.06.",
             fontsize=8.5, color="0.35")
    out = V.ST / "figures" / "c1c2_position_change_C_vs_default.png"
    fig.savefig(out, dpi=200, facecolor="white", bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
