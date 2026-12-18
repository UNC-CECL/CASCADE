"""
A (C1 0.5, C2 -11.3) against C (C1 23.1, C2 1.25) and the default, both periods: dune crest through time against
the lidar (island and Buxton GIS 8-14) and the scores.

    python scripts/real-world-cases/Hatteras/input_prep/13-barrier3d-parameters/1-dune-loss-c1c2/3-model-tests/HAT_c1c2_A_vs_C_figure.py

Hannah, 2026-12-10: "I cant tell if C or A is better" -> "yes make that figure". Runs: 1996-2009 default =
7-crest-start/runs/crest_manual2, A = c1c2-validation/runs/cal1996_A_pooled, C = runs/base_C (the new default);
2009-2025 = runs/test2009_{default,A_pooled,C_gm_all}. Writes c1c2-validation/figures/c1c2_A_vs_C.png.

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
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import HAT_c1c2_validation_scores as V  # noqa: E402

B = V.B
RUNS = {
    1996: {"default": (V.OLD / "7-crest-start" / "runs" / "crest_manual2", V.OLD / "7-crest-start" / "logs" / "crest_manual2.log"),
           "A": (V.ST / "runs" / "cal1996_A_pooled", V.ST / "logs" / "cal1996_A_pooled.log"),
           "C": (V.ST / "runs" / "base_C", V.ST / "logs" / "base_C.log")},
    2009: {k: (V.ST / "runs" / f"test2009_{r}", V.ST / "logs" / f"test2009_{r}.log")
           for k, r in (("default", "default"), ("A", "A_pooled"), ("C", "C_gm_all"))},
}
LAB = {"default": "Default (8.8, 4.6)", "A": "A (0.5, −11.3), ~8% flat", "C": "C (23.1, 1.25), ~5% rising to 8%"}
COL = {"default": "0.45", "A": "#F28E2B", "C": "#2166AC"}
LS = {"default": ":", "A": "--", "C": "-"}
BUXTON = range(8, 15)
SCORES = [("crest_rmse_surveys_m", "Crest RMSE (m)", "{:.3f}"), ("skill", "Overwash skill", "{:.2f}"),
          ("false_alarm", "Overwash false alarm", "{:.2f}"), ("lrr_rmse_m_yr", "Shoreline rate RMSE (m/yr)", "{:.2f}"),
          ("pos_rmse_island", "Shoreline position RMSE (m)", "{:.1f}")]
# -----------------------------------------------------------------------------


def load(start):
    runs = RUNS[start]
    B.run_folder = lambda n: runs[n][0]
    B.log_file = lambda n: runs[n][1]
    B.START, B.STORM_YEARS = start, V.STORM_YEARS[start]
    obs = V.coastsat(start)
    sc, cr = {}, {}
    for k in runs:
        sc[k] = B.one_run(0, k, obs)[0]
        cr[k] = pd.read_csv(B.run_dir(k) / "tables" / "dune_crest_vs_lidar.csv")
    return sc, cr


def crest_panel(ax, cr, gis, title):
    first = True
    for k, c in cr.items():
        c = c[c.gis.isin(gis)]
        g = c.groupby("survey")[["survey_median_m", "model_median_m"]].median()
        if first:
            ax.plot(g.index, g.survey_median_m, "s", color="k", ms=7, label="Lidar survey", zorder=5)
            first = False
        ax.plot(g.index, g.model_median_m, LS[k], marker="o", ms=4, color=COL[k], lw=2, label=LAB[k])
    ax.set_title(title, loc="left", fontsize=10.5)
    ax.set_ylabel("Front-dune crest, median (m NAVD88)")
    ax.grid(alpha=.3)


def score_panel(ax, sc, start):
    ax.axis("off")
    rows = [[lab] + [fmt.format(sc[k][col]) for k in ("default", "A", "C")] for col, lab, fmt in SCORES]
    best = []
    for i, (col, _, _) in enumerate(SCORES):
        vals = {k: sc[k][col] for k in ("A", "C")}
        hi = col == "skill"
        fmt = SCORES[i][2]
        if fmt.format(vals["A"]) == fmt.format(vals["C"]):
            continue                      # a tie at the shown precision: no shading
        win = max(vals, key=vals.get) if hi else min(vals, key=vals.get)
        best.append((i + 1, 2 if win == "A" else 3))
    tb = ax.table(cellText=rows, colLabels=["", "Default", "A", "C"], loc="center", cellLoc="center",
                  colWidths=[.46, .18, .18, .18])
    tb.auto_set_font_size(False)
    tb.set_fontsize(9.5)
    tb.scale(1, 1.6)
    for (r, c), cell in tb.get_celld().items():
        cell.set_edgecolor("0.8")
        if r == 0:
            cell.set_text_props(fontweight="bold")
        if c == 0:
            cell.set_text_props(ha="left")
    for r, c in best:
        tb[r, c].set_facecolor("#DCEAF7" if c == 3 else "#FDE5CC")
    ax.set_title(f"Scores, {start}–{V.PERIOD_END[start]}" + (" (fitted period)" if start == 1996 else
                 " (test period: no fit used it)") + "\nshaded: the better of A and C", loc="left", fontsize=10.5)


def main():
    fig, axs = plt.subplots(2, 3, figsize=(16, 9), layout="constrained", gridspec_kw=dict(width_ratios=[1, 1, .9]))
    for row, start in enumerate((1996, 2009)):
        sc, cr = load(start)
        per = f"{start}–{V.PERIOD_END[start]}"
        crest_panel(axs[row, 0], cr, range(1, 91), f"({'ad'[row]}) Island (GIS 1–90), {per}")
        crest_panel(axs[row, 1], cr, BUXTON, f"({'be'[row]}) Buxton hot spot (GIS 8–14), {per}")
        score_panel(axs[row, 2], sc, start)
        axs[row, 2].set_title(f"({'cf'[row]}) " + axs[row, 2].get_title(loc="left"), loc="left", fontsize=10.5)
    axs[0, 0].legend(fontsize=9, loc="lower left")
    fig.suptitle("Dune lowering rule A vs C (and Barrier3D's default): dune crests against the lidar, and the scores",
                 fontsize=13, fontweight="bold", x=.01, ha="left")
    fig.text(.01, -.012, "Crest = median of the domains' front-dune crest; model at the end of the survey's year. "
             "1996–2009: crest start, NC-12 relocated 1999, Buxton ridge maintained; 2009–2025: 2009 window-crest "
             "dunes. Dune collision off, beach slope 0.06.", fontsize=8.5, color="0.35")
    out = V.ST / "figures" / "c1c2_A_vs_C.png"
    fig.savefig(out, dpi=200, facecolor="white", bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
