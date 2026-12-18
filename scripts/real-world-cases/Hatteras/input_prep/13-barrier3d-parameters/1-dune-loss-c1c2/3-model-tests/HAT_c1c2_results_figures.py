"""
Model results of the adopted C1/C2 (25.1, 3.97) against Barrier3D's default (8.8, 4.6), both periods: the results
figures and score table of the C1/C2 folder.

    python scripts/real-world-cases/Hatteras/input_prep/13-barrier3d-parameters/1-dune-loss-c1c2/3-model-tests/HAT_c1c2_results_figures.py

Hannah, 2026-12-15: "run 2009-2025 with the new C1/C2 values", then "better organize this folder ... showing the
methodology, results, gif examples". Each period's runs differ only in C1/C2:
    1996-2009  2026-12-11-crest-band-sensitivity/runs/{default_c1c2, base_climb}; old C: 2026-12-10-growth-on-C/r0.03-0.05
    2009-2025  2026-12-10-c1c2-validation/runs/test2009_{default, C_climb, C_gm_all}
Writes, into data/hatteras_init/13-barrier3d-parameters/1-dune-loss-c1c2/3-model-tests/:
    1_crest_through_time.png       median front-dune crest against the lidar surveys, island and Buxton
    2_crest_error_by_domain.png    each domain's crest error (RMSE over its surveys), default and adopted
    3_shoreline_change_1996.png, 4_shoreline_change_2009.png   the standard position-change figure, default on top
    tables/scores.csv, tables/crest_error_by_domain.csv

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

sys.path.insert(0, str(Path(__file__).resolve().parent))
import HAT_c1c2_climb_position_overlay as O  # noqa: E402
import HAT_c1c2_validation_scores as V  # noqa: E402
from cascade_pipeline.plotting import dune_crest_comparison as DC  # noqa: E402
from cascade_pipeline.saved_runs import load_saved_cascade  # noqa: E402
from hatteras_paths import WORKSPACE  # noqa: E402
from site_layer.hat_figure_style import record_caption  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
B, EXP = V.B, V.ST.parent
BAND, GROWTH = EXP / "2026-12-11-crest-band-sensitivity", EXP / "2026-12-10-growth-on-C"
OUT = WORKSPACE / "data" / "hatteras_init" / "13-barrier3d-parameters" / "1-dune-loss-c1c2" / "3-model-tests"
RUNS = {   # start: {key: (run folder, log)}
    1996: {"default": (BAND / "runs" / "default_c1c2", BAND / "logs" / "default_c1c2.log"),
           "old C": (GROWTH / "runs" / "r0.03-0.05", GROWTH / "logs" / "r0.03-0.05.log"),
           "adopted": (BAND / "runs" / "base_climb", BAND / "logs" / "base_climb.log")},
    2009: {k: (V.ST / "runs" / f"test2009_{r}", V.ST / "logs" / f"test2009_{r}.log")
           for k, r in (("default", "default"), ("old C", "C_gm_all"), ("adopted", "C_climb"))},
}
DRAWN = ("default", "adopted")
LAB = {"default": "Barrier3D default (8.8, 4.6)", "adopted": "Hatteras fit (25.1, 3.97)"}
COL = {"default": "0.45", "adopted": "#2166AC"}
LS = {"default": ":", "adopted": "-"}
HOT_C = "#e66101"                 # NCDOT hot spots (study-area orange)
FIRST_STATE = {1996: 1997, 2009: 2010}     # first model year, as each run's metadata
MIN_CELLS = 40                    # surveyed cells a domain needs for its survey to count
# -----------------------------------------------------------------------------


def load(start):
    runs = RUNS[start]
    B.run_folder, B.log_file = (lambda n: runs[n][0]), (lambda n: runs[n][1])
    B.START, B.STORM_YEARS = start, V.STORM_YEARS[start]
    obs = V.coastsat(start)
    scores, crests = {}, {}
    for k in runs:
        scores[k] = B.one_run(0, k, obs)[0]
        # Scored here, not read from the run's table: a run drawn before 2026-12-15 has the old crest score
        rd = B.run_dir(k)
        c = load_saved_cascade(rd / f"{rd.name}.npz")
        b0 = c.barrier3d[0]
        crests[k] = DC.compare(DC.model_crests(c), DC.survey_table(start, (b0._BermEl + b0._MHW) * 10), FIRST_STATE[start])
        med = crests[k].groupby("survey").model_minus_survey_m.median()
        scores[k]["crest_rmse_surveys_m"] = float(np.sqrt((med ** 2).mean()))
    return scores, crests


def by_domain(crests):
    """RMSE over the surveys and the last survey's error, per domain and run (m)."""
    out = {}
    for k in crests:
        c = crests[k][crests[k].cells >= MIN_CELLS]
        out[f"rmse_{k}"] = c.groupby("gis").model_minus_survey_m.agg(lambda s: np.sqrt((s ** 2).mean()))
        out[f"last_{k}"] = c[c.survey == c.survey.max()].set_index("gis").model_minus_survey_m
    return pd.DataFrame(out)


def fig_time(crests):
    fig, axs = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    for i, start in enumerate((1996, 2009)):
        for j, (gis, name) in enumerate(((range(1, 91), "Island (GIS 1–90)"), (range(8, 15), "Buxton (GIS 8–14)"))):
            ax = axs[i, j]
            for k in DRAWN:
                c = crests[start][k]
                g = c[c.gis.isin(gis)].groupby("survey")[["survey_median_m", "model_median_m"]].median()
                if k == DRAWN[0]:
                    ax.plot(g.index, g.survey_median_m, "D", color="k", ms=6, label="Lidar survey", zorder=5)
                ax.plot(g.index, g.model_median_m, LS[k], marker="o", ms=4, color=COL[k], lw=2, label=LAB[k])
            ax.set_title(f"({'abcd'[2 * i + j]}) {name}, {start}–{V.PERIOD_END[start]}", loc="left", fontsize=11)
            ax.grid(alpha=.3)
            ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
        axs[i, 0].set_ylabel("Front-dune crest, median (m NAVD88)")
    fig.legend(*axs[0, 0].get_legend_handles_labels(), loc="outside lower center", ncol=3, frameon=False)
    f = OUT / "1_crest_through_time.png"
    fig.savefig(f, dpi=200, facecolor="white")
    plt.close(fig)
    record_caption(f, "Median front-dune crest through time: lidar surveys (diamonds) against the model with Barrier3D's "
                      "default C1/C2 and with the adopted Hatteras fit, the two runs otherwise identical. 1996-2009: "
                      "crest-start dunes, growth 0.03-0.05, NC-12 relocated 1999, Buxton ridge maintained. 2009-2025: "
                      "2009 window-crest dunes, growth 0.02-0.04; no fit used this period's shoreline or crests, but "
                      "Dorian 2019 is one of the three fitted storms. Dune collision off, beach slope 0.06. The y axes "
                      "differ between panels. Where the shoreline built seaward the old dune behind the new row counts.")


def fig_domain(dom):
    fig, axs = plt.subplots(2, 1, figsize=(13, 7.5), layout="constrained", sharex=True)
    for i, start in enumerate((1996, 2009)):
        ax, d = axs[i], dom[start]
        for name, (lo, hi) in B.HOTSPOTS.items():
            ax.axvspan(lo - .5, hi + .5, color=HOT_C, alpha=.10, lw=0)
            ax.text((lo + hi) / 2, .97, name, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=9,
                    color=HOT_C, fontweight="bold")
        ax.fill_between(d.index, d.rmse_default, d.rmse_adopted, where=d.rmse_adopted <= d.rmse_default,
                        interpolate=True, color=COL["adopted"], alpha=.18, lw=0, label="Hatteras fit closer to the lidar")
        ax.fill_between(d.index, d.rmse_default, d.rmse_adopted, where=d.rmse_adopted > d.rmse_default,
                        interpolate=True, color="#d73027", alpha=.22, lw=0, label="Default closer to the lidar")
        for k in DRAWN:
            ax.plot(d.index, d[f"rmse_{k}"], LS[k], color=COL[k], lw=2, marker="o", ms=3, label=LAB[k])
        g = d.rmse_default - d.rmse_adopted
        ax.set_title(f"({'ab'[i]}) {start}–{V.PERIOD_END[start]}: fit closer in {(g > .05).sum()} domains, default in "
                     f"{(g < -.05).sum()}, within 0.05 m in {(g.abs() <= .05).sum()}", loc="left", fontsize=11)
        ax.set_ylabel("Crest error, RMSE over\nthe lidar surveys (m)")
        ax.set_ylim(0, None)
        ax.set_xlim(.5, 90.5)
        ax.grid(alpha=.3)
    axs[1].set_xlabel("Domain (south to north; 500 m each)")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="outside lower center", ncol=4, frameon=False)
    f = OUT / "2_crest_error_by_domain.png"
    fig.savefig(f, dpi=200, facecolor="white")
    plt.close(fig)
    record_caption(f, "Where the fit helps and where it doesn't: each domain's dune-crest error (model minus lidar, RMSE "
                      f"over the period's surveys with at least {MIN_CELLS} of 50 cells) with the default and the "
                      "adopted C1/C2. Orange bands: NCDOT hot spots. Runs as 1_crest_through_time.png.")


def main():
    (OUT / "tables").mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "Arial"})
    crests, dom, rows = {}, {}, []
    for start in (1996, 2009):
        sc, crests[start] = load(start)
        dom[start] = by_domain(crests[start])
        for k, r in sc.items():
            d = dom[start]
            rows.append(dict(period=f"{start}-{V.PERIOD_END[start]}", c1c2=k, crest_rmse_island_median_m=r["crest_rmse_surveys_m"],
                             crest_rmse_domains_m=np.sqrt((crests[start][k].query("cells >= @MIN_CELLS")
                                                           .model_minus_survey_m ** 2).mean()),
                             last_survey_rmse_domains_m=np.sqrt((d[f"last_{k}"] ** 2).mean()),
                             overwash_hit=r["hit_rate"], overwash_false_alarm=r["false_alarm"], overwash_skill=r["skill"],
                             overwash_total_m3_m=r["ow_total_island_m3_m"], overwash_domain_years=r["ow_domain_years"],
                             shoreline_rate_rmse_m_yr=r["lrr_rmse_m_yr"], shoreline_position_rmse_m=r["pos_rmse_island"]))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "tables" / "scores.csv", index=False, float_format="%.3f")
    pd.concat(dom, names=["start"]).to_csv(OUT / "tables" / "crest_error_by_domain.csv", float_format="%.3f")
    print(t.round(3).T.to_string())
    for s, d in dom.items():
        g = d.rmse_default - d.rmse_adopted
        print(s, "fit closer", (g > .05).sum(), "default closer", (g < -.05).sum(), "same", (g.abs() <= .05).sum())
    fig_time(crests)
    fig_domain(dom)
    for n, start in ((3, 1996), (4, 2009)):
        f = OUT / f"{n}_shoreline_change_{start}.png"
        O.draw(RUNS[start]["adopted"][0], RUNS[start]["default"][0], f, "CASCADE, Hatteras fit (25.1, 3.97)",
               "CASCADE, Barrier3D default (8.8, 4.6)", start, ("Hatteras fit", "default"))
        record_caption(f, f"Shoreline position change {start}-{V.PERIOD_END[start]}, model per domain with the adopted "
                          "and the default C1/C2 against CoastSat (domain medians), unsmoothed. Runs as "
                          "1_crest_through_time.png.")


if __name__ == "__main__":
    main()
