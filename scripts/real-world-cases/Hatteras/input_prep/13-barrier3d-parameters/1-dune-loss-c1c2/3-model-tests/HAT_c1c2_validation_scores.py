"""
Scores of the C1/C2 validation runs (experiments/2026-12-10-c1c2-validation), both periods, as the slope and C1/C2
runs of 2026-12-08/09 were scored (HAT_beach_slope_sensitivity.one_run).

    python scripts/real-world-cases/Hatteras/input_prep/13-barrier3d-parameters/1-dune-loss-c1c2/3-model-tests/HAT_c1c2_validation_scores.py

Hannah, 2026-12-10: "yes run the 2009-2025 test, I want to do all the testing needed for this C1 and C2 values".
Runs (run_batch.sh in the study folder): 2009-2025 test (2009 start, v1 dunes, collision off) at the default, A, B,
C and flat losses 2.5 / 4 / 12 / 16 %; 1996-2009 on the adopted base (crest start, collision off) at A and the same
flat losses. The 1996-2009 default, B and C runs are those of 2026-12-09 (8-dune-parameters/runs, crest_manual2).
Shoreline against CoastSat net change over the run's own period. Writes tables/c1c2_validation_scores_<period>.csv,
crest_by_survey_<period>.csv and figures/c1c2_validation_scores.png.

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

_HAT = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT / "hatteras_ms" / "experiments" / "storms"))
import HAT_beach_slope_sensitivity as B  # noqa: E402

EXP = B.STUDY.parent
ST = EXP / "2026-12-10-c1c2-validation"
OLD = B.STUDY                     # 2026-12-08-base-committee-questions
# key: (label, loss at Rnorm 1.1 in %, run folder, log)
RUNS = {
    2009: {k: (lab, f, ST / "runs" / f"test2009_{k}", ST / "logs" / f"test2009_{k}.log") for k, lab, f in (
        ("default", "default (8.8, 4.6)", 22.2), ("flat025", "flat 2.5%", 2.5), ("flat04", "flat 4%", 4.0),
        ("A_pooled", "A (0.5, -11.3) adopted", 7.8), ("flat12", "flat 12%", 12.0), ("flat16", "flat 16%", 16.0),
        ("C_gm_all", "C (23.1, 1.25)", 4.8), ("C_climb", "C climb (25.1, 3.97)", 5.0), ("B_physical", "B (11.67, 5.41)", 15.9))},
    1996: {
        "default": ("default (8.8, 4.6)", 22.2, OLD / "7-crest-start" / "runs" / "crest_manual2",
                    OLD / "7-crest-start" / "logs" / "crest_manual2.log"),
        **{k: (lab, f, ST / "runs" / f"cal1996_{k}", ST / "logs" / f"cal1996_{k}.log") for k, lab, f in (
            ("flat025", "flat 2.5%", 2.5), ("flat04", "flat 4%", 4.0), ("A_pooled", "A (0.5, -11.3) adopted", 7.8),
            ("flat12", "flat 12%", 12.0), ("flat16", "flat 16%", 16.0))},
        "C_gm_all": ("C (23.1, 1.25)", 4.8, OLD / "8-dune-parameters" / "runs" / "c1c2_C_gm_all",
                     OLD / "8-dune-parameters" / "logs" / "c1c2_C_gm_all.log"),
        "B_physical": ("B (11.67, 5.41)", 15.9, OLD / "8-dune-parameters" / "runs" / "c1c2_B_physical",
                       OLD / "8-dune-parameters" / "logs" / "c1c2_B_physical.log")},
}
PERIOD_END = {1996: 2009, 2009: 2025}
STORM_YEARS = {1996: {"2003 (Isabel)": 2003}, 2009: {"2011 (Irene)": 2011, "2019 (Dorian)": 2019}}
# -----------------------------------------------------------------------------


def coastsat(start):
    end = PERIOD_END[start]
    RP = B.RP
    cs = RP.build_coastsat_series([RP.CoastSatDataset(label="x", period_start=start, rate_col="net_change_m",
                                   csv_path=str(RP.net_change_dir(start, end) / f"transect_net_change_{start}_{end}.csv"))],
                                  active_period_start=start, lowess_config=RP.N.LOWESS_CONFIG,
                                  domains=RP.HATTERAS_DOMAINS)
    mx, my = RP.N._domain_median([c for c in cs if c["active"]][0])
    return {int(round(x)): float(y) for x, y in zip(mx, my) if np.isfinite(y)}


def score(start):
    runs = {k: v for k, v in RUNS[start].items() if any(v[2].rglob("*_run_metadata.json"))}
    B.run_folder = lambda name: runs[name][2]
    B.log_file = lambda name: runs[name][3]
    B.START, B.STORM_YEARS = start, STORM_YEARS[start]
    obs = coastsat(start)
    rows, crest = [], []
    for k, (lab, f, rf, _) in runs.items():
        row, _ = B.one_run(f, k, obs)
        row.update(label=lab, loss_pct_at_1_1=f)
        rows.append(row)
        c = pd.read_csv(B.run_dir(k) / "tables" / "dune_crest_vs_lidar.csv")
        crest.append(c.groupby("survey").model_minus_survey_m.median().rename(lab))
    t = pd.DataFrame(rows).set_index("label")
    c = pd.concat(crest, axis=1)
    t.to_csv(ST / "tables" / f"c1c2_validation_scores_{start}.csv", float_format="%.4f")
    c.to_csv(ST / "tables" / f"crest_by_survey_{start}.csv", float_format="%.3f")
    cols = ["loss_pct_at_1_1", "crest_err_2009_m", "crest_rmse_surveys_m", "hit_rate", "false_alarm", "skill",
            "lrr_rmse_m_yr", "pos_rmse_island", "ow_total_island_m3_m", "ow_domain_years", "pos_rmse_Buxton"]
    print(f"\n{start}-{PERIOD_END[start]}\n" + t[cols].round(3).to_string())
    print("\nmodel minus lidar crest, median by survey (m)\n" + c.round(2).to_string())
    return t, c


def figure(res):
    ms = [("crest_rmse_surveys_m", "Dune crest error over the lidar surveys\n(RMSE of the island median, m)"),
          ("skill", "Overwash against the imagery\n(skill = hit rate − false alarm)"),
          ("false_alarm", "Overwash false alarms\n(share of model overwash the imagery doesn't show)"),
          ("lrr_rmse_m_yr", "Shoreline change rate error\nvs CoastSat (RMSE, m/yr)")]
    fig, axs = plt.subplots(1, 4, figsize=(15, 4.2), layout="constrained")
    for ax, (col, title) in zip(axs, ms):
        for start, color, mk in ((1996, "#2166AC", "o"), (2009, "#D73027", "s")):
            t = res[start][0]
            flat = t[t.index.str.startswith(("flat", "A ", "default"))].sort_values("loss_pct_at_1_1")
            ax.plot(flat.loss_pct_at_1_1, flat[col], "-", color=color, marker=mk, ms=7, lw=1.8,
                    label=f"{start}–{PERIOD_END[start]}" + (" (fitted period)" if start == 1996 else " (test period)"))
            for lab in ("B (11.67, 5.41)", "C (23.1, 1.25)"):
                if lab in t.index:
                    ax.plot(t.loc[lab, "loss_pct_at_1_1"], t.loc[lab, col], mk, mfc="white", mec=color, ms=8, mew=1.6)
        ax.axvline(7.8, color="0.5", lw=1, ls=":")
        ax.set_xscale("log")
        ax.set_xticks([2.5, 4, 7.8, 12, 16, 22.2])
        ax.set_xticklabels(["2.5", "4", "7.8\n(A)", "12", "16", "22.2\n(default)"])
        ax.set_xlabel("Dune lowering per overtopping storm at Rnorm 1.1 (%)")
        ax.set_title(title, loc="left", fontsize=10)
        ax.grid(alpha=.3)
    axs[0].legend(fontsize=8.5, loc="best", title="filled: flat losses, A, default\nopen: B and C curves",
                  title_fontsize=8)
    fig.suptitle("How much should a dune lose when a storm overtops it? Model scores against the dune-lowering rule",
                 fontsize=12, fontweight="bold", x=.01, ha="left")
    fig.savefig(ST / "figures" / "c1c2_validation_scores.png", dpi=200, facecolor="white")


def main():
    (ST / "tables").mkdir(parents=True, exist_ok=True)
    (ST / "figures").mkdir(parents=True, exist_ok=True)
    res = {s: score(s) for s in (1996, 2009)}
    figure(res)


if __name__ == "__main__":
    main()
