"""
The committee base (fab_manual dunes, at the dune toe) against the same base started on Hannah's reviewed crest
picks (fab_crest_manual2), scored exactly as the slope runs.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/dunes/HAT_crest_start_vs_base.py

Hannah, 2026-12-09: "yes do steps 1-3" (step 1: run the reviewed crest start on the committee base). Runs:
    base         0-base/run (HAT_TOPO_VERSION_1996_START=fab_manual)
    crest start  7-crest-start/runs/crest_manual2 (fab_crest_manual2; every other setting as the base: NC-12 relocated
                 1999, Buxton ridge maintained at 5.0 m MHW, dune-move schedule, collision off, slope 0.06)
Scores from HAT_beach_slope_sensitivity.one_run (shoreline vs CoastSat, overwash, imagery skill, sound build-out,
model-minus-lidar crest per survey). Writes 7-crest-start/tables/crest_start_vs_base.csv, crest_by_survey.csv and
by_domain.csv. With --c1c2: also the C1/C2 runs on the crest start (8-dune-parameters/runs/c1c2_A_pooled,
c1c2_B_physical, c1c2_C_gm_all; HAT_run_b3d_params.py), tables in 8-dune-parameters/tables/. With --toe: A and C
on the toe start (c1c2_A_toe, c1c2_C_toe) beside the base and the crest runs, tables in 8-dune-parameters/toe/tables/. With --routing: the new default (the
A run) and 9-routing-ridge/runs/{gate, measured_ridge, gate_measured_ridge}, tables in 9-routing-ridge/tables/.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-09
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "storms"))
import HAT_beach_slope_sensitivity as B  # noqa: E402

OUT = B.STUDY / "7-crest-start"
RUNS = {"base": ("fab_manual (toe)", B.STUDY / "0-base" / "run", B.STUDY / "0-base" / "logs" / "base.log"),
        "crest_manual2": ("fab_crest_manual2 (crest)", OUT / "runs" / "crest_manual2",
                          OUT / "logs" / "crest_manual2.log")}
P8 = B.STUDY / "8-dune-parameters"
RUNS_C1C2 = {k: (lab, P8 / "runs" / k, P8 / "logs" / f"{k}.log") for k, lab in (
    ("c1c2_A_pooled", "crest + C1 0.5, C2 -11.3 (A pooled)"), ("c1c2_B_physical", "crest + C1 11.67, C2 5.41 (B physical)"),
    ("c1c2_C_gm_all", "crest + C1 23.1, C2 1.25 (C all Rnorm, G&M style)"))}   # C: HAT_dune_loss_fit.py --all
RUNS_TOE = {"base": RUNS["base"], **{k: (lab, P8 / "runs" / k, P8 / "logs" / f"{k}.log") for k, lab in (
    ("c1c2_A_toe", "toe + C1 0.5, C2 -11.3 (A)"), ("c1c2_C_toe", "toe + C1 23.1, C2 1.25 (C)"))},
    "crest_manual2": RUNS["crest_manual2"], "c1c2_A_pooled": RUNS_C1C2["c1c2_A_pooled"],
    "c1c2_C_gm_all": RUNS_C1C2["c1c2_C_gm_all"]}   # --toe: A and C on the fab_manual (toe) start vs the crest start
P9 = B.STUDY / "9-routing-ridge"
RUNS_ROUTING = {"c1c2_A_pooled": ("new default (crest + C1/C2 A)",) + RUNS_C1C2["c1c2_A_pooled"][1:],
                **{k: (lab, P9 / "runs" / k, P9 / "logs" / f"{k}.log") for k, lab in (
                    ("gate", "+ routing gate"), ("measured_ridge", "+ measured ridge, maintained"),
                    ("gate_measured_ridge", "+ gate + measured ridge"))}}
# -----------------------------------------------------------------------------


def main(runs=None, out=None):
    runs = runs or RUNS
    out = out or OUT
    B.run_folder = lambda name: runs[name][1]
    B.log_file = lambda name: runs[name][2]
    obs = B.coastsat()
    rows, doms, crest = [], [], []
    for name, (label, _, _) in runs.items():
        r, d = B.one_run(0.06, name, obs)
        r["start_dunes"] = label
        rows.append(r)
        doms += [dict(x, run=name) for x in d]
        c = pd.read_csv(B.run_dir(name) / "tables" / "dune_crest_vs_lidar.csv")
        crest.append(c.groupby("survey").model_minus_survey_m.median().rename(label))
    t = pd.DataFrame(rows).set_index("start_dunes").T
    c = pd.concat(crest, axis=1)
    (out / "tables").mkdir(parents=True, exist_ok=True)
    t.to_csv(out / "tables" / "crest_start_vs_base.csv")
    c.to_csv(out / "tables" / "crest_by_survey.csv", float_format="%.3f")
    dd = pd.DataFrame(doms)
    dd.to_csv(out / "tables" / "by_domain.csv", index=False, float_format="%.3f")
    print(t.to_string())
    print("\nmodel minus lidar crest, median by survey (m)\n" + c.round(2).to_string())
    w = dd.pivot(index="gis", columns="run", values=["position_change_m", "sound_buildout_m", "ow_total_m3_m"])
    print("\nBuxton GIS 8-14 (CoastSat " + ", ".join(f"{B.coastsat().get(g, float('nan')):.0f}" for g in range(8, 15))
          + ")\n" + w.loc[8:14].round(1).to_string())


if __name__ == "__main__":
    if "--routing" in sys.argv:   # 1-3 of the routing/ridge tests (2026-12-09), against the new default
        main(RUNS_ROUTING, P9)
    elif "--toe" in sys.argv:       # A and C on the toe start (Hannah 2026-12-09: "yes run A and C on the toe dunes")
        main(RUNS_TOE, P8 / "toe")
    elif "--c1c2" in sys.argv:      # the C1/C2 candidates (2026-12-09), with the base and the crest start
        main({**RUNS, **RUNS_C1C2}, P8)
    else:
        main()
