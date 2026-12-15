"""
The current groin design (strength 0.80, loss tapered to GIS 9), picked on 1996-2009, run unchanged on 2009-2025.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/waves/HAT_groin_2009_current.py

Hannah, 2026-12-15: "yes run the 2009-2025 hindcast with the current design". Same setup as HAT_groin_2009_test.py
(Hs 3.0, Tp 7.5, asymmetry 0.55, high-angle 0.49, its solved end rates, groin off from the 2017 fill), compared with
that test's saved groin-off and earlier-design runs. Groin off is also rerun, to check the saved runs still match the
code. The module's checks record instead of stopping (groin/3-module-tests/12-stress-current-design/
full_model_stress.py). Runs under runs/y2009/; tables/groin_2009_current.csv; figures/groin_2009_current.png.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-15
"""
from __future__ import annotations

import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import HAT_groin_2009_test as T  # noqa: E402

W = T.W
STRESS = (W._HAT / "modules" / "hard-structures" / "groin" / "3-module-tests" / "12-stress-current-design"
          / "full_model_stress.py")
CURRENT = dict(HAT_GROIN_STRENGTH="0.8", HAT_GROIN_TRAP_WEIGHTS="0.5,0.333,0.167",
               HAT_GROIN_SPREAD_WEIGHTS="0,1/2,1/3,1/6")
SUB, RECHECK = "y2009/current_0.8", "y2009/groin_off_recheck_1215"
G = np.arange(1, 91)


def change(sub):
    mc = W.solver.read_model_net_change(W.run_dir(sub))
    return np.array([mc[i] for i in G])


def main():
    e = T.solve_ends()
    ov = f"1={e['1']:.4f},90={e['90']:.4f}"
    guard = W.EXP / "runs" / "y2009" / "guard_current_0.8.json"
    real = W.HINDCAST
    os.environ["GROIN_REAL_HINDCAST"] = str(real)
    W.HINDCAST = STRESS                                   # its child process records the checks, then runs the hindcast
    W.launch(SUB, "edgeBE", T.HS, T.ASYM, T.AHF, override=ov, extra=CURRENT | {"GROIN_STRESS_LOG": str(guard)})
    W.HINDCAST = real
    W.launch(RECHECK, "edgeBE", T.HS, T.ASYM, T.AHF, override=ov, extra=dict(HAT_GROIN_ENABLED="False"))

    names = list(T.LAYOUTS)
    runs = {"Groin off": T.folder(names[0]), "Plain groin 0.75": T.folder(names[1]),
            "Previous design, 0.75": T.folder(names[2]), "Current design, 0.80": SUB}
    prof = {k: change(v) for k, v in runs.items()}
    off = prof["Groin off"]
    print("groin off, saved vs today's code, largest difference:", np.abs(change(RECHECK) - off).max(), "m")
    obs = T.coastsat_2009()
    og = np.array([obs.get(i, np.nan) for i in G])
    rmse = lambda err: float(np.sqrt(np.nanmean(err ** 2)))  # noqa: E731
    t = pd.DataFrame([dict(run=k, rmse1_8=rmse((p - og)[:8]), rmse1_16=rmse((p - og)[:16]), rmse1_90=rmse(p - og),
                           gap6_8=float(np.nanmean((p - og)[5:8])), sand_vs_off=float((p - off).sum()),
                           beyond_gis20=float(np.abs(p - off)[20:].max()),
                           **{f"err{g}": float((p - og)[g - 1]) for g in range(1, 14)}) for k, p in prof.items()])
    t.to_csv(W.EXP / "tables" / "groin_2009_current.csv", index=False, float_format="%.3f")
    pd.set_option("display.width", 240, "display.max_columns", 40)
    print(t.round(1).to_string(index=False))
    for x in json.loads(guard.read_text()):
        bad = abs(x["net"]) > max(10.0, 0.05 * x["gross"]) or x["face"] > 45
        print({k: round(v, 2) for k, v in x.items()}, "WOULD STOP" if bad else "")

    fig, ax = plt.subplots(figsize=(12.5, 6.2), layout="constrained")
    ax.axhline(0, color="0.4", lw=1, ls="--")
    ax.axvline(5.5, color="#c1121f", ls=":", lw=1.5)
    ax.plot(G[:20], og[:20], color="#2171b5", lw=3, label="CoastSat")
    for k, c, ls in (("Groin off", "#fdae61", "-"), ("Previous design, 0.75", "#41ab5d", "--"),
                     ("Current design, 0.80", "#6a3d9a", "-")):
        ax.plot(G[:20], prof[k][:20], color=c, ls=ls, lw=2.6,
                label=f"{k} (RMSE GIS 1–8: {t.set_index('run').rmse1_8[k]:.1f} m)")
    ax.set_xticks(G[:20])
    ax.set_xlabel("GIS domain (south → north); dotted line: the groin")
    ax.set_ylabel("Shoreline position change 2009–2025 (m)")
    ax.set_title("Current groin design on 2009–2025, unchanged from 1996–2009 (groin off from 2017)", loc="left",
                 fontsize=13, fontweight="bold")
    ax.grid(alpha=.3)
    ax.legend(fontsize=10)
    out = W.EXP / "figures" / "groin_2009_current.png"
    fig.savefig(out, dpi=140, facecolor="white", bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
