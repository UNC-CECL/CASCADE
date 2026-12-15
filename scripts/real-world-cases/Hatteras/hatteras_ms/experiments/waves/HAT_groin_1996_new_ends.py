"""
The 1996-2009 end rates re-solved at the current waves with the groin off, then the current groin design rerun on them.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/waves/HAT_groin_1996_new_ends.py

Hannah, 2026-12-15: "yes re-solve the end rates with the groin off and rerun". The groin runs so far used the Hs 3.0
rates of ends.jsonl (GIS 1 3.2654, GIS 90 1.8386 m/yr), solved at asymmetry 0.6 / high-angle 0.5 with the groin on;
the runs are at 0.55 / 0.49. Here: secant per end on the net-change target (as HAT_groin_2009_test.solve_ends), groin
off, started from the saved groin-off run at these waves. The last solve step is the new groin-off run. Rates go to
ends_1996_asym0p55_ahf0p49.json (ends.jsonl is left alone); runs under runs/newends96/;
tables/groin_1996_new_ends.csv; figures/groin_1996_new_ends.png.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-15
"""
from __future__ import annotations

import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import HAT_wave_grid_on_C as W  # noqa: E402
import HAT_groin_difference_figure as F  # noqa: E402

HS, ASYM, AHF = 3.0, 0.55, 0.49
CELL = W.cell_name(HS, ASYM, AHF)
OLD_OFF, OLD_ON = f"nogroin/{CELL}", f"groinstress/{CELL}_g0p8"
ON = "newends96/current_0.8"
ENDS = W.EXP / f"ends_1996_asym{W.tok(ASYM)}_ahf{W.tok(AHF)}.json"
OFF = dict(HAT_GROIN_ENABLED="False")
CURRENT = dict(HAT_GROIN_STRENGTH="0.8", HAT_GROIN_TRAP_WEIGHTS="0.5,0.333,0.167",
               HAT_GROIN_SPREAD_WEIGHTS="0,1/2,1/3,1/6", CASCADE_GROIN_SKIP_SAND_CHECK="1")
G = np.arange(1, 91)


def net(sub):
    return W.solver.read_model_net_change(W.run_dir(sub))


def solve():
    if ENDS.exists():
        return json.loads(ENDS.read_text())
    target, _ = W.solver.load_net_change_target(1996, 2009)
    years, (r1, r90), m = 13, W.ends_for(HS), net(OLD_OFF)
    tol = W.solver.CONVERGED_M_YR * years
    hist = {g: [(r, m[g] - target[g])] for g, r in ((1, r1), (90, r90))}
    print("start", hist, flush=True)
    for step in range(1, W.MAX_STEPS + 1):
        rates = {}
        for g, pts in hist.items():
            gain = W.solver.NOMINAL_GAIN * years
            if len(pts) > 1 and pts[-1][0] != pts[-2][0] and pts[-1][1] != pts[-2][1]:
                gain = (pts[-1][1] - pts[-2][1]) / (pts[-1][0] - pts[-2][0])
            rates[g] = pts[-1][0] if abs(pts[-1][1]) < tol else pts[-1][0] - pts[-1][1] / gain
        sub = f"newends96/groin_off_step{step}"
        rd = W.launch(sub, "edgeBE", HS, ASYM, AHF, ",".join(f"{g}={r:.4f}" for g, r in sorted(rates.items())), OFF)
        m = W.solver.read_model_net_change(rd)
        imposed = json.loads(next(rd.glob("*_run_metadata.json")).read_text(encoding="utf-8"))["source/sink"]
        for g in hist:
            hist[g].append((float(imposed[f"rate_gis{g}_m_yr"]), m[g] - target[g]))
        print(f"step {step}: " + "  ".join(f"GIS {g} {p[-1][0]:+.4f} resid {p[-1][1]:+.2f} m"
                                           for g, p in hist.items()), flush=True)
        if all(abs(p[-1][1]) < tol for p in hist.values()):
            out = dict(asym=ASYM, ahf=AHF, hs=HS, groin="off", run=sub, **{str(g): p[-1][0] for g, p in hist.items()},
                       **{f"resid{g}_m": p[-1][1] for g, p in hist.items()})
            ENDS.write_text(json.dumps(out))
            return out
    raise RuntimeError("the end rates did not converge")


def main():
    e = solve()
    W.launch(ON, "edgeBE", HS, ASYM, AHF, f"1={e['1']:.4f},90={e['90']:.4f}", CURRENT)
    obs = F.B.coastsat()
    og = np.array([obs.get(i, np.nan) for i in G])
    prof = {k: np.array([net(s)[i] for i in G]) for k, s in
            {"Groin off, old ends": OLD_OFF, "Current design, old ends": OLD_ON,
             "Groin off, new ends": e["run"], "Current design, new ends": ON}.items()}
    rmse = lambda x: float(np.sqrt(np.nanmean(x ** 2)))  # noqa: E731
    rows = []
    for k, p in prof.items():
        off, err = prof["Groin off, " + k.split(", ")[1]], p - og
        rows.append(dict(run=k, rmse1_8=rmse(err[:8]), rmse1_16=rmse(err[:16]), rmse1_90=rmse(err),
                         gap6_8=float(np.nanmean(err[5:8])), sand_vs_off=float((p - off).sum()),
                         **{f"err{g}": float(err[g - 1]) for g in (*range(1, 14), 90)}))
    t = pd.DataFrame(rows)
    t.to_csv(W.EXP / "tables" / "groin_1996_new_ends.csv", index=False, float_format="%.3f")
    pd.set_option("display.width", 240, "display.max_columns", 40)
    print(t.round(1).to_string(index=False))
    for a in ("Groin off", "Current design"):
        d = np.abs(prof[f"{a}, new ends"] - prof[f"{a}, old ends"])
        print(a, "new minus old ends: largest", d.max().round(2), "m at GIS", int(G[d.argmax()]),
              "; GIS 4-12 largest", d[3:12].max().round(2))
    fig, ax = plt.subplots(figsize=(12.5, 6.2), layout="constrained")
    ax.axhline(0, color="0.4", lw=1, ls="--")
    ax.axvline(5.5, color="#c1121f", ls=":", lw=1.5)
    ax.plot(G[:20], og[:20], color="#2171b5", lw=3, label="CoastSat")
    score = t.set_index("run").rmse1_8
    for k, c, ls in (("Groin off, new ends", "#fdae61", "-"), ("Current design, old ends", "#41ab5d", "--"),
                     ("Current design, new ends", "#6a3d9a", "-")):
        ax.plot(G[:20], prof[k][:20], color=c, ls=ls, lw=2.6, label=f"{k} (RMSE GIS 1–8: {score[k]:.1f} m)")
    ax.set_xticks(G[:20])
    ax.set_xlabel("GIS domain (south → north); dotted line: the groin")
    ax.set_ylabel("Shoreline position change 1996–2009 (m)")
    ax.set_title("1996–2009 with end rates re-solved at the current waves (groin strength 0.80)", loc="left", fontsize=13,
                 fontweight="bold")
    ax.grid(alpha=.3)
    ax.legend(fontsize=10)
    out = W.EXP / "figures" / "groin_1996_new_ends.png"
    fig.savefig(out, dpi=140, facecolor="white", bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
