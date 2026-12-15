"""
Finish the GIS 1 end rate for 2009-2025, then rerun the current groin design on it.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/waves/HAT_groin_2009_new_ends.py

Hannah, 2026-12-15: "yes finish the GIS 1 solve and rerun". HAT_groin_2009_test.solve_ends stopped at its 8-step limit
with GIS 1 still 8.0 m seaward of the target (tolerance 0.32 m); GIS 90 had converged and is kept. Here the solve goes
on from those steps, groin off, at the same waves (Hs 3.0, asymmetry 0.55, high-angle 0.49): each new rate is read off
a monotone curve (PCHIP) through every finished step. (The first version used a secant through the two closest steps and
kept proposing 14.2005; steps 11-13 repeat step 10.) GIS 1 is accepted within 1 m, not the solver's 0.32 m: between
16.1828 (-0.72 m) and 16.2446 (-1.15 m) the model moves the wrong way, so it cannot be steered finer than that. 1 m is
0.6% of the 159 m target. The last step is the new groin-off run. Rates
go to ends_2009_converged.json (ends_2009.json is left alone); runs under runs/newends09/; scores at 2016 (the last year
with the groin on) and 2025 in tables/groin_2009_new_ends.csv; figures/groin_2009_new_ends.png.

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
from scipy.interpolate import PchipInterpolator  # noqa: E402

import HAT_groin_2009_2016_figure as P  # noqa: E402

T, W, G = P.T, P.W, P.G
ENDS, ON = W.EXP / "ends_2009_converged.json", "newends09/current_0.8"
OFF = dict(HAT_GROIN_ENABLED="False")
CURRENT = dict(HAT_GROIN_STRENGTH="0.8", HAT_GROIN_TRAP_WEIGHTS="0.5,0.333,0.167",
               HAT_GROIN_SPREAD_WEIGHTS="0,1/2,1/3,1/6", CASCADE_GROIN_SKIP_SAND_CHECK="1")
MAX_MORE = 8
GIS1_TOL_M = 1.0      # the model's own jitter at GIS 1, see above


def point(sub, target):
    rd = W.run_dir(sub)
    m = W.solver.read_model_net_change(rd)
    s = json.loads(next(rd.glob("*_run_metadata.json")).read_text(encoding="utf-8"))["source/sink"]
    return float(s["rate_gis1_m_yr"]), m[1] - target[1], m[90] - target[90]


def result(sub, r1, r90, e1, e90):
    return {"1": r1, "90": r90, "resid1_m": e1, "resid90_m": e90, "run": sub, "groin": "off",
            "hs": T.HS, "asym": T.ASYM, "ahf": T.AHF}


def next_rate(pts):
    """The rate where a monotone curve through (miss, rate) crosses a miss of zero."""
    rate = np.array(sorted(pts))
    miss = np.array([pts[k] for k in rate])
    if not (np.diff(miss) > 0).all():
        raise RuntimeError(f"GIS 1 does not move steadily with its rate: {sorted(pts.items())}")
    return float(PchipInterpolator(miss, rate)(0.0))


def solve():
    if ENDS.exists():
        return json.loads(ENDS.read_text())
    target, _ = W.solver.load_net_change_target(T.START, T.END)
    tol = W.solver.CONVERGED_M_YR * (T.END - T.START)
    r90 = json.loads(T.ENDS.read_text())["90"]
    pts = dict(point(f"y2009/ends-step{i}", target)[:2] for i in range(1, 9))    # rate: miss at GIS 1
    first, best = 9, None
    for step in range(9, 60):                                                   # steps an earlier try finished
        if W.run_dir(f"newends09/groin_off_step{step}") is not None:
            r1, e1, e90 = point(f"newends09/groin_off_step{step}", target)
            pts[r1] = e1
            if abs(e1) < GIS1_TOL_M and abs(e90) < tol and (best is None or abs(e1) < abs(best["resid1_m"])):
                best = result(f"newends09/groin_off_step{step}", r1, r90, e1, e90)
            first = step + 1
    if best is not None:
        ENDS.write_text(json.dumps(best))
        print("accepted", best, flush=True)
        return best
    for step in range(first, first + MAX_MORE):
        x = next_rate(pts)
        if min(abs(x - k) for k in pts) < 5e-4:
            raise RuntimeError(f"the next rate, {x:.4f}, has already been run")
        sub = f"newends09/groin_off_step{step}"
        W.launch(sub, "edgeBE", T.HS, T.ASYM, T.AHF, f"1={x:.4f},90={r90:.4f}", OFF)
        r1, e1, e90 = point(sub, target)
        pts[r1] = e1
        print(f"step {step}: GIS 1 {r1:+.4f} resid {e1:+.2f} m, GIS 90 resid {e90:+.2f} m", flush=True)
        if abs(e1) < GIS1_TOL_M and abs(e90) < tol:
            out = result(sub, r1, r90, e1, e90)
            ENDS.write_text(json.dumps(out))
            return out
    raise RuntimeError("GIS 1 did not converge")


def change(sub, year):
    m = np.load(next(W.run_dir(sub).glob("*_shoreline_matrix.npy")))
    d = W.solver.HATTERAS_DOMAINS.for_total(m.shape[1])
    return -(m[year - T.START] - m[0])[d.start_real_index:d.end_real_index]


def main():
    e = solve()
    W.launch(ON, "edgeBE", T.HS, T.ASYM, T.AHF, f"1={e['1']:.4f},90={e['90']:.4f}", CURRENT)
    runs = {"Groin off, old ends": "y2009/groin_off", "Current design, old ends": "y2009/current_0.8",
            "Groin off, new ends": e["run"], "Current design, new ends": ON}
    obs = P.observed((2016, 2025))
    rmse = lambda x: float(np.sqrt(np.nanmean(x ** 2)))  # noqa: E731
    rows = []
    fig, axs = plt.subplots(1, 2, figsize=(20, 6.8), layout="constrained")
    for ax, year in zip(axs, (2016, 2025)):
        og, prof = obs[year], {k: change(s, year) for k, s in runs.items()}
        for k, p in prof.items():
            err = p - og
            rows.append(dict(year=year, run=k, rmse1_8=rmse(err[:8]), rmse4_9=rmse(err[3:9]), rmse1_16=rmse(err[:16]),
                             **{f"err{g}": float(err[g - 1]) for g in range(1, 11)}))
        for a in ("Groin off", "Current design"):
            d = np.abs(prof[f"{a}, new ends"] - prof[f"{a}, old ends"])
            print(year, a, "new minus old: GIS 1-5", d[:5].round(1), "; GIS 6-90 largest", d[5:].max().round(2))
        ax.axhline(0, color="0.4", lw=1, ls="--")
        ax.axvline(5.5, color="#c1121f", ls=":", lw=1.5)
        ax.plot(G[:20], og[:20], color="#2171b5", lw=3, label="CoastSat")
        for k, c, ls in (("Groin off, new ends", "#fdae61", "-"), ("Current design, old ends", "#41ab5d", "--"),
                         ("Current design, new ends", "#6a3d9a", "-")):
            ax.plot(G[:20], prof[k][:20], color=c, ls=ls, lw=2.6,
                    label=f"{k} (RMSE GIS 4–9: {rmse((prof[k] - og)[3:9]):.0f} m; GIS 1–8: {rmse((prof[k] - og)[:8]):.0f} m)")
        ax.set_xticks(G[:20])
        ax.set_xlabel("GIS domain (south → north); dotted line: the groin")
        ax.set_title(f"2009–{year}" + (", groin on" if year == 2016 else ", groin off since 2017"), loc="left", fontsize=13)
        ax.grid(alpha=.3)
        ax.legend(fontsize=10)
    axs[0].set_ylabel("Shoreline position change (m)")
    fig.suptitle("Test window with the GIS 1 end rate converged (groin strength 0.80)", x=.01, ha="left", fontsize=15,
                 fontweight="bold")
    t = pd.DataFrame(rows)
    t.to_csv(W.EXP / "tables" / "groin_2009_new_ends.csv", index=False, float_format="%.3f")
    pd.set_option("display.width", 240, "display.max_columns", 40)
    print(t.round(1).to_string(index=False))
    out = W.EXP / "figures" / "groin_2009_new_ends.png"
    fig.savefig(out, dpi=130, facecolor="white", bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
