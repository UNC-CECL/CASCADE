"""
The groin layouts chosen on 1996-2009, run unchanged on 2009-2025 (the test window).

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/waves/HAT_groin_2009_test.py

Hannah, 2026-12-13: "test it on 2009-2025". Hs 3.0, Tp 7.5, asymmetry 0.55, high-angle 0.49, start 2009. The edgeBE end
rates are solved for this window first (secant on the CoastSat net change at GIS 1 and 90, groin off, as
HAT_wave_grid_on_C.solve_ends but at this climate); then groin off, plain 0.75 and fillet 1/2 1/3 1/6 + loss 0 1/2 1/2
at 0.75, unchanged. The groin is off from the 2017 fill (the runner's end year) in every run. Runs under
runs/y2009/; scores tables/groin_2009_test.csv; figure figures/groin_2009_test.png.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-13
"""
from __future__ import annotations

import json
from concurrent.futures import ThreadPoolExecutor

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import HAT_wave_grid_on_C as W  # noqa: E402
import HAT_groin_difference_figure as F  # noqa: E402

START, END = 2009, 2025
W.BASE_ENV["HAT_START_YEAR"] = str(START)
HS, ASYM, AHF = 3.0, 0.55, 0.49
ENDS = W.EXP / "ends_2009.json"
LAYOUTS = {"Groin off": dict(HAT_GROIN_ENABLED="False"),
           "Plain groin 0.75": dict(HAT_GROIN_STRENGTH="0.75", HAT_GROIN_SPREAD_WEIGHTS="1,0,0",
                                    CASCADE_GROIN_SKIP_SAND_CHECK="1"),
           "Fillet 1/2, 1/3, 1/6 + loss 0, 1/2, 1/2, 0.75": dict(
               HAT_GROIN_STRENGTH="0.75", HAT_GROIN_TRAP_WEIGHTS="0.5,0.333,0.167",
               HAT_GROIN_SPREAD_WEIGHTS="0,0.5,0.5", CASCADE_GROIN_SKIP_SAND_CHECK="1")}
G = np.arange(1, 21)


def solve_ends():
    if ENDS.exists():
        return json.loads(ENDS.read_text())
    target, _ = W.solver.load_net_change_target(START, END)
    years = END - START
    tol = W.solver.CONVERGED_M_YR * years
    off = dict(HAT_GROIN_ENABLED="False")
    model = W.solver.read_model_net_change(W.launch("y2009/ends-zeroBE", "zeroBE", HS, ASYM, AHF, extra=off))
    hist = {g: [(0.0, model[g] - target[g])] for g in target}
    for step in range(1, W.MAX_STEPS + 1):
        rates = {}
        for g, pts in hist.items():
            gain = W.solver.NOMINAL_GAIN * years
            if len(pts) > 1:
                (x0, r0), (x1, r1) = pts[-2], pts[-1]
                if x1 != x0 and r1 != r0:
                    gain = (r1 - r0) / (x1 - x0)
            rates[g] = pts[-1][0] if (len(pts) > 1 and abs(pts[-1][1]) < tol) else pts[-1][0] - pts[-1][1] / gain
        override = ",".join(f"{g}={r:.4f}" for g, r in sorted(rates.items()))
        rd = W.launch(f"y2009/ends-step{step}", "edgeBE", HS, ASYM, AHF, override=override, extra=off)
        model = W.solver.read_model_net_change(rd)
        imposed = json.loads(next(rd.glob("*_run_metadata.json")).read_text(encoding="utf-8"))["source/sink"]
        for g in target:
            hist[g].append((float(imposed[f"rate_gis{g}_m_yr"]), model[g] - target[g]))
        print(f"step {step}: " + "  ".join(f"GIS {g} {hist[g][-1][0]:+.3f} resid {hist[g][-1][1]:+.2f} m"
                                           for g in sorted(target)), flush=True)
        if all(abs(hist[g][-1][1]) < tol for g in target):
            break
    best = {g: min(hist[g][1:], key=lambda p: abs(p[1]))[0] for g in target}
    ENDS.write_text(json.dumps({str(g): v for g, v in best.items()}))
    return {str(g): v for g, v in best.items()}


def coastsat_2009():
    RP = F.B.RP
    cs = RP.build_coastsat_series([RP.CoastSatDataset(label="x", period_start=START, rate_col="net_change_m",
                                   csv_path=str(RP.net_change_dir(START, END) / f"transect_net_change_{START}_{END}.csv"))],
                                  active_period_start=START, lowess_config=RP.N.LOWESS_CONFIG,
                                  domains=RP.HATTERAS_DOMAINS)
    mx, my = RP.N._domain_median([c for c in cs if c["active"]][0])
    return {int(round(x)): float(y) for x, y in zip(mx, my) if np.isfinite(y)}


def folder(name):
    return "y2009/" + name.split(",")[0].replace(" ", "_").replace("/", "-").lower()


def main():
    e = solve_ends()
    ov = f"1={e['1']:.4f},90={e['90']:.4f}"
    print("ends 2009-2025:", ov)
    with ThreadPoolExecutor(1) as ex:   # one at a time (memory, 2026-12-14)
        list(ex.map(lambda kv: W.launch(folder(kv[0]), "edgeBE", HS, ASYM, AHF, override=ov, extra=kv[1]),
                    LAYOUTS.items()))
    obs = coastsat_2009()
    og = np.array([obs.get(i, np.nan) for i in G])
    all90 = np.arange(1, 91)
    rows, prof = [], {}
    for name in LAYOUTS:
        mc = W.solver.read_model_net_change(W.run_dir(folder(name)))
        p = np.array([mc[i] for i in G])
        prof[name] = p
        err = p - og
        rows.append(dict(run=name, rmse_gis1_8=float(np.sqrt(np.nanmean(err[:8] ** 2))),
                         rmse_gis1_16=float(np.sqrt(np.nanmean(err[:16] ** 2))),
                         sand_total_m=float(sum(mc[i] for i in all90)),
                         **{f"err{g}": float(err[g - 1]) for g in range(2, 11)}))
    t = pd.DataFrame(rows)
    t["sand_vs_off_m"] = t.sand_total_m - t.sand_total_m.iloc[0]
    t.to_csv(W.EXP / "tables" / "groin_2009_test.csv", index=False)
    print(t.round(1).to_string(index=False))
    fig, ax = plt.subplots(figsize=(12, 6), layout="constrained")
    ax.axhline(0, color="0.4", lw=1, ls="--")
    ax.axvline(5.5, color="#c1121f", ls=":", lw=1.5)
    ax.plot(G, og, color="#6baed6", lw=2.6, label="CoastSat 2009–2025")
    for (name, p), c in zip(prof.items(), ("#fdc38d", "#d94801", "#6a3d9a")):
        ax.plot(G, p, color=c, lw=2.6, label=name)
    ax.set_xticks(G)
    ax.set_xlabel("GIS domain (south → north)")
    ax.set_ylabel("Shoreline position change 2009–2025 (m)")
    ax.set_title("Test window 2009–2025, layouts chosen on 1996–2009 run unchanged (Hs 3.0, high-angle 0.49, "
                 "asymmetry 0.55)", loc="left", fontsize=13, fontweight="bold")
    ax.grid(alpha=.3)
    ax.legend(fontsize=10)
    fig.text(.01, -.03, "Groin off from the 2017 Buxton fill in every run; end rates solved for 2009–2025 with the "
             "groin off.", fontsize=9.5, color="0.35")
    out = W.EXP / "figures" / "groin_2009_test.png"
    fig.savefig(out, dpi=140, facecolor="white", bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
