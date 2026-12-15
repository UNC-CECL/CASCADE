"""
Groin on vs off against CoastSat for 2009-2016, the part of the test window when the groin is working.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/waves/HAT_groin_2009_2016_figure.py

Hannah, 2026-12-15: "yes make the 2009-2016 plot with groin on and off". The groin is off from 2017 in the 2009-2025
runs and its fillet is mostly gone within a year, so 2025 hardly shows it. No new runs: the saved 2009-2025 shorelines
are read at 2016, the last year with the groin on. CoastSat is the calendar-2016 mean less the calendar-2009 mean per
transect (coastsat_mean_shoreline.window_means, at least 5 positions, as the 2009 and 2025 means), then the domain
median, as the other position-change figures. Also scored on GIS 4-9, beside the groin: GIS 1-3 carry the Cape Point end
rate, which is solved on 2009-2025 and far too large for these years. Check: the same steps for 2025 give the saved 2009-2025 target. Writes
tables/groin_2009_2016.csv and figures/groin_2009_2016.png.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-15
"""
from __future__ import annotations

import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import HAT_groin_2009_test as T  # noqa: E402

W = T.W
sys.path.insert(0, str(W._HAT / "input_prep" / "5-scr" / "1-observations" / "mean_shoreline"))
import coastsat_mean_shoreline as C  # noqa: E402

END, MIN_OBS = 2016, 5
RUNS = {"Groin off": ("y2009/groin_off", "#fdae61", "-"), "Plain groin, 0.75": ("y2009/plain_groin_0.75", None, None),
        "Previous design, 0.75": ("y2009/fillet_1-2", "#41ab5d", "--"),
        "Current design, 0.80": ("y2009/current_0.8", "#6a3d9a", "-")}
G = np.arange(1, 91)


def observed(years):
    lookup = pd.read_csv(C.transect_lookup()).dropna(subset=["domain_number"])
    geometry = C.transect_geometry(set(lookup["transect_id"]))
    mean = {}
    for y in (2009, *years):
        d, _ = C.window_means(lookup, geometry, C.Window.from_dates(f"{y}-01-01", f"{y}-12-31"), MIN_OBS)
        d = d[d.included & d.domain_number.between(1, 90)].set_index("transect_id")
        mean[y] = d.mean_chainage_m
        dom = d.domain_number if y == 2009 else dom
    out = {}
    for y in years:
        ch = (mean[y] - mean[2009]).dropna()
        out[y] = ch.groupby(dom.reindex(ch.index)).median().reindex(G).to_numpy()
        print(f"CoastSat {y} - 2009: {len(ch)} transects")
    return out


def model(sub):
    m = np.load(next(W.run_dir(sub).glob("*_shoreline_matrix.npy")))
    d = W.solver.HATTERAS_DOMAINS.for_total(m.shape[1])
    return -(m[END - 2009] - m[0])[d.start_real_index:d.end_real_index]


def main():
    obs = observed((END, 2025))
    saved = T.coastsat_2009()
    print("2025 check, largest difference from the saved target:",
          round(float(np.nanmax(np.abs(obs[2025] - [saved.get(i, np.nan) for i in G]))), 3), "m")
    og = obs[END]
    prof = {k: model(v[0]) for k, v in RUNS.items()}
    rmse = lambda x: float(np.sqrt(np.nanmean(x ** 2)))  # noqa: E731
    t = pd.DataFrame([dict(run=k, rmse1_8=rmse((p - og)[:8]), rmse1_16=rmse((p - og)[:16]), rmse4_9=rmse((p - og)[3:9]),
                           gap6_8=float(np.nanmean((p - og)[5:8])),
                           **{f"err{g}": float((p - og)[g - 1]) for g in range(1, 14)}) for k, p in prof.items()])
    t.to_csv(W.EXP / "tables" / "groin_2009_2016.csv", index=False, float_format="%.3f")
    pd.set_option("display.width", 240, "display.max_columns", 40)
    print("CoastSat", np.round(og[:16], 1))
    print(t.round(1).to_string(index=False))
    fig, ax = plt.subplots(figsize=(12.5, 6.2), layout="constrained")
    ax.axhline(0, color="0.4", lw=1, ls="--")
    ax.axvline(5.5, color="#c1121f", ls=":", lw=1.5)
    ax.plot(G[:20], og[:20], color="#2171b5", lw=3, label="CoastSat")
    for k, (_, c, ls) in RUNS.items():
        if c:
            ax.plot(G[:20], prof[k][:20], color=c, ls=ls, lw=2.6,
                    label=f"{k} (RMSE GIS 4–9: {t.set_index('run').rmse4_9[k]:.0f} m; "
                          f"GIS 1–8: {t.set_index('run').rmse1_8[k]:.0f} m)")
    ax.set_xticks(G[:20])
    ax.set_xlabel("GIS domain (south → north); dotted line: the groin")
    ax.set_ylabel("Shoreline position change 2009–2016 (m)")
    ax.set_title("2009–2016, while the groin is on (designs picked on 1996–2009, unchanged)", loc="left", fontsize=13,
                 fontweight="bold")
    ax.grid(alpha=.3)
    ax.legend(fontsize=10)
    out = W.EXP / "figures" / "groin_2009_2016.png"
    fig.savefig(out, dpi=140, facecolor="white", bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
