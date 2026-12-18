"""
Barrier3D's dune-lowering rule fitted to Hatteras: crest loss when a storm overtops a dune, from lidar pairs.

    python scripts/real-world-cases/Hatteras/input_prep/13-barrier3d-parameters/1-dune-loss-c1c2/2-lidar-fit/HAT_dune_loss_fit.py

Hannah, 2026-12-09: "yes do steps 1-3" (step 2: fit C1 and C2 to Hatteras). Barrier3D (barrier3d.py, storm loop)
lowers every dune cell whose crest is under the storm's Rhigh by the fraction
    Dloss = Rnorm / (C1 + Rnorm * (Rnorm - C2)),   Rnorm = Rhigh / crest   (both above MHW)
of its crest elevation above MHW (Goldstein and Moore 2016); defaults C1 = 8.8, C2 = 4.6, never tuned for Hatteras.
Nothing is lowered when Rhigh is under the crest.

Observed: the committee study's lidar/DEM profile tables (2-water-levels/3-lidar-runup/tables, 4-morphology/tables), one row per profile, crest = the
highest point of the dune zone before the storm, crest_change = the same after minus before (m):
    fitted     Isabel 2003 (EAARL 16 -> 21 Sep), Floyd 1999 (ATM 9 -> 18 Sep), Dorian 2019 (SfM DEMs 30 Aug -> 8 Sep)
    shown only Dennis 1999 (ATM Sep 1998 -> Sep 1999: a year of storms and regrowth)
Rhigh: the 1997-2024 storm series at slope SLOPE, the largest event in the storm's window (2-water-levels/
storms_1997_2024). Observed fraction f = -crest_change / (crest - MHW); a gain counts as 0 (Barrier3D's rule can only
lower; growth is separate). Fit by least squares on the profiles with Rnorm > 1, both events pooled; 200 bootstrap
resamples for the spread. This pooled fit is the loss to expect wherever the island-wide Rhigh tops a crest (some of
those dunes were not overwashed). The loss of the dunes the lidar itself classes as overwashed is tabulated and drawn
(diamonds) separately: that is the physical loss per overwash. Writes STUDY/8-dune-parameters/dune_loss/{tables,figures}/.

    --all   Goldstein and Moore (2016) style (Hannah, 2026-12-09: "refit including the points below 1 like Goldstein
            and Moore"): fit the smooth curve (no cut-off at Rnorm 1) to every fitted profile, below 1 included, plus
            zero-loss anchor points near Rnorm 0 (their constraint dD/D -> 0 as R/D -> 0); the denominator is kept
            positive up to Rnorm 3. Barrier3D still applies the curve only above 1. Files get the suffix _gm.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-09
"""
from __future__ import annotations

import glob
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

_HAT = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT / "hatteras_ms" / "experiments" / "storms"))
import HAT_storm_lidar_runup as L  # noqa: E402

TAB, MTAB = L.LIDAR_DIR / "tables", L.MORPH_DIR / "tables"   # lidar run-up; Dorian DEM in 4-morphology
SERIES = L.SERIES_DIR
OUT = L.STUDY / "8-dune-parameters" / "dune_loss"
SLOPE = 0.06
C_DEFAULT = (8.8, 4.6)
EVENTS = {  # name: (profile table, storm window, fitted)
    "Isabel 2003": ("isabel_lidar_runup_profiles.csv", ("2003-09-01", "2003-09-25"), True),
    "Floyd 1999": ("floyd_lidar_runup_profiles.csv", ("1999-09-06", "1999-09-18"), True),
    "Dorian 2019": ("dorian_dem_profiles.csv", ("2019-08-28", "2019-09-10"), True),
    "Dennis 1999 (annual pair)": ("dennis_lidar_runup_profiles.csv", ("1999-08-25", "1999-09-08"), False),
}
BINS = [0, .5, .7, .85, 1, 1.15, 1.3, 1.5, 1.75, 2, 3]
EV_C = {"Isabel 2003": "#d73027", "Floyd 1999": "#4575b4", "Dorian 2019": "#fc8d59",
        "Dennis 1999 (annual pair)": "0.6"}
# -----------------------------------------------------------------------------


ALL = "--all" in sys.argv
SUF = "_gm" if ALL else ""
ANCHORS = np.array([0.02, 0.05, 0.1, 0.15, 0.2])   # Goldstein and Moore's added points: no loss as Rnorm -> 0


def dloss(r, c1, c2):
    r = np.asarray(r, float)
    return np.where(r > 1, r / (c1 + r * (r - c2)), 0.0)


def dloss_smooth(r, c1, c2):
    r = np.asarray(r, float)
    return r / (c1 + r * (r - c2))


def rhigh(window, slope=SLOPE):
    s = pd.read_csv(glob.glob(str(SERIES / f"b{slope:.2f}" / "*_summary.csv"))[0], parse_dates=["StartTime", "EndTime"])
    w = s[(s.EndTime >= window[0]) & (s.StartTime <= window[1])]
    return float(w.Rhigh.max() * 10 + L.MHW)


def load(slope=SLOPE):
    out = []
    for name, (f, win, fit) in EVENTS.items():
        t = pd.read_csv((MTAB if (MTAB / f).exists() else TAB) / f)[["crest_m", "crest_change_m", "regime"]].dropna(subset=["crest_m", "crest_change_m"])
        R = rhigh(win, slope)
        t = t[t.crest_m > L.MHW + 0.5]
        t["event"], t["fitted"], t["rhigh_m"] = name, fit, R
        t["rnorm"] = (R - L.MHW) / (t.crest_m - L.MHW)
        t["f_obs"] = (-t.crest_change_m / (t.crest_m - L.MHW)).clip(lower=0, upper=1)
        out.append(t)
    return pd.concat(out, ignore_index=True)


def fit(d):
    if ALL:
        return fit_all(d)
    u = d[d.fitted & (d.rnorm > 1)]
    res = lambda p, x, y: dloss(x, *p) - y  # noqa: E731
    p = least_squares(res, C_DEFAULT, args=(u.rnorm.to_numpy(), u.f_obs.to_numpy()),
                      bounds=([0.5, -20], [200, 20])).x
    rng = np.random.default_rng(1973)
    boot = []
    for _ in range(200):
        v = u.sample(len(u), replace=True, random_state=rng.integers(1e9))
        boot.append(least_squares(res, p, args=(v.rnorm.to_numpy(), v.f_obs.to_numpy()),
                                  bounds=([0.5, -20], [200, 20])).x)
    return p, np.array(boot), u


def fit_all(d):
    u = d[d.fitted]
    grid = np.linspace(0.01, 3, 300)

    def res(p, x, y):
        x = np.r_[x, ANCHORS]
        y = np.r_[y, np.zeros(len(ANCHORS))]
        den = p[0] + grid * (grid - p[1])
        pen = 10 * np.clip(0.05 - den.min(), 0, None)   # no pole or sign flip up to Rnorm 3
        return np.r_[dloss_smooth(x, *p) - y, pen]

    kw = dict(bounds=([0.05, -20], [200, 20]))
    p = least_squares(res, C_DEFAULT, args=(u.rnorm.to_numpy(), u.f_obs.to_numpy()), **kw).x
    rng = np.random.default_rng(1973)
    boot = []
    for _ in range(200):
        v = u.sample(len(u), replace=True, random_state=rng.integers(1e9))
        boot.append(least_squares(res, p, args=(v.rnorm.to_numpy(), v.f_obs.to_numpy()), **kw).x)
    return p, np.array(boot), u


def main():
    d = load()
    p, boot, u = fit(d)
    rs = np.array([0.5, 0.8, 1.05, 1.25, 1.5, 2.0]) if ALL else np.array([1.05, 1.25, 1.5, 2.0])
    (OUT / "tables").mkdir(parents=True, exist_ok=True)
    print(f"slope {SLOPE}: {len(u)} {'profiles (all Rnorm)' if ALL else 'overtopped profiles'} fitted "
          f"({u.event.value_counts().to_dict()})")
    print(f"fitted C1 {p[0]:.1f}, C2 {p[1]:.2f}  (default {C_DEFAULT})")
    fb = np.array([dloss_smooth(rs, *b) for b in boot])
    summ = pd.DataFrame(dict(rnorm=rs, default=dloss_smooth(rs, *C_DEFAULT), fitted=dloss_smooth(rs, *p),
                             fitted_p05=np.percentile(fb, 5, axis=0), fitted_p95=np.percentile(fb, 95, axis=0)))
    print(summ.round(3).to_string(index=False))
    # the same with the other slopes' Rhigh (Rnorm moves with the slope)
    alt = []
    for b in L.SLOPES:
        db = load(b)
        pb, _, ub = fit(db)
        alt.append(dict(slope=b, n_fitted=len(ub), C1=pb[0], C2=pb[1],
                        **{f"loss_at_{r}": float(dloss(r, *pb)) for r in (1.05, 1.5)}))
    alt = pd.DataFrame(alt)
    print(alt.round(3).to_string(index=False))
    # profiles the lidar itself classes as overwashed (crest drop > 0.75 m or a deposit behind): the physical loss
    ow = d[d.regime.eq("overwash")].groupby("event", sort=False).agg(
        n=("f_obs", "size"), rnorm_median=("rnorm", "median"), loss_median=("f_obs", "median"),
        loss_q25=("f_obs", lambda v: v.quantile(.25)), loss_q75=("f_obs", lambda v: v.quantile(.75))).reset_index()
    ow["default_at_rnorm"] = dloss(ow.rnorm_median.clip(lower=1.0001), *C_DEFAULT)
    ow.loc[ow.rnorm_median <= 1, "default_at_rnorm"] = 0.0
    print(ow.round(3).to_string(index=False))
    ow.to_csv(OUT / "tables" / f"dune_loss_lidar_overwashed{SUF}.csv", index=False, float_format="%.4f")
    d.to_csv(OUT / "tables" / f"dune_loss_profiles{SUF}.csv", index=False, float_format="%.4f")
    summ.to_csv(OUT / "tables" / f"dune_loss_fit{SUF}.csv", index=False, float_format="%.4f")
    alt.to_csv(OUT / "tables" / f"dune_loss_fit_by_slope{SUF}.csv", index=False, float_format="%.4f")
    pd.DataFrame(boot, columns=["C1", "C2"]).to_csv(OUT / "tables" / f"dune_loss_fit_bootstrap{SUF}.csv", index=False)
    figure(d, p, boot, ow)


def figure(d, p, boot, ow):
    L.apply_style()
    plt.rcParams.update({"font.family": "Arial"})
    fig, ax = plt.subplots(figsize=(10, 6))
    x = np.linspace(0.3 if ALL else 1.0, 2.6, 200)
    fb = np.array([dloss_smooth(x, *b) for b in boot])
    ax.fill_between(x, np.percentile(fb, 5, 0), np.percentile(fb, 95, 0), color="#41b6c4", alpha=.25, lw=0)
    ax.plot(x, dloss_smooth(x, *C_DEFAULT), color="0.2", lw=2.2, ls="--",
            label=f"Barrier3D default (C1 {C_DEFAULT[0]}, C2 {C_DEFAULT[1]})")
    how = "all Rnorm, Goldstein and Moore style" if ALL else "Rnorm > 1"
    ax.plot(x, dloss_smooth(x, *p), color="#1d91c0", lw=2.6,
            label=f"Fitted to Hatteras, {how} (C1 {p[0]:.2f}, C2 {p[1]:.2f}; 5-95%)")
    if ALL:
        ax.plot(x, dloss_smooth(x, 0.5, -11.3), color="#7570b3", lw=1.8, ls=":",
                label="Adopted 2026-12-09, Rnorm > 1 only (C1 0.5, C2 -11.3)")
    off = dict(zip(EVENTS, (-.012, 0, .012, .024)))
    for name, g in d.groupby("event", sort=False):
        g = g.assign(bin=pd.cut(g.rnorm, BINS))
        s = g.groupby("bin", observed=True).f_obs.agg(["median", lambda v: v.quantile(.25), lambda v: v.quantile(.75),
                                                       "size"])
        s.columns = ["med", "q25", "q75", "n"]
        s = s[s.n >= 5]
        xm = np.array([iv.mid for iv in s.index]) + off[name]
        mk = "o" if EVENTS[name][2] else "s"
        ax.errorbar(xm, s.med, yerr=[s.med - s.q25, s.q75 - s.med], fmt=mk, ms=6, color=EV_C[name], capsize=2,
                    lw=1, mfc=EV_C[name] if EVENTS[name][2] else "white",
                    label=f"{name}: median and quartiles per Rnorm bin" + ("" if EVENTS[name][2] else " (not fitted)"))
    for r in ow.itertuples():
        ax.plot(r.rnorm_median, r.loss_median, "D", ms=10, color=EV_C[r.event], mec="black", mew=1.2, zorder=5)
        ax.annotate(f"{r.event.split(' (')[0]}: lidar-overwashed only\n(n={r.n}, median {r.loss_median:.0%})",
                    (r.rnorm_median, r.loss_median), xytext=(8, 4), textcoords="offset points", fontsize=7.5,
                    color="0.25")
    ax.axvline(1, color="0.7", lw=1)
    ax.text(0.98, .30, "Rhigh below crest:\nBarrier3D lowers nothing", ha="right", fontsize=8.5, color="0.4")
    ax.set_xlim(.3, 2.6)
    ax.set_ylim(-.02, .7)
    ax.set_xlabel("Rnorm = Rhigh / crest elevation (both above MHW; Rhigh from the series at slope 0.06)")
    ax.set_ylabel("Crest lowering per storm (fraction of crest elevation above MHW)")
    ax.set_title("Dune lowering when a storm overtops: lidar on Hatteras vs Barrier3D's rule", loc="left",
                 fontsize=12.5, fontweight="bold")
    ax.grid(color="0.93")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=8.5, frameon=False, loc="upper left")
    fig.tight_layout()
    (OUT / "figures").mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "figures" / f"dune_loss_fit{SUF}.png", dpi=200)
    print(f"wrote {OUT / 'figures' / f'dune_loss_fit{SUF}.png'}")


if __name__ == "__main__":
    main()
