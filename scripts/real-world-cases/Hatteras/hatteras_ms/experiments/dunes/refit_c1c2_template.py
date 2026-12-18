"""
Template: refit Barrier3D's dune-lowering parameters C1 and C2 on your own before/after storm data.

    python refit_c1c2_template.py my_profiles.csv --mhw 0.26
    python refit_c1c2_template.py --demo          # makes a fake dataset and runs on it, to check the setup

WHAT C1 AND C2 DO
Barrier3D (storm loop) lowers every dune cell that a storm's Rhigh tops by a fraction of its crest height:
    Dloss = Rnorm / (C1 + Rnorm * (Rnorm - C2)),    Rnorm = Rhigh / crest    (both measured above MHW)
Nothing is lowered when Rnorm <= 1. Defaults C1 = 8.8, C2 = 4.6 (Goldstein and Moore 2016).

INPUT: a CSV, one row per cross-shore profile (or dune cell) per storm, all elevations in the same datum (m):
    event            storm name, e.g. "Isabel 2003"
    crest_before_m   highest point of the dune before the storm (from lidar or a DEM)
    crest_after_m    the same point (or the dune's highest point) after the storm
    rhigh_m          the storm's highest total water level (run-up + surge + tide) at that profile
                     (the largest event between the two surveys; use the same run-up formula and beach slope
                      the model uses, or the fit will not carry over to the model)
Pick survey pairs taken just before and just after a storm: a year apart, regrowth and other storms mix in.

METHOD (as used for Hatteras Island, Henry, 2026-12)
1. Observed loss f = (crest_before - crest_after) / (crest_before - MHW), kept between 0 and 1
   (a gain counts as 0: the rule only lowers dunes; growth is a separate parameter).
2. Rnorm = (Rhigh - MHW) / (crest_before - MHW). Crests under MHW + MIN_CREST are dropped (tiny crests blow up Rnorm).
3. Least-squares fit of the curve to every profile, including Rnorm < 1, plus zero-loss anchor points near Rnorm 0
   (Goldstein and Moore 2016: loss -> 0 as Rnorm -> 0). The denominator is kept positive up to Rnorm 3, so the
   curve has no pole. Use --overtopped-only to fit only the profiles with Rnorm > 1 instead.
4. 200 bootstrap resamples give a 5-95% band for the curve and for C1, C2.
5. Check: does the fitted curve pass through the binned medians for each storm? Then run the model with the new
   values and compare crest heights and overwash to the next surveys you did not fit.

Hatteras result: C1 25.1, C2 3.97 (Isabel 2003, Floyd 1999, Dorian 2019; slope 0.06), i.e. less loss per
overtopping than the default (~4% vs ~22% at Rnorm 1.1).

OUTPUT (next to the input CSV, or in --out): c1c2_fit.csv, c1c2_bootstrap.csv, c1c2_profiles.csv, c1c2_fit.png

Needs: numpy, pandas, scipy, matplotlib.
Author: Hannah A. Henry, University of North Carolina at Chapel Hill. Version 2026-12-17.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

# ---- settings you may want to change ---------------------------------------
C_DEFAULT = (8.8, 4.6)          # Barrier3D defaults, also the fit's starting guess
MIN_CREST = 0.5                 # m above MHW; lower crests are dropped
ANCHORS = np.array([0.02, 0.05, 0.1, 0.15, 0.2])   # zero-loss points near Rnorm 0
N_BOOT = 200
BINS = [0, .5, .7, .85, 1, 1.15, 1.3, 1.5, 1.75, 2, 3]
COLORS = ["#d73027", "#4575b4", "#fc8d59", "#1a9850", "#762a83", "#fee090"]
# -----------------------------------------------------------------------------


def dloss(r, c1, c2):
    """Barrier3D's lowering curve (fraction of crest height above MHW)."""
    r = np.asarray(r, float)
    return r / (c1 + r * (r - c2))


def prepare(df, mhw):
    need = {"event", "crest_before_m", "crest_after_m", "rhigh_m"}
    missing = need - set(df.columns)
    if missing:
        raise SystemExit(f"input CSV is missing columns: {sorted(missing)}")
    d = df.dropna(subset=list(need)).copy()
    d = d[d.crest_before_m > mhw + MIN_CREST]
    height = d.crest_before_m - mhw
    d["rnorm"] = (d.rhigh_m - mhw) / height
    d["f_obs"] = ((d.crest_before_m - d.crest_after_m) / height).clip(lower=0, upper=1)
    return d.reset_index(drop=True)


def fit(d, overtopped_only=False):
    if overtopped_only:
        u = d[d.rnorm > 1]

        def res(p, x, y):
            return dloss(x, *p) - y
        bounds = ([0.5, -20], [200, 20])
    else:
        u = d
        grid = np.linspace(0.01, 3, 300)

        def res(p, x, y):
            x = np.r_[x, ANCHORS]
            y = np.r_[y, np.zeros(len(ANCHORS))]
            pen = 10 * np.clip(0.05 - (p[0] + grid * (grid - p[1])).min(), 0, None)  # no pole up to Rnorm 3
            return np.r_[dloss(x, *p) - y, pen]
        bounds = ([0.05, -20], [200, 20])
    if len(u) < 10:
        raise SystemExit(f"only {len(u)} profiles to fit: too few")
    x, y = u.rnorm.to_numpy(), u.f_obs.to_numpy()
    p = least_squares(res, C_DEFAULT, args=(x, y), bounds=bounds).x
    rng = np.random.default_rng(1973)
    boot = []
    for _ in range(N_BOOT):
        i = rng.integers(0, len(u), len(u))
        boot.append(least_squares(res, p, args=(x[i], y[i]), bounds=bounds).x)
    return p, np.array(boot), u


def figure(d, p, boot, path, overtopped_only):
    fig, ax = plt.subplots(figsize=(9, 5.5))
    x = np.linspace(1.0 if overtopped_only else 0.3, 2.6, 200)
    fb = np.array([dloss(x, *b) for b in boot])
    ax.fill_between(x, np.percentile(fb, 5, 0), np.percentile(fb, 95, 0), color="#41b6c4", alpha=.25, lw=0)
    ax.plot(x, dloss(x, *C_DEFAULT), color="0.2", lw=2, ls="--",
            label=f"Barrier3D default (C1 {C_DEFAULT[0]}, C2 {C_DEFAULT[1]})")
    ax.plot(x, dloss(x, *p), color="#1d91c0", lw=2.6, label=f"Fitted (C1 {p[0]:.2f}, C2 {p[1]:.2f}; 5-95% band)")
    for k, (name, g) in enumerate(d.groupby("event", sort=False)):
        s = g.groupby(pd.cut(g.rnorm, BINS), observed=True).f_obs.agg(
            med="median", q25=lambda v: v.quantile(.25), q75=lambda v: v.quantile(.75), n="size")
        s = s[s.n >= 5]
        xm = np.array([iv.mid for iv in s.index]) + 0.012 * k
        ax.errorbar(xm, s.med, yerr=[s.med - s.q25, s.q75 - s.med], fmt="o", ms=6, capsize=2, lw=1,
                    color=COLORS[k % len(COLORS)], label=f"{name}: median and quartiles per Rnorm bin")
    ax.axvline(1, color="0.7", lw=1)
    ax.text(0.98, .3, "Rhigh below crest:\nBarrier3D lowers nothing", ha="right", fontsize=8.5, color="0.4")
    ax.set_xlim(.3, 2.6)
    ax.set_ylim(-.02, .7)
    ax.set_xlabel("Rnorm = Rhigh / crest elevation (both above MHW)")
    ax.set_ylabel("Crest lowering per storm (fraction of crest above MHW)")
    ax.set_title("Dune lowering when a storm overtops: observed vs Barrier3D's rule", loc="left", fontweight="bold")
    ax.grid(color="0.93")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=8.5, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def demo_data(mhw):
    """Fake profiles drawn around C1 25, C2 4, for checking the script runs."""
    rng = np.random.default_rng(0)
    rows = []
    for name, rh in (("Storm A", 3.2), ("Storm B", 2.6)):
        crest = mhw + rng.uniform(1.5, 5, 400)
        rn = (rh - mhw) / (crest - mhw)
        f = np.clip(dloss(rn, 25, 4) + rng.normal(0, 0.03, rn.size), 0, 1)
        rows.append(pd.DataFrame(dict(event=name, crest_before_m=crest,
                                      crest_after_m=crest - f * (crest - mhw), rhigh_m=rh)))
    return pd.concat(rows, ignore_index=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("csv", nargs="?", help="profile table (see the header of this script)")
    ap.add_argument("--mhw", type=float, default=0.0, help="MHW in the data's datum, m (default 0)")
    ap.add_argument("--out", help="output folder (default: next to the CSV)")
    ap.add_argument("--overtopped-only", action="store_true", help="fit only profiles with Rnorm > 1")
    ap.add_argument("--demo", action="store_true", help="run on a fake dataset")
    a = ap.parse_args()

    if a.demo:
        raw, out = demo_data(a.mhw), Path(a.out or "c1c2_demo")
    elif a.csv:
        raw, out = pd.read_csv(a.csv), Path(a.out or Path(a.csv).parent)
    else:
        ap.error("give a CSV or --demo")
    out.mkdir(parents=True, exist_ok=True)

    d = prepare(raw, a.mhw)
    p, boot, u = fit(d, a.overtopped_only)
    print(f"{len(u)} profiles fitted ({u.event.value_counts().to_dict()})")
    print(f"fitted C1 {p[0]:.2f}, C2 {p[1]:.2f}   (5-95%: C1 {np.percentile(boot[:, 0], 5):.2f}-"
          f"{np.percentile(boot[:, 0], 95):.2f}, C2 {np.percentile(boot[:, 1], 5):.2f}-"
          f"{np.percentile(boot[:, 1], 95):.2f})")

    rs = np.array([1.05, 1.25, 1.5, 2.0])
    fb = np.array([dloss(rs, *b) for b in boot])
    summ = pd.DataFrame(dict(rnorm=rs, default=dloss(rs, *C_DEFAULT), fitted=dloss(rs, *p),
                             fitted_p05=np.percentile(fb, 5, 0), fitted_p95=np.percentile(fb, 95, 0)))
    print("\nloss per storm (fraction of crest above MHW):")
    print(summ.round(3).to_string(index=False))

    summ.to_csv(out / "c1c2_fit.csv", index=False, float_format="%.4f")
    pd.DataFrame(boot, columns=["C1", "C2"]).to_csv(out / "c1c2_bootstrap.csv", index=False, float_format="%.4f")
    d.to_csv(out / "c1c2_profiles.csv", index=False, float_format="%.4f")
    figure(d, p, boot, out / "c1c2_fit.png", a.overtopped_only)
    print(f"\nwrote tables and c1c2_fit.png to {out.resolve()}")
    print(f"Barrier3D input: set C1 = {p[0]:.2f} and C2 = {p[1]:.2f} in the parameter file.")


if __name__ == "__main__":
    main()
