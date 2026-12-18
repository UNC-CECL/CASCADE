"""
How far landward of the dune toe the lidar crest is searched, and what that does to the C1/C2 dune-loss fit.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/dunes/HAT_crest_band_sensitivity.py

Hannah, 2026-12-11: "widen the search band and refit". HAT_storm_lidar_runup.classify() takes the crest as the
highest pre-storm cell within CREST_CELLS (8 = 80 m) of the toe. On Isabel 2003, 42% of the overtopped profiles have
that maximum on the band's landward edge, half with higher ground just beyond: the "crest" is on the dune face, D is
too low, Rnorm too high, and the "loss" is partly face erosion. Rules compared, all through the same classify():
    band80   the current 80 m (must reproduce the tables the adopted C was fitted to)
    climb    80 m, then, when the maximum is on the edge, follow the slope landward while it keeps rising (to 200 m):
             the front dune's own crest, without jumping to a dune row behind it
    band120  a fixed 120 m
    band160  a fixed 160 m
Affected pairs: everything built with classify() (Isabel 2003, Floyd 1999, Nor'Ida 2009, Dennis 1998-99,
Isabel 2001-04, and HAT_storm_lidar_pairs_extra.py's Irene, Sandy, Matthew, Florence). Dorian 2019 (USGS morphology
transects, crest searched to 20 m past the known June crest) is kept as it is under every rule.
The shared scripts are not edited: the band is set per call. Each rule is refitted as option C (HAT_dune_loss_fit
fit_all: every profile of the three fitted storms + zero-loss anchors, 200 bootstraps) and scored on all ten pairs.
Writes experiments/2026-12-11-crest-band-sensitivity/tables/ (profiles per rule, fits, per-pair scores) and
figures/crest_band_fit.png. The adopted C and its tables are not touched.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-11
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[2] / "input_prep" / "13-barrier3d-parameters" / "1-dune-loss-c1c2" / "2-lidar-fit"))
sys.path.insert(0, str(HERE.parent / "storms"))
import HAT_dune_loss_fit as F  # noqa: E402
import HAT_dune_loss_validation as V  # noqa: E402
import HAT_storm_lidar_pairs_extra as E  # noqa: E402
import HAT_storm_lidar_runup as L  # noqa: E402
from site_layer import hat_figure_style as H  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
OUT = V.EXP / "2026-12-11-crest-band-sensitivity"
RULES = ("band80", "climb", "band120", "band160")
CLIMB_MAX = 20                  # cells: the climb stops 200 m from the toe at most
STORMS = {   # validation name: (builder, key)
    "Isabel 2003": ("L", "isabel"), "Floyd 1999": ("L", "floyd"), "Nor'Ida 2009": ("L", "norida"),
    "Dennis 1998-99": ("L", "dennis"), "Isabel 2001-04": ("L", "isabel_2001_2004"),
    "Irene 2009-11": ("E", "irene"), "Sandy 2011-12": ("E", "sandy"), "Matthew 2014-16": ("E", "matthew"),
    "Florence 2017-18": ("E", "florence"),
}
FITTED = ("Isabel 2003", "Floyd 1999", "Dorian 2019")
RULE_C = {"band80": "0.45", "climb": "#2166ac", "band120": "#fdae61", "band160": "#d7191c"}
RULE_LAB = {"band80": "80 m (current)", "climb": "80 m + climb to the peak", "band120": "120 m", "band160": "160 m"}
# -----------------------------------------------------------------------------


def pair_L(key):
    """(pre, post shifted, {profile: toe}) per GIS, as HAT_storm_lidar_runup.run() builds them (1996 toe picks)."""
    picks = pd.read_csv(L.P.EXPORT / "dune_source_rows.csv")
    d1 = picks[picks.dune_row == 1]
    grids, shifts = {}, {}
    for g, (pre, post) in L.surveys(key).items():
        if not np.isfinite(pre).any() or not np.isfinite(post).any():
            continue
        toes = {int(j): int(t) for j, t in
                d1[d1.domain == g].set_index("alongshore_profile").full_source_row_zero_based.items()}
        back = np.zeros_like(pre, bool)
        for j, t in toes.items():
            back[j, t + L.DATUM_FROM:] = True
        both = back & np.isfinite(pre) & np.isfinite(post)
        shifts[g] = float(np.median((post - pre)[both])) if both.sum() >= L.DATUM_MIN_CELLS else np.nan
        grids[g] = (pre, post, toes)
    island = float(np.nanmedian(list(shifts.values())))
    return {g: (a, b - (shifts[g] if np.isfinite(shifts[g]) else island), t) for g, (a, b, t) in grids.items()}


def pair_E(key):
    """The same for HAT_storm_lidar_pairs_extra.run(): toes re-picked at the berm on the pre-storm survey."""
    pre_src, post_src, _, _ = E.PAIRS[key]
    gr = E.grids()
    pre, post = E.side(pre_src, gr), E.side(post_src, gr)
    grids, shifts = {}, {}
    for g in gr:
        a, b = pre[g], post[g]
        if not np.isfinite(a).any() or not np.isfinite(b).any():
            continue
        toes = {j: E.toe_of(a[j]) for j in range(a.shape[0])}
        toes = {j: t for j, t in toes.items() if t is not None}
        back = np.zeros_like(a, bool)
        for j, t in toes.items():
            back[j, t + E.L.DATUM_FROM:] = True
        both = back & np.isfinite(a) & np.isfinite(b)
        shifts[g] = float(np.median((b - a)[both])) if both.sum() >= E.L.DATUM_MIN_CELLS else np.nan
        grids[g] = (a, b, toes)
    island = float(np.nanmedian(list(shifts.values())))
    return {g: (a, b - (shifts[g] if np.isfinite(shifts[g]) else island), t) for g, (a, b, t) in grids.items()}


def band_for(rule, pre, toe):
    if rule.startswith("band"):
        return int(rule[4:]) // 10
    n = 8
    seg = pre[toe:toe + n + 1]
    if len(seg) == n + 1 and np.isfinite(seg).all() and int(np.argmax(seg)) == n:
        while (n < CLIMB_MAX and toe + n + 1 < len(pre) and np.isfinite(pre[toe + n + 1])
               and pre[toe + n + 1] > pre[toe + n]):
            n += 1
    return n


def profiles(pair, rule):
    rows = []
    base, climb = L.CREST_CELLS, L.CREST_CLIMB
    L.CREST_CLIMB = False           # the band is set here per profile; classify() must not climb on top of it
    try:
        for g, (pre, post, toes) in pair.items():
            for j, t in toes.items():
                n = band_for(rule, pre[j], t)
                L.CREST_CELLS = n
                r = L.classify(pre[j], post[j], t)
                if r:
                    seg = pre[j, t:t + n + 1]
                    rows.append(dict(gis=g, profile=j, band_cells=n,
                                     crest_on_edge=int(np.argmax(seg)) == n, **r))
    finally:
        L.CREST_CELLS, L.CREST_CLIMB = base, climb
    return pd.DataFrame(rows)


def with_rnorm(t, name):
    win = V.EVENTS[name][1]
    R = F.rhigh(win)
    t = t[t.crest_m > L.MHW + 0.5].copy()
    t["event"], t["rhigh_m"] = name, R
    t["rnorm"] = (R - L.MHW) / (t.crest_m - L.MHW)
    t["f_obs"] = (-t.crest_change_m / (t.crest_m - L.MHW)).clip(lower=0, upper=1)
    t["fitted"] = name in FITTED
    t["group"] = V.EVENTS[name][2]
    return t


def main():
    H.apply_style()
    (OUT / "tables").mkdir(parents=True, exist_ok=True)
    (OUT / "figures").mkdir(parents=True, exist_ok=True)
    dor = pd.read_csv(L.MORPH_DIR / "tables" / "dorian_dem_profiles.csv")
    dor = with_rnorm(dor[["crest_m", "crest_change_m", "regime"]].dropna(), "Dorian 2019")
    allp = {r: [dor.assign(band_cells=np.nan, crest_on_edge=False)] for r in RULES}
    for name, (b, key) in STORMS.items():
        print(f"\n== {name}", flush=True)
        pair = pair_L(key) if b == "L" else pair_E(key)
        for r in RULES:
            t = with_rnorm(profiles(pair, r), name)
            allp[r].append(t)
            o = t[t.rnorm > 1]
            print(f"  {r:8s} {len(t):5d} profiles, {len(o):4d} Rnorm>1, crest on edge {t.crest_on_edge.mean():.0%} "
                  f"(Rnorm>1: {o.crest_on_edge.mean() if len(o) else np.nan:.0%}), mean loss Rnorm>1 "
                  f"{o.f_obs.mean() if len(o) else np.nan:.3f}", flush=True)
        del pair
    fits, scores, curves = [], [], {}
    for r in RULES:
        d = pd.concat(allp[r], ignore_index=True)
        d.to_csv(OUT / "tables" / f"profiles_{r}.csv", index=False, float_format="%.4f")
        p, boot, u = F.fit_all(d)
        c1, c2 = np.percentile(boot, [5, 95], axis=0).T
        fits.append(dict(rule=r, n_fitted=len(u), n_fitted_rnorm_gt1=int((u.rnorm > 1).sum()), C1=p[0], C2=p[1],
                         C1_p05=c1[0], C1_p95=c1[1], C2_p05=c2[0], C2_p95=c2[1],
                         **{f"loss_at_{x}": float(F.dloss_smooth(x, *p)) for x in (1.1, 1.5, 2.0)},
                         crest_on_edge_fitted_rnorm_gt1=float(u[u.rnorm > 1].crest_on_edge.mean())))
        curves[r] = (p, boot)
        o = d[d.rnorm > 1]
        for name, g in o.groupby("event"):
            pred = F.dloss_smooth(g.rnorm, *p)
            scores.append(dict(rule=r, event=name, group=g.group.iloc[0], fitted=name in FITTED, n=len(g),
                               rnorm_median=g.rnorm.median(), obs_mean=g.f_obs.mean(), pred_mean=pred.mean(),
                               rmse=float(np.sqrt(np.mean((pred - g.f_obs) ** 2)))))
        pred = F.dloss_smooth(o.rnorm, *p)
        scores.append(dict(rule=r, event="all pairs", group="all", fitted=False, n=len(o),
                           rnorm_median=o.rnorm.median(), obs_mean=o.f_obs.mean(), pred_mean=pred.mean(),
                           rmse=float(np.sqrt(np.mean((pred - o.f_obs) ** 2)))))
    fits, scores = pd.DataFrame(fits), pd.DataFrame(scores)
    fits.to_csv(OUT / "tables" / "crest_band_fits.csv", index=False, float_format="%.4f")
    scores.to_csv(OUT / "tables" / "crest_band_scores.csv", index=False, float_format="%.4f")
    print("\n", fits.round(3).to_string(index=False))
    print("\n", scores.pivot_table(index="event", columns="rule", values=["n", "obs_mean", "pred_mean"]).round(3)
          .to_string())

    # figure: fitted curves and bin means per rule
    rs = np.linspace(0.01, 2.6, 300)
    fig, axs = plt.subplots(1, 2, figsize=H.figsize("double", height=3.6), gridspec_kw=dict(wspace=0.3))
    for r in RULES:
        p, boot = curves[r]
        fb = np.array([F.dloss_smooth(rs, *b) for b in boot])
        axs[0].fill_between(rs, *np.percentile(fb, [5, 95], axis=0), color=RULE_C[r], alpha=0.18, lw=0)
        axs[0].plot(rs, F.dloss_smooth(rs, *p), color=RULE_C[r], lw=1.8,
                    label=f"{RULE_LAB[r]}: C1 {p[0]:.1f}, C2 {p[1]:.2f}")
        d = pd.concat(allp[r], ignore_index=True)
        u = d[d.fitted]
        b = u.groupby(pd.cut(u.rnorm, [0, .4, .6, .8, 1, 1.2, 1.4, 1.7, 2.0, 2.6]), observed=True).f_obs.agg(
            ["mean", "size"])
        b = b[b["size"] >= 5]
        axs[1].plot([iv.mid for iv in b.index], b["mean"], "o-", color=RULE_C[r], ms=4, lw=1, label=RULE_LAB[r])
    for ax in axs:
        ax.plot(rs, F.dloss_smooth(rs, *F.C_DEFAULT), "--", color="0.6", lw=1, label="Barrier3D default")
        ax.axvline(1, color=H.INK_MUTED, lw=0.6)
        ax.set_xlim(0, 2.6)
        ax.set_ylim(0, 0.2)
        ax.set_xlabel("Rnorm = Rhigh / crest height")
        ax.grid(True)
    axs[0].set_ylabel("Loss per storm")
    axs[0].set_title("(a) Fitted curve per crest rule (5-95%)", loc="left")
    axs[1].set_title("(b) Mean loss per Rnorm bin, 3 fitted storms", loc="left")
    axs[0].legend(fontsize=6.3, loc="upper left")
    H.caption(fig, "Sensitivity of the C1/C2 dune-loss fit to how far landward of the dune toe the pre-storm crest is "
                   "searched on the lidar profiles (HAT_storm_lidar_runup.classify()): 80 m (current; the adopted C), "
                   "80 m then following the slope up to the front dune's peak when the maximum lies on the band edge, "
                   "and fixed 120 and 160 m bands. Dorian 2019 profiles (USGS morphology transects) are the same "
                   "under every rule. (a) Option C refitted per rule on the three fitted storms (every profile plus "
                   "Goldstein and Moore zero-loss points; band = 5-95% of 200 bootstraps). (b) Observed mean loss per "
                   "Rnorm bin (bins with at least five profiles). Dashed: Barrier3D default (C1 8.8, C2 4.6).")
    H.save(fig, OUT / "figures" / "crest_band_fit.png", bbox_inches="tight", close=True)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
