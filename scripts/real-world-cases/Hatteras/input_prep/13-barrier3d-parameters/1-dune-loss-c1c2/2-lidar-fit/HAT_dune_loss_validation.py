"""
Out-of-sample checks of the C1/C2 dune-loss fit (HAT_dune_loss_fit.py) on the lidar profiles, as the papers did it.

    python scripts/real-world-cases/Hatteras/input_prep/13-barrier3d-parameters/1-dune-loss-c1c2/2-lidar-fit/HAT_dune_loss_validation.py

Hannah, 2026-12-10: "I want to do all the testing needed for this C1 and C2 values and make sure to look at the papers
to see how it was done", then "add the other pairs". Builds the profiles with HAT_dune_loss_fit.load() (crest change,
Rnorm from the slope-0.06 1997-2024 series) for every storm pair on disk, in two groups:
  tight  flights days to weeks apart: Isabel 2003 (EAARL, GIS 1-19), Floyd 1999, Dorian 2019, Nor'Ida 2009 (3 months)
  long   a year or more, several storms and regrowth between: Dennis 1998-99, Isabel 2001-04 (island-wide),
         Irene 2009-11, Sandy 2011-12, Matthew 2014-16, Florence 2017-18 (HAT_storm_lidar_pairs_extra.py)
For a long pair Rhigh is the largest event between the flights. Then, on the profiles Barrier3D would lower
(series Rnorm > 1):
  1. per-storm fits (Long et al. 2014 found the scaling differs storm to storm);
  2. leave one storm out: fit on the other two, score the held-out storm;
  3. random half split, 200 repeats (Goldstein and Moore 2016 fit on 83 points and tested on 84);
  4. a flat loss (one number) against the C1/C2 curve, to show whether the curve adds anything;
  5. the Goldstein and Moore envelopes (C1 6 / C2 4 upper, 32 / 7 lower) and the default, scored the same way.
Scores on held-out profiles: RMSE and bias of the lowering fraction, and skill against a no-loss baseline
(1 - MSE / MSE of predicting 0; Brier-type, as in Plant and Stockdon 2012 and MEEB). Writes
experiments/2026-12-10-c1c2-validation/tables/dune_loss_validation*.csv.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-10
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

_HAT_DIR = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT_DIR))
from hatteras_paths import WORKSPACE  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import HAT_dune_loss_fit as F  # noqa: E402

EXP = WORKSPACE / "output" / "raw_runs" / "experiments"
EVENTS = {   # name: (profile table, interval or storm window, group)
    "Isabel 2003": ("isabel_lidar_runup_profiles.csv", ("2003-09-01", "2003-09-25"), "tight"),
    "Floyd 1999": ("floyd_lidar_runup_profiles.csv", ("1999-09-06", "1999-09-18"), "tight"),
    "Dorian 2019": ("dorian_dem_profiles.csv", ("2019-08-28", "2019-09-10"), "tight"),
    "Nor'Ida 2009": ("norida_lidar_runup_profiles.csv", ("2009-08-24", "2009-11-29"), "tight"),
    "Dennis 1998-99": ("dennis_lidar_runup_profiles.csv", ("1998-09-07", "1999-09-08"), "long"),
    "Isabel 2001-04": ("isabel_2001_2004_lidar_runup_profiles.csv", ("2001-03-23", "2004-09-25"), "long"),
    "Irene 2009-11": ("irene_lidar_pair_profiles.csv", ("2009-08-25", "2011-08-29"), "long"),
    "Sandy 2011-12": ("sandy_lidar_pair_profiles.csv", ("2011-08-30", "2012-11-10"), "long"),
    "Matthew 2014-16": ("matthew_lidar_pair_profiles.csv", ("2014-06-01", "2016-10-15"), "long"),
    "Florence 2017-18": ("florence_lidar_pair_profiles.csv", ("2017-09-16", "2018-10-02"), "long"),
}
ADOPTED = ("Isabel 2003", "Floyd 1999", "Dorian 2019")      # the three pairs the adopted A was fitted to
OUT = EXP / "2026-12-10-c1c2-validation" / "tables"
BOUNDS = ([0.5, -20], [200, 20])          # as HAT_dune_loss_fit.py
CURVES = {"default (8.8, 4.6)": (8.8, 4.6), "adopted A (0.5, -11.3)": (0.5, -11.3),
          "G&M upper envelope (6, 4)": (6.0, 4.0), "G&M lower envelope (32, 7)": (32.0, 7.0)}
SEED = 1973
# -----------------------------------------------------------------------------


def dloss(c, r):
    return np.clip(r / (c[0] + r * (r - c[1])), 0, 1)


def fit(d):
    res = lambda c, r, f: dloss(c, r) - f   # noqa: E731
    return least_squares(res, (8.8, 4.6), args=(d.rnorm.to_numpy(), d.f_obs.to_numpy()), bounds=BOUNDS).x


def score(pred, f):
    e = pred - f
    return dict(n=len(f), rmse=np.sqrt(np.mean(e ** 2)), bias=e.mean(), skill_vs_zero=1 - np.mean(e ** 2) / np.mean(f ** 2))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    have = {k: v for k, v in EVENTS.items()
            if (F.MTAB / v[0]).exists() or (F.TAB / v[0]).exists()}
    F.EVENTS = {k: (f, w, True) for k, (f, w, _) in have.items()}
    allp = F.load(0.06)
    allp["group"] = allp.event.map({k: v[2] for k, v in have.items()})
    summ = allp.groupby("event").agg(group=("group", "first"), profiles=("rnorm", "size"),
                                     rhigh_m=("rhigh_m", "first"), share_rnorm_gt1=("rnorm", lambda r: (r > 1).mean()),
                                     overwash=("regime", lambda r: (r == "overwash").sum()))
    summ["loss_overwashed_median"] = allp[allp.regime == "overwash"].groupby("event").f_obs.median()
    summ["loss_rnorm_gt1_mean"] = allp[allp.rnorm > 1].groupby("event").f_obs.mean()
    print(summ.round(3).to_string())
    OUT.mkdir(parents=True, exist_ok=True)
    summ.to_csv(OUT / "dune_loss_events.csv", float_format="%.4f")
    allp.to_csv(OUT / "dune_loss_profiles_all_pairs.csv", index=False, float_format="%.4f")
    p = allp[allp.rnorm > 1].copy()
    storms = sorted(p.event.unique())
    rows = []
    for grp, sel in (("adopted 3 storms", p[p.event.isin(ADOPTED)]), ("tight pairs", p[p.group == "tight"]),
                     ("long pairs", p[p.group == "long"]), ("all pairs", p)):
        c = fit(sel)
        rows.append(dict(test=f"pooled fit: {grp}", storm="+".join(sorted(sel.event.unique())), C1=c[0], C2=c[1],
                         flat=sel.f_obs.mean(), loss_at_1_1=dloss(c, 1.1), median_obs=sel.f_obs.median(),
                         **score(dloss(c, sel.rnorm), sel.f_obs)))
    # 1. per storm
    for s in storms:
        d = p[p.event == s]
        c = fit(d)
        rows.append(dict(test="per-storm fit", storm=s, C1=c[0], C2=c[1], flat=d.f_obs.mean(),
                         loss_at_1_1=dloss(c, 1.1), median_obs=d.f_obs.median(), **score(dloss(c, d.rnorm), d.f_obs)))
    # 2. leave one storm out
    tight = p[p.group == "tight"]
    for s in sorted(tight.event.unique()):       # leave one out among the tight pairs (the physical per-storm loss)
        tr, te = tight[tight.event != s], tight[tight.event == s]
        c = fit(tr)
        flat = tr.f_obs.mean()
        rows.append(dict(test="leave one out: curve", storm=s, C1=c[0], C2=c[1], loss_at_1_1=dloss(c, 1.1),
                         **score(dloss(c, te.rnorm), te.f_obs)))
        rows.append(dict(test="leave one out: flat", storm=s, flat=flat, **score(np.full(len(te), flat), te.f_obs)))
        for name, cc in CURVES.items():
            rows.append(dict(test=f"held-out storm, {name}", storm=s, C1=cc[0], C2=cc[1],
                             **score(dloss(cc, te.rnorm), te.f_obs)))
    # 3. random half split
    rng = np.random.default_rng(SEED)
    split = []
    for k in range(200):
        m = rng.random(len(p)) < .5
        tr, te = p[m], p[~m]
        c = fit(tr)
        split.append(dict(rep=k, C1=c[0], C2=c[1], loss_at_1_1=dloss(c, 1.1), flat=tr.f_obs.mean(),
                          **{f"curve_{a}": b for a, b in score(dloss(c, te.rnorm), te.f_obs).items()},
                          **{f"flat_{a}": b for a, b in score(np.full(len(te), tr.f_obs.mean()), te.f_obs).items()},
                          **{f"default_{a}": b for a, b in score(dloss((8.8, 4.6), te.rnorm), te.f_obs).items()}))
    split = pd.DataFrame(split)
    # 5. every curve on all the profiles
    for name, cc in CURVES.items():
        rows.append(dict(test=f"all profiles, {name}", storm="all", C1=cc[0], C2=cc[1], loss_at_1_1=dloss(cc, 1.1),
                         **score(dloss(cc, p.rnorm), p.f_obs)))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "dune_loss_validation.csv", index=False, float_format="%.4f")
    split.to_csv(OUT / "dune_loss_validation_half_split.csv", index=False, float_format="%.4f")
    pd.set_option("display.width", 220)
    print(t.round(3).to_string(index=False))
    q = split.describe(percentiles=[.05, .5, .95]).T[["5%", "50%", "95%"]]
    print("\nrandom half split, 200 repeats (5 / 50 / 95%)\n" + q.round(3).to_string())


if __name__ == "__main__":
    main()
