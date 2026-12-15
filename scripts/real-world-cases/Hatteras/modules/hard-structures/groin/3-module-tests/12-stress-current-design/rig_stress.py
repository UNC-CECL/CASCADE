#!/usr/bin/env python3
"""
Try to break the current groin design (2026-12-15) on the straight-coast rig, at the new wave climate.

    python rig_stress.py   ->  tables/rig_runs.csv on the workspace twin (a few minutes, in parallel)

Hannah, 2026-12-15: "Can you run a wider stress test then". The rig, the pass rules and the recording guard are
../6-stress/stress_test.py's, imported unchanged; what differs is the groin (trapped sand 1/2, 1/3, 1/6; loss 1/2, 1/3,
1/6 on the next three domains), the base climate (Hs 3.0, Tp 7.5, asymmetry 0.55, high-angle 0.49) and a finer, wider set
of cases. Two other layouts are run beside it: the one before (loss 1/2, 1/2) and the plain groin.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-15
"""
from __future__ import annotations

import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "6-stress"))
import stress_test as st  # noqa: E402
from hatteras_paths import workspace_twin  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
BASE = dict(Hs=3.0, Tp=7.5, asym=0.55, ahf=0.49)
TAPER = (1 / 2, 1 / 3, 1 / 6)
DESIGNS = {"current": dict(trap_weights=TAPER, spread_weights=(0.0, *TAPER)),
           "before": dict(trap_weights=TAPER, spread_weights=(0.0, 1 / 2, 1 / 2)),
           "plain": dict()}
S = 0.8
THETAS = (-30, -25, -20, -15, -10, -5, 0, 10, 20, 30)      # Buxton's groin faces start at -28 and -10 deg
STRENGTHS = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
WAVES = dict(ahf=(0.40, 0.44, 0.46, 0.48, 0.50, 0.52, 0.55, 0.60), asym=(0.50, 0.525, 0.575, 0.60, 0.65, 0.70, 0.80),
             Hs=(1.0, 1.5, 2.0, 2.5, 2.75, 3.25, 3.5, 4.0), Tp=(5.0, 6.0, 9.0, 12.0))
NOTCHES = (-300, -150, 150, 264, 400)
VARIABLE = {"mild": ((0.525, 0.55, 0.575), (2.75, 3.0, 3.25)), "wide": ((0.40, 0.50, 0.60, 0.70, 0.80), (2.0, 3.0, 3.5))}
# -----------------------------------------------------------------------------

_Recording = st.Recording


def specs():
    out = []

    def add(family, label, design="current", steady=True, **kw):
        out.append((family, label, design, steady, dict(strength=S, climate=BASE) | kw))

    for th in THETAS:
        for d in DESIGNS:
            for s in STRENGTHS:
                add("strength", f"s={s}", d, theta0=th, strength=s)
        for p, values in WAVES.items():
            for v in values:
                add("waves", f"{p}={v}", theta0=th, climate=dict(BASE, **{p: v}))
        for nm in NOTCHES:
            add("starting step", f"step={nm}", theta0=th, notch_m=float(nm))
        add("switch-off", "on 50, off 100", steady=False, theta0=th, years=150, history=[(1, S), (51, 0.0)])
        add("cycling", "5 on, 5 off", theta0=th,
            history=[(y, S if (y // 5) % 2 == 0 else 0.0) for y in range(1, st.YEARS + 1, 5)])
        for name in st.BACKGROUNDS:
            add("background", name, steady=False, theta0=th, background=name, seed=7)
        for lo in st.PLACEMENTS:
            add("placement", f"lo={lo}", theta0=th, lo=lo)
        add("long", "500 yr", theta0=th, years=500)
        for level in VARIABLE:
            for seed in (1, 2, 3):
                add("variable waves", f"{level}, seed {seed}", steady=False, theta0=th, climate_of_year=level, seed=seed)
    return out


def one(spec):
    family, label, design, steady, kw = spec
    kw = dict(kw)

    class Designed(_Recording):
        def __init__(self, *args, **k):
            super().__init__(*args, **k, **DESIGNS[design])

    st.Recording = Designed
    if "background" in kw:
        kw["background"] = st.BACKGROUNDS[kw["background"]]
    if "climate_of_year" in kw:
        asyms, heights = VARIABLE[kw["climate_of_year"]]
        kw["climate_of_year"] = lambda year, rng: dict(BASE, asym=float(rng.choice(asyms)), Hs=float(rng.choice(heights)))
    head = dict(family=family, case=label, design=design, theta0=kw["theta0"], strength=kw["strength"])
    try:
        row, _ = st.case(family, label, steady, **kw)
    except ValueError as err:                      # the module refuses to be built there
        return head | dict(refused=str(err)[:80], passes=False)
    return head | {k: v for k, v in row.items() if k not in ("climate", "history")}


def main():
    sp = specs()
    print(f"{len(sp)} cases")
    with ProcessPoolExecutor(int(os.environ.get("STRESS_WORKERS", "8"))) as ex:
        t = pd.DataFrame(list(ex.map(one, sp, chunksize=8)))
    out = workspace_twin(HERE) / "tables"
    out.mkdir(parents=True, exist_ok=True)
    t.to_csv(out / "rig_runs.csv", index=False, float_format="%.4f")
    print(out / "rig_runs.csv")


if __name__ == "__main__":
    main()
