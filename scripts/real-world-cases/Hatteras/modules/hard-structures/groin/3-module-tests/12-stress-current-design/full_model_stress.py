#!/usr/bin/env python3
"""
Push the current groin design at Buxton in the full model, 1996-2009, with the module's checks recording.

    python full_model_stress.py run      # the runs, 4 at a time, about 4 min a batch
    python full_model_stress.py score    # tables/full_model.csv on the workspace twin

Hannah, 2026-12-15: "Can you run a wider stress test then". One thing is changed at a time from the current design
(strength 0.80, Hs 3.0, asymmetry 0.55, high-angle 0.49). The module's tested-range checks are normally skipped in these
runs (sand) or stop them (face); here the child process records both each year and lets the run finish, so a run
the guard would have stopped can still be looked at. Each is compared with the saved groin-off run at the same waves.
Uses the launcher of hatteras_ms/experiments/waves/HAT_wave_grid_on_C.py; nothing in cascade/ is edited. Runs go to
its experiment folder under runs/groinstress/.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-15
"""
from __future__ import annotations

import json
import os
import runpy
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
_HAT = next(p for p in HERE.parents if (p / "hatteras_paths.py").exists())
# (strength, asymmetry, high-angle fraction); the current design first
CASES = [(0.8, 0.55, 0.49), (0.5, 0.55, 0.49), (0.7, 0.55, 0.49), (0.9, 0.55, 0.49), (1.0, 0.55, 0.49),
         (0.8, 0.55, 0.47), (0.8, 0.55, 0.48), (0.8, 0.55, 0.50), (0.8, 0.575, 0.49), (0.8, 0.60, 0.49),
         (0.8, 0.65, 0.49), (0.8, 0.60, 0.50)]


def child():
    import numpy as np
    from cascade.groin import GroinManager, face_angles
    log = []

    def record(self, brie, x_s_m):
        log.append(dict(year=self._start_year + self._call_count - 1, net=float(self._footprint_m.sum()),
                        gross=float(np.abs(self._footprint_m).sum()),
                        face=float(abs(face_angles(brie, x_s_m)[self._lo_pad])),
                        r_face=float(self._diffusion_number(brie, x_s_m)[self._lo_pad])))
        Path(os.environ["GROIN_STRESS_LOG"]).write_text(json.dumps(log))

    GroinManager._check_tested_range = record
    hindcast = Path(os.environ["GROIN_REAL_HINDCAST"])
    os.chdir(hindcast.parent)
    sys.path.insert(0, str(hindcast.parent))
    sys.argv = [str(hindcast)]
    runpy.run_path(str(hindcast), run_name="__main__")


def _driver():
    sys.path.insert(0, str(_HAT / "hatteras_ms" / "experiments" / "waves"))
    import HAT_wave_grid_on_C as W
    return W


def name(W, s, m, a):
    return f"groinstress/{W.cell_name(3.0, m, a)}_g{W.tok(s)}"


def run():
    W = _driver()
    os.environ["GROIN_REAL_HINDCAST"] = str(W.HINDCAST)
    W.HINDCAST = Path(__file__).resolve()
    e = W.ends_for(3.0)
    logs = W.EXP / "runs" / "groinstress" / "guard"
    logs.mkdir(parents=True, exist_ok=True)

    def go(c):
        s, m, a = c
        sub = name(W, s, m, a)
        try:
            W.launch(sub, "edgeBE", 3.0, m, a, f"1={e[0]:.4f},90={e[1]:.4f}",
                     {"HAT_GROIN_STRENGTH": repr(s), "HAT_GROIN_TRAP_WEIGHTS": "0.5,0.333,0.167",
                      "HAT_GROIN_SPREAD_WEIGHTS": "0,1/2,1/3,1/6",
                      "GROIN_STRESS_LOG": str(logs / f"{Path(sub).name}.json")})
        except RuntimeError as err:
            print("  FAILED", err, flush=True)

    with ThreadPoolExecutor(4) as ex:
        list(ex.map(go, CASES))


def score():
    import numpy as np
    import pandas as pd
    W = _driver()
    import HAT_groin_difference_figure as F
    from hatteras_paths import workspace_twin
    g = np.arange(1, 91)
    obs = F.B.coastsat()
    og = np.array([obs.get(i, np.nan) for i in g])

    def change(sub):
        mc = F.solver.read_model_net_change(W.run_dir(sub))
        return np.array([mc[i] for i in g])

    rows = []
    for s, m, a in CASES:
        sub = name(W, s, m, a)
        row = dict(strength=s, asym=m, ahf=a, finished=W.run_dir(sub) is not None)
        L = json.loads((W.EXP / "runs" / "groinstress" / "guard" / f"{Path(sub).name}.json").read_text())
        stop = [x["year"] for x in L if abs(x["net"]) > max(10.0, 0.05 * x["gross"])]
        row.update(years=len(L), sand_check_fails=len(stop), sand_check_first=stop[0] if stop else None,
                   worst_net_m=max((x["net"] for x in L), key=abs), gross_m=L[-1]["gross"], last_net_m=L[-1]["net"],
                   face_max=max(x["face"] for x in L), r_face_min=min(x["r_face"] for x in L),
                   r_face_max=max(x["r_face"] for x in L))
        if row["finished"]:
            p, off = change(sub), change(f"nogroin/{W.cell_name(3.0, m, a)}")
            err = p - og
            row.update(sand_vs_off=p.sum() - off.sum(), moved_vs_off=np.abs(p - off).sum(),
                       beyond_gis20=np.abs(p - off)[20:].max(), gap6_8=err[5:8].mean(),
                       rmse1_8=np.sqrt(np.nanmean(err[:8] ** 2)), rmse1_8_off=np.sqrt(np.nanmean((off - og)[:8] ** 2)))
        rows.append(row)
    t = pd.DataFrame(rows)
    out = workspace_twin(HERE) / "tables"
    out.mkdir(parents=True, exist_ok=True)
    t.to_csv(out / "full_model.csv", index=False, float_format="%.4f")
    pd.set_option("display.width", 260, "display.max_columns", 40)
    print(t.round(2).to_string(index=False))


if __name__ == "__main__":
    if "GROIN_STRESS_LOG" in os.environ:
        child()
    elif sys.argv[1:] == ["run"]:
        run()
    else:
        score()
