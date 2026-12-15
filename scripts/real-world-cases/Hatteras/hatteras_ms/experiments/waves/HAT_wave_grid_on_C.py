"""
Wave climate for 1996-2009 on the new base (dune lowering C, storm slope 0.06, growth 0.03-0.05), scored on the
unmanaged stretch.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/waves/HAT_wave_grid_on_C.py run
    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/waves/HAT_wave_grid_on_C.py score

Hannah, 2026-12-10: "start the wave climate on 1996-2009"; grid "Focused", scored on "Unmanaged stretches".
The 10-21 grid (HAT_wave_grid.py, _archive/2026-10-21-waves-grid) ran Hs 1.5-3.0 and its RMSE was still falling at
3.0 (the edge), with asymmetry 0.6 and high-angle 0.5 inside optima. Here: Hs 2.5 / 3.0 / 3.5 / 4.0 x asymmetry
0.55 / 0.6 / 0.65 x high-angle 0.45 / 0.5 / 0.55 (36 cells), Tp 7.5.
Ends: the GIS 1 / 90 source-sink rates were last solved 2026-10-28 (Hs 3.0, default C1/C2, growth 0.02-0.04), so
every Hs, 3.0 included, gets its ends re-solved here on the full base setup (secant from zeroBE on the DEM-to-DEM net
change, as HAT_wave_grid.solve_ends, asymmetry 0.6 / high-angle 0.5); a cell uses its Hs's ends.
Base settings on every run: crest start, NC-12 relocated 1999, Buxton ridge maintained 5.0 m MHW, dune-move schedule,
groin on, collision off, full management.
Scores (score): unmanaged stretch GIS 32-66 (no village, nourishment, groin or pier; Avon village ends ~31, the
Tri-Villages start ~68): position-change RMSE and bias vs CoastSat domain medians. Checks: island position RMSE, LRR
rate RMSE (run metadata), hot spots, overwash skill / false alarm.
Writes experiments/2026-12-10-wave-grid-on-C/ (runs/, logs/, ends.jsonl, solve.txt, tables/, figures/).

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-10
"""
from __future__ import annotations

import itertools
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

_HAT = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT))
sys.path.insert(0, str(_HAT / "input_prep" / "7-source-sink" / "2-calibrate"))
sys.path.insert(0, str(_HAT / "hatteras_ms" / "experiments" / "storms"))
from hatteras_paths import WORKSPACE  # noqa: E402
import be_edge_domain_solve as solver  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
TAG = "2026-12-10-wave-grid-on-C"
EXP = WORKSPACE / "output" / "raw_runs" / "experiments" / TAG
HINDCAST = _HAT / "hatteras_ms" / "HAT_hindcast.py"
START, END = 1996, 2009
HS = (2.5, 3.0, 3.5, 4.0)
ASYM = (0.55, 0.6, 0.65)
AHF = (0.45, 0.5, 0.55)
UNMANAGED = range(32, 67)
MAX_STEPS = 8
WORKERS = int(os.environ.get("WAVE_GRID_WORKERS", "4"))
BASE_ENV = {"HAT_RUN_KIND": "experiment", "HAT_START_YEAR": str(START), "HAT_RELOCATIONS": "true",
            "HAT_DUNE_RIDGE_ONLY": "maintained", "HAT_RIDGE_CREST_MHW": "5.0",
            "HAT_DUNE_MOVE_SCHEDULE": "2001:11;2003:9,10,12,13", "HAT_DUNE_COLLISION": "0",
            "HAT_GROIN_ENABLED": "True", "HAT_SCENARIO": "full_management", "HAT_WAVE_PERIOD_S": "7.5",
            "HAT_SAVE_MODEL_STATE": "0", "HAT_MAKE_GIFS": "0", "HAT_SHOW_FIGURES": "0", "HAT_OVERWRITE": "1",
            "PYTHONIOENCODING": "utf-8", "MPLBACKEND": "Agg"}
# -----------------------------------------------------------------------------


def tok(x):
    return f"{x:g}".replace(".", "p")


def cell_name(hs, asym, ahf):
    return f"Hs{tok(hs)}_asym{tok(asym)}_ahf{tok(ahf)}"


def run_dir(sub):
    hits = sorted(p.parent for p in (EXP / "runs" / sub).rglob("*_run_metadata.json")) \
        if (EXP / "runs" / sub).exists() else []
    return hits[-1] if hits else None


def launch(sub, preset, hs, asym=0.6, ahf=0.5, override=None, extra=None):
    done = run_dir(sub)
    if done is not None:
        return done
    (EXP / "logs").mkdir(parents=True, exist_ok=True)
    env = {k: v for k, v in os.environ.items() if not k.startswith("HAT_")}
    env.update(BASE_ENV)
    env.update({"HAT_SOURCE_SINK_PRESET": preset, "HAT_HS": repr(hs), "HAT_WAVE_ASYMMETRY": repr(asym),
                "HAT_WAVE_ANGLE_HIGH_FRACTION": repr(ahf), "HAT_RUN_TAG": f"{TAG}/runs/{sub}"})
    if override:
        env["HAT_BE_OVERRIDE"] = override
    env.update(extra or {})
    log = EXP / "logs" / f"{sub.replace('/', '_')}.log"
    t0 = time.time()
    with open(log, "w", encoding="utf-8") as fh:
        code = subprocess.run([sys.executable, "-u", str(HINDCAST)], env=env, cwd=HINDCAST.parent,
                              stdout=fh, stderr=subprocess.STDOUT).returncode
    if code:
        raise RuntimeError(f"{sub} failed ({code}); see {log}")
    print(f"  {time.strftime('%H:%M')} done {sub}  {(time.time() - t0) / 60:.1f} min", flush=True)
    return run_dir(sub)


def ends_for(hs):
    path = EXP / "ends.jsonl"
    rows = [json.loads(x) for x in path.read_text(encoding="utf-8").splitlines()] if path.exists() else []
    rows = [r for r in rows if r["hs"] == hs]
    return (rows[-1]["gis1_m_yr"], rows[-1]["gis90_m_yr"]) if rows else None


def solve_ends(hs):
    """Secant per end on the DEM-to-DEM net change (as HAT_wave_grid.solve_ends)."""
    target, _ = solver.load_net_change_target(START, END)
    years = END - START
    tol = solver.CONVERGED_M_YR * years
    model = solver.read_model_net_change(launch(f"ends-Hs{tok(hs)}/zeroBE", "zeroBE", hs))
    hist = {g: [(0.0, model[g] - target[g])] for g in target}
    for step in range(1, MAX_STEPS + 1):
        rates = {}
        for g, pts in hist.items():
            if len(pts) > 1 and abs(pts[-1][1]) < tol:
                rates[g] = pts[-1][0]
                continue
            gain = solver.NOMINAL_GAIN * years
            if len(pts) > 1:
                (x0, r0), (x1, r1) = pts[-2], pts[-1]
                if x1 != x0 and r1 != r0:
                    gain = (r1 - r0) / (x1 - x0)
            rates[g] = pts[-1][0] - pts[-1][1] / gain
        override = ",".join(f"{g}={r:.4f}" for g, r in sorted(rates.items()))
        rd = launch(f"ends-Hs{tok(hs)}/step{step}", "edgeBE", hs, override=override)
        model = solver.read_model_net_change(rd)
        imposed = json.loads(next(rd.glob("*_run_metadata.json")).read_text(encoding="utf-8"))["source/sink"]
        for g in target:
            hist[g].append((float(imposed[f"rate_gis{g}_m_yr"]), model[g] - target[g]))
        line = f"Hs {hs} step{step} " + "  ".join(
            f"GIS {g} {hist[g][-1][0]:+.4f} resid {hist[g][-1][1]:+.2f} m" for g in sorted(target))
        print(line, flush=True)
        with open(EXP / "solve.txt", "a", encoding="utf-8") as fh:
            fh.write(line + "\n")
        if all(abs(hist[g][-1][1]) < tol for g in target):
            break
    best = {g: min(hist[g][1:], key=lambda p: abs(p[1])) for g in target}
    out = dict(hs=hs, tolerance_m=tol, **{f"gis{g}_m_yr": round(best[g][0], 4) for g in sorted(target)},
               **{f"gis{g}_resid_m": round(best[g][1], 3) for g in sorted(target)})
    with open(EXP / "ends.jsonl", "a", encoding="utf-8") as fh:
        fh.write(json.dumps(out) + "\n")
    return out


def cell(job):
    hs, asym, ahf = job
    ends = ends_for(hs)
    if ends is None:
        raise RuntimeError(f"no ends for Hs {hs}; skipped {cell_name(*job)}")
    return launch(f"grid/{cell_name(*job)}", "edgeBE", hs, asym, ahf, override=f"1={ends[0]:.4f},90={ends[1]:.4f}")


def run():
    EXP.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(WORKERS) as ex:
        for hs, f in [(h, ex.submit(solve_ends, h)) for h in HS if ends_for(h) is None]:
            try:
                f.result()
            except Exception as err:
                print(f"  SOLVE FAILED Hs {hs}: {err!r}", flush=True)
    cells = list(itertools.product(HS, ASYM, AHF))
    # the centre (asym 0.6, ahf 0.5) first for every Hs, so the Hs answer comes early
    cells.sort(key=lambda c: (c[1] != 0.6 or c[2] != 0.5, c))
    with ThreadPoolExecutor(WORKERS) as ex:
        for f in [ex.submit(cell, c) for c in cells]:
            try:
                f.result()
            except Exception as err:
                print(f"  FAILED {err}", flush=True)


def score_one(rd, log, obs, hs, asym, ahf, label=""):
    """Scores from the run's shoreline matrix, metadata and log (grid runs keep no model state)."""
    import HAT_beach_slope_sensitivity as B
    model = solver.read_model_net_change(rd)
    e = pd.Series({g: model[g] - obs[g] for g in obs if g in model})
    u = e[e.index.isin(UNMANAGED)]
    hot = {n: np.sqrt((e[e.index.isin(range(lo, hi + 1))] ** 2).mean()) for n, (lo, hi) in B.HOTSPOTS.items()}
    meta = json.loads(next(rd.glob("*_run_metadata.json")).read_text(encoding="utf-8"))
    B.log_file = lambda n: log
    hit, fa, sk = B.log_scores("x")
    return dict(label=label, hs=hs, asym=asym, ahf=ahf, unmanaged_pos_rmse=np.sqrt((u ** 2).mean()),
                unmanaged_pos_bias=u.mean(), island_pos_rmse=np.sqrt((e ** 2).mean()), island_pos_bias=e.mean(),
                lrr_rmse_interior=float(meta["skill"]["rmse_interior_m_yr"]),
                lrr_bias_interior=float(meta["skill"]["mean_bias_interior_m_yr"]),
                skill=sk, false_alarm=fa, **{f"pos_rmse_{n}": v for n, v in hot.items()})


def score():
    import HAT_beach_slope_sensitivity as B
    obs = B.coastsat()
    rows = []
    extra = sorted({float(p.name.split("_")[0][2:].replace("p", ".")) for p in (EXP / "runs" / "grid").glob("Hs*")}
                   - set(HS))
    ahfs = sorted({float(p.name.split("ahf")[1].replace("p", ".")) for p in (EXP / "runs" / "grid").glob("Hs3_asym0p6_*")}
                  - set(AHF))
    for hs, asym, ahf in (list(itertools.product(HS, ASYM, AHF)) + [(h, 0.6, 0.5) for h in extra]
                          + [(3.0, 0.6, a) for a in ahfs]):
        name = cell_name(hs, asym, ahf)
        rd = run_dir(f"grid/{name}")
        if rd is None:
            rows.append(dict(label="failed (groin limit)" if hs != 4.0 else "no ends (groin limit)", hs=hs,
                             asym=asym, ahf=ahf))
            continue
        rows.append(score_one(rd, EXP / "logs" / f"grid_{name}.log", obs, hs, asym, ahf))
    # reference: base_C (Hs 3.0 / 0.6 / 0.5 on the 10-28 ends; growth 0.02-0.04)
    val = EXP.parent / "2026-12-10-c1c2-validation"
    ref = sorted(p.parent for p in (val / "runs" / "base_C").rglob("*_run_metadata.json"))[0]
    rows.append(score_one(ref, val / "logs" / "base_C.log", obs, 3.0, 0.6, 0.5, "base_C (old ends, growth 0.02-0.04)"))
    t = pd.DataFrame(rows).sort_values("unmanaged_pos_rmse", na_position="last")
    (EXP / "tables").mkdir(parents=True, exist_ok=True)
    t.to_csv(EXP / "tables" / "wave_grid_on_C_scores.csv", index=False, float_format="%.3f")
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(t.round(2).to_string(index=False))
    return t


def run_hs(values):
    """More wave heights at the centre climate (asym 0.6, high-angle 0.5): ends solved, then the one cell each
    (Hannah, 2026-12-10: "Can you show me more of the Hs values")."""
    with ThreadPoolExecutor(len(values)) as ex:
        for hs, f in [(h, ex.submit(lambda h: (ends_for(h) or solve_ends(h)) and cell((h, 0.6, 0.5)), h))
                      for h in values]:
            try:
                f.result()
            except Exception as err:
                print(f"  FAILED Hs {hs}: {err!r}", flush=True)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "run":
        run()
    if len(sys.argv) > 4 and sys.argv[1] == "run_asym_groin":
        # Hannah, 2026-12-11: asymmetry at high-angle 0.48 to fix the Buxton cape: "run_asym_groin 0.48 0.55,0.65
        # 0.08,0.12"; Hs 3.0 ends, sand-balance check skipped; runs/groinfit_nocheck/ (same names as the sweep)
        e = ends_for(3.0)
        a = float(sys.argv[2])
        jobs = [(float(m), float(g)) for m in sys.argv[3].split(",") for g in sys.argv[4].split(",")]
        with ThreadPoolExecutor(WORKERS) as ex:
            fs = [ex.submit(launch, f"groinfit_nocheck/{cell_name(3.0, m, a)}_g{tok(g)}", "edgeBE", 3.0, m, a,
                            f"1={e[0]:.4f},90={e[1]:.4f}",
                            {"HAT_GROIN_STRENGTH": repr(g), "CASCADE_GROIN_SKIP_SAND_CHECK": "1"}) for m, g in jobs]
            for f in fs:
                try:
                    f.result()
                except Exception as err:
                    print(f"  FAILED {err}", flush=True)
        return
    if len(sys.argv) > 3 and sys.argv[1] == "run_groin_fit":
        # Hannah, 2026-12-11: "show me the fit at 0.4 and 0.485 both with the groin turned on and calibrated to that
        # value": "run_groin_fit 0.4,0.485 0.04,0.08,..." sweeps the groin strength per high-angle; runs/groinfit/
        e = ends_for(3.0)
        jobs = [(float(a), float(g)) for a in sys.argv[2].split(",") for g in sys.argv[3].split(",")]
        # "nocheck" as a 4th argument skips the groin's sand-balance check (Hannah, 2026-12-11: "remove that failure
        # test for now"); those runs go to runs/groinfit_nocheck/
        SKIP = {"CASCADE_GROIN_SKIP_SAND_CHECK": "1"} if sys.argv[4:5] == ["nocheck"] else {}
        with ThreadPoolExecutor(WORKERS) as ex:
            fs = [ex.submit(launch, f"groinfit{'_nocheck' if SKIP else ''}/{cell_name(3.0, 0.6, a)}_g{tok(g)}", "edgeBE", 3.0, 0.6, a,
                            f"1={e[0]:.4f},90={e[1]:.4f}", {"HAT_GROIN_STRENGTH": repr(g), **SKIP}) for a, g in jobs]
            for f in fs:
                try:
                    f.result()
                except Exception as err:
                    print(f"  FAILED {err}", flush=True)
        return
    if len(sys.argv) > 4 and sys.argv[1] == "run_asym_groin_check":
        # Hannah, 2026-12-11: sand-balance check back on (cascade/groin.py restored); "run_asym_groin_check 0.49 0.55
        # 0.16,0.3"; runs/groinfit/ (the checked folder)
        e = ends_for(3.0)
        a = float(sys.argv[2])
        jobs = [(float(m), float(g)) for m in sys.argv[3].split(",") for g in sys.argv[4].split(",")]
        with ThreadPoolExecutor(WORKERS) as ex:
            fs = [ex.submit(launch, f"groinfit/{cell_name(3.0, m, a)}_g{tok(g)}", "edgeBE", 3.0, m, a,
                            f"1={e[0]:.4f},90={e[1]:.4f}", {"HAT_GROIN_STRENGTH": repr(g)}) for m, g in jobs]
            for f in fs:
                try:
                    f.result()
                except Exception as err:
                    print(f"  FAILED {err}", flush=True)
        return
    if len(sys.argv) > 5 and sys.argv[1] == "run_mix":
        # Hannah, 2026-12-12: "yes run the mix": plain drift groin (no spreads) plus a partial block on BRIE's
        # diffusion across the face: "run_mix 0.49 0.55 0.57,0.75 0.3,0.5"; sand check skipped;
        # runs/groinmix/<cell>_g<s>_b<block>
        e = ends_for(3.0)
        a, m = float(sys.argv[2]), float(sys.argv[3])
        jobs = [(float(g), float(k)) for g in sys.argv[4].split(",") for k in sys.argv[5].split(",")]
        with ThreadPoolExecutor(WORKERS) as ex:
            fs = [ex.submit(launch, f"groinmix/{cell_name(3.0, m, a)}_g{tok(g)}_b{tok(k)}",
                            "edgeBE", 3.0, m, a, f"1={e[0]:.4f},90={e[1]:.4f}",
                            {"HAT_GROIN_STRENGTH": repr(g), "CASCADE_GROIN_SKIP_SAND_CHECK": "1",
                             "HAT_GROIN_SPREAD_WEIGHTS": "1,0,0", "HAT_GROIN_FACE_BLOCK": repr(k)})
                  for g, k in jobs]
            for f in fs:
                try:
                    f.result()
                except Exception as err:
                    print(f"  FAILED {err}", flush=True)
        return
    if len(sys.argv) > 4 and sys.argv[1] == "run_plainfix":
        # Hannah, 2026-12-12: "add the sand fix to the drift groin": plain drift groin (no loss or fillet spread)
        # with the bookkeeping sand fix: "run_plainfix 0.49 0.55 0.6,0.8,1.0"; sand check skipped (it tests the
        # footprint, which the fix changes); runs/groinplainfix/<cell>_g<s>
        e = ends_for(3.0)
        a, m = float(sys.argv[2]), float(sys.argv[3])
        with ThreadPoolExecutor(WORKERS) as ex:
            fs = [ex.submit(launch, f"groinplainfix/{cell_name(3.0, m, a)}_g{tok(float(g))}",
                            "edgeBE", 3.0, m, a, f"1={e[0]:.4f},90={e[1]:.4f}",
                            {"HAT_GROIN_STRENGTH": repr(float(g)), "CASCADE_GROIN_SKIP_SAND_CHECK": "1",
                             "HAT_GROIN_SPREAD_WEIGHTS": "1,0,0", "HAT_GROIN_SAND_FIX": "1"})
                  for g in sys.argv[4].split(",")]
            for f in fs:
                try:
                    f.result()
                except Exception as err:
                    print(f"  FAILED {err}", flush=True)
        return
    if len(sys.argv) > 5 and sys.argv[1] == "run_trapwide":
        # Hannah, 2026-12-11: "go back to the drift groin and widen the fillet": trapped sand shared over GIS 6, 7,
        # 8: "run_trapwide 0.49 0.55 0.6,1.0 0.5:0.333:0.167;0.333:0.333:0.334"; sand check skipped as in
        # groinfit_nocheck; runs/groinwide/<cell>_g<s>_t<a>-<b>-<c>
        e = ends_for(3.0)
        a, m = float(sys.argv[2]), float(sys.argv[3])
        ws = [w.split(":") for w in sys.argv[5].split(";")]
        jobs = [(float(g), w) for g in sys.argv[4].split(",") for w in ws]
        with ThreadPoolExecutor(WORKERS) as ex:
            fs = [ex.submit(launch, f"groinwide/{cell_name(3.0, m, a)}_g{tok(g)}_t{'-'.join(tok(float(x)) for x in w)}",
                            "edgeBE", 3.0, m, a, f"1={e[0]:.4f},90={e[1]:.4f}",
                            {"HAT_GROIN_STRENGTH": repr(g), "CASCADE_GROIN_SKIP_SAND_CHECK": "1",
                             "HAT_GROIN_TRAP_WEIGHTS": ",".join(w)}) for g, w in jobs]
            for f in fs:
                try:
                    f.result()
                except Exception as err:
                    print(f"  FAILED {err}", flush=True)
        return
    if len(sys.argv) > 5 and sys.argv[1] == "run_spread":
        # Hannah, 2026-12-11: "do 1 and 2", groin spread weights at one climate: "run_spread 0.49 0.55 0.3,0.6
        # 1:0:0;0.5:0.5:0" (shares of GIS 6's loss taken from GIS 6, 7, 8; default 0:2/3:1/3); sand-balance check
        # skipped; runs/groinspread/<cell>_g<s>_w<a>-<b>-<c>
        e = ends_for(3.0)
        a, m = float(sys.argv[2]), float(sys.argv[3])
        ws = [w.split(":") for w in sys.argv[5].split(";")]
        jobs = [(float(g), w) for g in sys.argv[4].split(",") for w in ws]
        with ThreadPoolExecutor(WORKERS) as ex:
            fs = [ex.submit(launch, f"groinspread/{cell_name(3.0, m, a)}_g{tok(g)}_w{'-'.join(tok(float(x)) for x in w)}",
                            "edgeBE", 3.0, m, a, f"1={e[0]:.4f},90={e[1]:.4f}",
                            {"HAT_GROIN_STRENGTH": repr(g), "CASCADE_GROIN_SKIP_SAND_CHECK": "1",
                             "HAT_GROIN_SPREAD_WEIGHTS": ",".join(w)}) for g, w in jobs]
            for f in fs:
                try:
                    f.result()
                except Exception as err:
                    print(f"  FAILED {err}", flush=True)
        return
    if len(sys.argv) > 6 and sys.argv[1] == "run_barrier":
        # Hannah, 2026-12-11: "yes go ahead with both", the barrier groin (cascade.groin mode="barrier") at one
        # climate: "run_barrier 0.49 0.55 0.6,1.0 300,400 300" (strengths, bypass lengths m, ramp m);
        # runs/barrier/<cell>_g<s>_L<len>_R<ramp>
        # optional 7th: groins (faces blocked), 2026-12-11; >1 adds _F<n> to the folder name
        e = ends_for(3.0)
        a, m, ramp = float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[6])
        nf = int(sys.argv[7]) if len(sys.argv) > 7 else 1
        trap = not (len(sys.argv) > 8 and sys.argv[8] == "notrap")   # optional 8th: notrap
        fsuf = (f"_F{nf}" if nf > 1 else "") + ("" if trap else "_notrap")
        jobs = [(float(g), float(L)) for g in sys.argv[4].split(",") for L in sys.argv[5].split(",")]
        with ThreadPoolExecutor(WORKERS) as ex:
            fs = [ex.submit(launch, f"barrier/{cell_name(3.0, m, a)}_g{tok(g)}_L{tok(L)}_R{tok(ramp)}{fsuf}",
                            "edgeBE", 3.0, m, a, f"1={e[0]:.4f},90={e[1]:.4f}",
                            {"HAT_GROIN_STRENGTH": repr(g), "HAT_GROIN_MODE": "barrier",
                             "HAT_GROIN_BARRIER_LENGTH_M": repr(L), "HAT_GROIN_BARRIER_RAMP_M": repr(ramp),
                             "HAT_GROIN_BARRIER_FACES": str(nf),
                             "HAT_GROIN_BARRIER_TRAP": "1" if trap else "0"})
                  for g, L in jobs]
            for f in fs:
                try:
                    f.result()
                except Exception as err:
                    print(f"  FAILED {err}", flush=True)
        return
    if len(sys.argv) > 3 and sys.argv[1] == "run_climate_nogroin":
        # Hannah, 2026-12-11: "do the grid" of high-angle x asymmetry, groin off: "run_climate_nogroin 0.47,0.48
        # 0.55,0.65"; Hs 3.0 ends; runs/nogroin/ (same names as run_ahf_nogroin)
        e = ends_for(3.0)
        jobs = [(float(a), float(m)) for a in sys.argv[2].split(",") for m in sys.argv[3].split(",")]
        with ThreadPoolExecutor(WORKERS) as ex:
            fs = [ex.submit(launch, f"nogroin/{cell_name(3.0, m, a)}", "edgeBE", 3.0, m, a,
                            f"1={e[0]:.4f},90={e[1]:.4f}", {"HAT_GROIN_ENABLED": "False"}) for a, m in jobs]
            for f in fs:
                try:
                    f.result()
                except Exception as err:
                    print(f"  FAILED {err}", flush=True)
        return
    if len(sys.argv) > 2 and sys.argv[1] == "run_ahf_nogroin":
        # Hannah, 2026-12-11: "rerun this with the high angle but turn the groin off". Hs 3.0, asym 0.6, the
        # groin-on Hs 3.0 end rates (the groin sits far from both ends); runs in runs/nogroin/
        e = ends_for(3.0)
        with ThreadPoolExecutor(WORKERS) as ex:
            fs = [ex.submit(launch, f"nogroin/{cell_name(3.0, 0.6, float(x))}", "edgeBE", 3.0, 0.6, float(x),
                            f"1={e[0]:.4f},90={e[1]:.4f}", {"HAT_GROIN_ENABLED": "False"})
                  for x in sys.argv[2].split(",")]
            for f in fs:
                try:
                    f.result()
                except Exception as err:
                    print(f"  FAILED {err}", flush=True)
        return
    if len(sys.argv) > 2 and sys.argv[1] == "run_ahf":   # "run_ahf 0.4,0.46,..." at Hs 3.0, asym 0.6 (2026-12-10)
        with ThreadPoolExecutor(WORKERS) as ex:
            for f in [ex.submit(cell, (3.0, 0.6, float(x))) for x in sys.argv[2].split(",")]:
                try:
                    f.result()
                except Exception as err:
                    print(f"  FAILED {err}", flush=True)
    if len(sys.argv) > 2 and sys.argv[1] == "run_hs":
        run_hs([float(x) for x in sys.argv[2].split(",")])
    score()


if __name__ == "__main__":
    main()
