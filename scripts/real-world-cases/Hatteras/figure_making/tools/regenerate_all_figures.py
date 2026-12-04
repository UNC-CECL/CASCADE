"""
Redraw every figure published under output/figures/ from its own script, then rewrite the index.
Also the cross-run overwash figures, which sit beside the overwash record.

    python scripts/real-world-cases/Hatteras/figure_making/tools/regenerate_all_figures.py [--only 4-model-mechanics] [--list]

Runs each producer in STEPS in the numbered layout's order, logging each to
output/logs/scratch/figures_<timestamp>/ and reporting failures at the end. Details: scripts/figure_making/tools/README.md.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-10-28
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

# Hatteras/ holds the scripts; data/ and output/ live in the workspace on D: (hatteras_paths)
import sys as _hat_sys  # noqa: E402
_HAT_DIR = next(p for p in Path(__file__).resolve().parents  if (p / "hatteras_paths.py").exists())
if str(_HAT_DIR) not in _hat_sys.path:
    _hat_sys.path.insert(0, str(_HAT_DIR))
from hatteras_paths import WORKSPACE as REPO  # noqa: E402
# Producers are paths under Hatteras/, run from there; the workspace's own scripts/ has held no code since
# the move to CASCADE-obx (2026-10-23)
S = ""

# --- CONFIG ------------------------------------------------------------------
# (top folder it fills, label, command). Order = the layout's order.
STEPS = [
    ("1-site", "site maps", [S + "figure_making/island/study_area_figures.py"]),
    ("2-observations", "CoastSat periods", [S + "figure_making/shoreline/plot_coastsat_calibration_periods.py"]),
    ("2-observations", "CoastSat periods, LOWESS 7", [S + "figure_making/shoreline/plot_coastsat_poster.py"]),
    ("2-observations", "shoreline vs dune line", [S + "input_prep/5-scr/4-comparisons/shoreline_vs_duneline/net_change_vs_duneline.py"]),
    ("2-observations", "dune-line positions", [S + "input_prep/5-scr/4-comparisons/duneline_positions/duneline_positions.py"]),
    ("2-observations", "lidar transect profiles", [S + "figure_making/shoreline/transect_profiles.py"]),
    ("2-observations", "mean shoreline 1996 (DEM-centred)",
     [S + "input_prep/5-scr/1-observations/mean_shoreline/coastsat_mean_shoreline_on_imagery.py",
      "--centred-on", "alace_1996"]),
    ("2-observations", "mean shoreline 2010 (DEM-centred)",
     [S + "input_prep/5-scr/1-observations/mean_shoreline/coastsat_mean_shoreline_on_imagery.py",
      "--centred-on", "usace_2009", "--photo-years", "2008"]),
    ("3-model-inputs", "0 elevation", [S + "figure_making/pipeline/0-elevation/dem_composition_figures.py"]),
    ("3-model-inputs", "1 domain extraction", [S + "figure_making/pipeline/1-barrier3d-domains/domain_extraction_figures.py"]),
    ("3-model-inputs", "1 dune crest heights", [S + "figure_making/pipeline/1-barrier3d-domains/dune_crest_figures.py"]),
    ("3-model-inputs", "1 dune crest statistics", [S + "figure_making/pipeline/1-barrier3d-domains/dune_crest_statistics.py"]),
    ("3-model-inputs", "1 initial island", [S + "figure_making/island/initialization_figures.py"]),
    ("3-model-inputs", "2 BRIE offset", [S + "figure_making/pipeline/2-brie-offset/offset_build_figures.py"]),
    ("3-model-inputs", "2 BRIE domains vs imagery", [S + "figure_making/pipeline/2-brie-offset/brie_domains_vs_imagery.py"]),
    ("3-model-inputs", "3 storms", [S + "input_prep/3-env-forcings/3-storms/storm_figures.py"]),
    ("3-model-inputs", "3 storm construction", [S + "figure_making/pipeline/3-env-forcings/storm_construction_figures.py"]),   # v3_240 since 2026-12-04
    ("3-model-inputs", "4 road setbacks", [S + "figure_making/pipeline/4-mgmt-forcings/road_setback_figures.py"]),
    ("3-model-inputs", "4 management timeline", [S + "figure_making/management/management_timeline_figure.py"]),
    ("3-model-inputs", "4 management rules", [S + "figure_making/management/management_rules_table_figure.py"]),
    ("3-model-inputs", "5 observed target", [S + "figure_making/pipeline/5-scr/observed_target_figures.py"]),
    ("3-model-inputs", "6 smoothing choice", [S + "figure_making/pipeline/6-scr-smooth/smoothing_choice_figures.py"]),
    ("3-model-inputs", "7 source/sink", [S + "figure_making/pipeline/7-source-sink/be_method_figures.py"]),
    ("3-model-inputs", "inputs overview", [S + "figure_making/pipeline/inputs_overview_figure.py"]),
    ("4-model-mechanics", "model mechanics", [S + "figure_making/model/model_mechanics_figures.py"]),
    ("4-model-mechanics", "storm routing", [S + "figure_making/model/overwash_routing_figures.py"]),
    ("4-model-mechanics", "parameter yaml table", [S + "figure_making/model/barrier3d_parameters_table.py"]),
    ("5-results", "hindcast edgeBE", [S + "figure_making/model_output/hindcast_final_figure_lowess.py", "--preset", "edgeBE"]),
    ("5-results", "hindcast zeroBE", [S + "figure_making/model_output/hindcast_final_figure_lowess.py", "--preset", "zeroBE"]),
    ("5-results", "scenario grid", [S + "figure_making/model_output/scenario_grid.py"]),
    # Overwash against the imagery across the matrix runs, both windows; written to
    # data/hatteras_init/8-overwash-analysis/3-vs-model/, not output/figures/
    ("5-results", "overwash vs observed, managed",
     [S + "input_prep/8-overwash-analysis/3-vs-model/overwash_vs_model.py"]),
    ("5-results", "overwash vs observed, natural 1996",
     [S + "input_prep/8-overwash-analysis/3-vs-model/overwash_vs_model.py", "--arm", "natural", "--window", "1996"]),
    ("5-results", "overwash timeline", [S + "input_prep/8-overwash-analysis/3-vs-model/overwash_timeline.py"]),
    ("5-results", "storms vs overwash", [S + "input_prep/8-overwash-analysis/3-vs-model/storms_vs_overwash.py"]),
    ("talk", "site maps, projector set", [S + "figure_making/island/study_area_figures.py", "--talk"]),
    ("style", "style sheet", [S + "site_layer/hat_figure_style.py"]),
]
INDEX = [S + "figure_making/tools/figure_index.py"]
FIGURES = REPO / "output" / "figures"
PRODUCERS = FIGURES / "supporting" / "producers.json"   # read by figure_index.py
# -----------------------------------------------------------------------------


# {path under output/figures: mtime} for every published PNG
def png_times() -> dict[str, float]:
    return {p.relative_to(FIGURES).as_posix(): p.stat().st_mtime
            for p in FIGURES.rglob("*.png") if "supporting" not in p.parts}


# Run: each producer in order, record what it redrew, then the index
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--only", nargs="+", metavar="FOLDER",
                    help="top folders to redraw, e.g. 4-model-mechanics 5-results")
    ap.add_argument("--list", action="store_true", help="print the producers and stop")
    args = ap.parse_args()
    steps = [s for s in STEPS if not args.only or s[0] in args.only]
    if args.list:
        for folder, label, cmd in steps:
            print(f"{folder:18s} {label:34s} {' '.join(cmd)}")
        return 0
    logs = REPO / "output" / "logs" / "scratch" / f"figures_{datetime.now():%Y%m%d_%H%M%S}"
    logs.mkdir(parents=True, exist_ok=True)
    failed = []
    producers = json.loads(PRODUCERS.read_text(encoding="utf-8")) if PRODUCERS.is_file() else {}
    for i, (folder, label, cmd) in enumerate(steps, 1):
        t0 = time.time()
        before = png_times()
        log = logs / f"{i:02d}_{label.replace(' ', '_').replace('/', '-')}.log"
        with open(log, "w", encoding="utf-8") as fh:
            rc = subprocess.run([sys.executable, str(_HAT_DIR / cmd[0]), *cmd[1:]], cwd=_HAT_DIR, stdout=fh,
                                stderr=subprocess.STDOUT).returncode
        # every PNG this step wrote or rewrote is attributed to its script
        for rel, t in png_times().items():
            if before.get(rel) != t:
                producers[rel] = cmd[0]
        PRODUCERS.parent.mkdir(parents=True, exist_ok=True)
        PRODUCERS.write_text(json.dumps(dict(sorted(producers.items())), indent=1), encoding="utf-8")
        status = "ok" if rc == 0 else f"FAILED (exit {rc})"
        print(f"[{i:2d}/{len(steps)}] {folder:18s} {label:34s} {status}  {time.time() - t0:5.0f}s",
              flush=True)
        if rc:
            failed.append((label, log))
    subprocess.run([sys.executable, str(_HAT_DIR / INDEX[0])], cwd=_HAT_DIR)
    print(f"\nlogs: {logs.relative_to(REPO)}")
    for label, log in failed:
        print(f"FAILED: {label}  ->  {log.relative_to(REPO)}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
