"""
Write output/figures/README.md: the figure layout, every figure with what it shows and what drew it.

    python scripts/figure_making/tools/figure_index.py

Captions from each folder's supporting/CAPTIONS.md, producers from
regenerate_all_figures.py's record (or a search of scripts/). Details: scripts/figure_making/tools/README.md.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-09-30
"""
from __future__ import annotations

import json
import re
import sys
from datetime import datetime
from pathlib import Path

# Hatteras/ holds the scripts; data/ and output/ live in the workspace on D: (hatteras_paths)
import sys as _hat_sys  # noqa: E402
_HAT_DIR = next(p for p in Path(__file__).resolve().parents  if (p / "hatteras_paths.py").exists())
if str(_HAT_DIR) not in _hat_sys.path:
    _hat_sys.path.insert(0, str(_HAT_DIR))
from hatteras_paths import WORKSPACE as REPO  # noqa: E402
sys.path.insert(0, str(_HAT_DIR))
from site_layer import hat_figure_style as _hs  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
FIGURES = _hs.FIGURES_ROOT
SCRIPTS = _HAT_DIR
PRODUCERS = FIGURES / "supporting" / "producers.json"

# Every figure folder, in reading order, with the question it answers; unknown folders go under other
LAYOUT = {
    "1-site": "Where the reach is, how the 90 model domains tile it, and what one domain is.",
    "2-observations": "What was measured: CoastSat shoreline, the digitised dune lines, the mean shoreline on imagery.",
    "2-observations/1-shoreline": "CoastSat shoreline-change rates by domain and period.",
    "2-observations/2-mean-shoreline": "The CoastSat mean shorelines: the three the model starts from and is graded against, and each start window on aerial imagery.",
    "2-observations/2-mean-shoreline/line_and_band": "The mean line and its spread.",
    "2-observations/2-mean-shoreline/with_domains": "The same with the model domain boxes.",
    "2-observations/2-mean-shoreline/with_positions": "The same with every satellite position in the window.",
    "2-observations/3-duneline": "The digitised dune lines: where they sit, how they moved, beach width, distance to NC-12.",
    "2-observations/4-shoreline-vs-duneline": "CoastSat shoreline change against dune-line change, side by side.",
    "2-observations/5-transect-profiles": "Observed cross-shore elevation profiles from the lidar surveys, 1996-2019: one per GIS domain, plus named examples.",
    "3-model-inputs": "How each model input is built from its source data, one folder per data/hatteras_init/ step.",
    "3-model-inputs/0-elevation": "Which survey supplies each domain's topography, and the resample to 10 m.",
    "3-model-inputs/1-barrier3d-domains": "How one domain's Barrier3D arrays are cut from the DEM.",
    "3-model-inputs/1-barrier3d-domains/initial_island": "The whole island as the model starts it, per start year.",
    "3-model-inputs/2-brie-offset": "How the BRIE shoreline offset (the island's planform) is built.",
    "3-model-inputs/3-env-forcings": "Storms and sea level: how the storm series is built and the forcing record per chain.",
    "3-model-inputs/4-mgmt-forcings": "NC-12 setbacks, the management timeline and rules, and where the reach is managed.",
    "3-model-inputs/5-scr": "How the observed shoreline-change target is built from CoastSat.",
    "3-model-inputs/6-scr-smooth": "Why the observed target is smoothed on the transects at a 7-domain LOWESS window.",
    "3-model-inputs/7-source-sink": "The source/sink (background erosion) field and the end-domain solve.",
    "3-model-inputs/9-dune-toes": "The dune toe the collision module reads, one per GIS domain, and how it is picked.",
    "4-model-mechanics": "How the models work, drawn from a finished Hatteras run.",
    "4-model-mechanics/1-barrier3d": "Barrier3D: one domain through a storm year and over a window.",
    "4-model-mechanics/2-brie": "BRIE: alongshore diffusion, the wave asymmetry, and the domain order.",
    "4-model-mechanics/3-cascade": "CASCADE: the coupling loop, the island as held, the shoreline split, the management modules.",
    "4-model-mechanics/4-storm-routing": "How Barrier3D routes overwash, replayed storm by storm.",
    "5-results": "What the model gives: hindcasts against CoastSat, every management scenario, worked examples (empty until the next hindcast).",
    "style": "The house style sheet every figure is drawn under.",
}

# Where do I find ...: common questions pointed at checked paths
FAQ = [
    ("Where is the study area / a map of the domains?", "1-site/study-area/study_area.png"),
    ("Which way do the domain numbers run?", "4-model-mechanics/2-brie/brie_domain_orientation.png"),
    ("What does one domain look like as the model reads it?", "1-site/domain-geometry/domain_grid.png"),
    ("What are the observed shoreline-change rates?", "2-observations/1-shoreline/observed_rates.png"),
    ("How do the two calibration periods compare (observed)?", "2-observations/1-shoreline/coastsat_calibration_periods.png"),
    ("How has the dune line moved?", "2-observations/3-duneline/duneline_positions_overview.png"),
    ("Shoreline change vs dune-line change?", "2-observations/4-shoreline-vs-duneline/coastsat_endpoint_vs_duneline_1997_2009_2023_stacked.png"),
    ("What does the 1996-2009 calibration run read, all on one page?", "3-model-inputs/inputs_overview_1996_2009.png"),
    ("What does the 2009-2025 test run read, all on one page?", "3-model-inputs/inputs_overview_2009_2025.png"),
    ("What island does the model start from?", "3-model-inputs/1-barrier3d-domains/initial_island/1996/terrain/island_1996.png"),
    ("How is the island planform (BRIE offset) built?", "3-model-inputs/2-brie-offset/offset_build_1996.png"),
    ("Which storms reach the model?", "3-model-inputs/3-env-forcings/storm_record_1997_2009_2010_2025.png"),
    ("When and where was the reach managed?", "3-model-inputs/4-mgmt-forcings/timeline_1996_2025.png"),
    ("How is the observed target built?", "3-model-inputs/5-scr/observed_target_1996_2009.png"),
    ("Why is the target smoothed at 7 domains?", "3-model-inputs/6-scr-smooth/smoothing_window_comparison.png"),
    ("How does CASCADE couple Barrier3D and BRIE?", "4-model-mechanics/3-cascade/cascade_coupling_loop.png"),
    ("What does BRIE's wave asymmetry do?", "4-model-mechanics/2-brie/brie_asymmetry_explained.png"),
    ("How does overwash get routed in a storm?", "4-model-mechanics/4-storm-routing/storm_routing_hours.png"),
]
SKIP_PARTS = {"supporting", "talk", "_archive"}   # _archive/: superseded figures, kept out of the index
# -----------------------------------------------------------------------------


# A caption's first sentence, written to stand alone
def first_sentence(text: str) -> str:
    text = " ".join(text.split())
    m = re.search(r"(.+?\.)(?:\s|$)", text)
    s = (m.group(1) if m else text)
    return s if len(s) <= 220 else s[:217].rstrip() + "…"


# {figure file name: caption} from a folder's supporting/CAPTIONS.md
def captions(folder: Path) -> dict[str, str]:
    md = folder / "supporting" / "CAPTIONS.md"
    if not md.is_file():
        return {}
    out = {}
    for m in re.finditer(r"^\*\*`([^`]+)`\.\*\*\s*(.*?)(?=\n\*\*`|\Z)",
                         md.read_text(encoding="utf-8"), re.S | re.M):
        out[m.group(1)] = first_sentence(m.group(2))
    return out


# {file name: caption} from every CAPTIONS.md under data/ and output/comparisons/
def source_captions() -> dict[str, str]:
    out: dict[str, str] = {}
    for root in (REPO / "data", REPO / "output" / "comparisons"):
        for md in root.rglob("CAPTIONS.md"):
            if "archive" in md.parts or any(p.startswith("superseded") for p in md.parts):
                continue
            for name, text in captions(md.parent.parent if md.parent.name == "supporting"
                                       else md.parent).items():
                out.setdefault(name, text)
    return out


# {path under output/figures: script}, as regenerate_all_figures.py recorded it
def recorded_producers() -> dict[str, str]:
    if PRODUCERS.is_file():
        return json.loads(PRODUCERS.read_text(encoding="utf-8"))
    return {}


# {figure stem: script}, by searching scripts/ for the file name
def searched_producers() -> dict[str, str]:
    hits: dict[str, str] = {}
    for py in SCRIPTS.rglob("*.py"):
        if "__pycache__" in py.parts or "superseded" in str(py):
            continue
        text = py.read_text(encoding="utf-8", errors="ignore")
        rel = py.relative_to(SCRIPTS).as_posix()     # as regenerate_all_figures names producers
        for m in re.finditer(r'["\']([a-z0-9_]+)\.png["\']', text):
            hits.setdefault(m.group(1), rel)
    return hits


# Every folder under output/figures holding a PNG, talk/ and supporting/ aside
def figure_dirs() -> list[Path]:
    dirs = {p.parent for p in FIGURES.rglob("*.png")}
    return sorted(d for d in dirs
                  if not SKIP_PARTS.intersection(d.relative_to(FIGURES).parts))


# The layout as an indented tree with figure counts
def tree_lines() -> list[str]:
    lines = ["```", "output/figures/"]
    for key, blurb in LAYOUT.items():
        d = FIGURES / key
        if not d.is_dir():
            continue
        n = sum(1 for p in d.rglob("*.png") if not SKIP_PARTS & set(p.parts))
        depth = key.count("/")
        name = key.split("/")[-1] + "/"
        short = blurb.split(":")[0].split(".")[0]
        lines.append(f"{'  ' * (depth + 1)}{name:<{30 - 2 * depth}} {n:>3}  {short}")
    n = sum(1 for p in FIGURES.rglob("*.png") if "talk" in p.parts and not {"supporting", "_archive"} & set(p.parts))
    if n:
        lines.append(f"  {'<topic>/talk/':<30} {n:>3}  projector versions, inside each topic folder")
    lines.append("```")
    return lines


# Run: gather captions and producers, write the README
def main() -> Path:
    recorded = recorded_producers()
    searched = searched_producers()
    elsewhere = source_captions()
    lines = [
        "# output/figures — the map",
        "",
        "Every figure this project publishes for a manuscript, poster or talk, in the",
        "paper's order: where → what was observed → what the model is fed → how it works",
        "→ what it gives. **Generated** by `scripts/figure_making/tools/figure_index.py`;",
        "do not edit by hand.",
        "",
        "**Bring everything up to date:** `python scripts/figure_making/tools/regenerate_all_figures.py`",
        "(one folder: `--only 5-results`). Each figure's PDF and caption sit in the",
        "`supporting/` folder beside it; a `talk/` folder beside it holds the projector versions.",
        "Retired figures are deleted, never kept in here.",
        "",
    ]
    lines += tree_lines() + [""]

    lines += ["## Where do I find …", "", "| question | figure |", "|---|---|"]
    for q, rel in FAQ:
        mark = "" if (FIGURES / rel).is_file() else " **(missing)**"
        lines.append(f"| {q} | [`{rel}`]({rel}){mark} |")
    lines.append("")

    known = set(LAYOUT)
    dirs = figure_dirs()
    order = {k: i for i, k in enumerate(LAYOUT)}
    dirs.sort(key=lambda d: (order.get(d.relative_to(FIGURES).as_posix(), 999),
                             d.relative_to(FIGURES).as_posix()))
    total = 0
    for d in dirs:
        key = d.relative_to(FIGURES).as_posix()
        # initial_island/<year>/<scheme> fold into their parent's heading
        head = next((k for k in sorted(known, key=len, reverse=True)
                     if key == k or key.startswith(k + "/")), None)
        caps = captions(d)
        pngs = sorted(d.glob("*.png"))
        if not pngs:
            continue
        title = key if head == key else f"{key}"
        blurb = LAYOUT.get(key) or (LAYOUT.get(head, "") if head else "**Not in the layout** — add it to figure_index.LAYOUT.")
        lines += [f"### `{title}/`", "", blurb, "",
                  "| figure | shows | drawn by | drawn |", "|---|---|---|---|"]
        for png in pngs:
            rel = png.relative_to(FIGURES).as_posix()
            script = recorded.get(rel) or searched.get(png.stem, "—")
            when = datetime.fromtimestamp(png.stat().st_mtime).strftime("%Y-%m-%d")
            lines.append(f"| [`{png.name}`]({rel}) | {caps.get(png.name) or elsewhere.get(png.name, '—')} | "
                         f"`{script}` | {when} |")
            total += 1
        lines.append("")

    out = FIGURES / "README.md"
    out.write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote {out} ({total} figures listed, talk versions aside)")
    return out


if __name__ == "__main__":
    main()
