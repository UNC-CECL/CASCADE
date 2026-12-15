"""
Island evolution, model against lidar, one frame per model year: GIFs for a 1996-2009 hindcast.

    from cascade_pipeline.plotting.model_vs_lidar_evolution import run_area_gifs
    run_area_gifs(run_dir)

    python -m cascade_pipeline.plotting.model_vs_lidar_evolution                 # the 12 areas, default run
    python -m cascade_pipeline.plotting.model_vs_lidar_evolution --run-dir <run folder>
    python -m cascade_pipeline.plotting.model_vs_lidar_evolution --gis 84 90 --name rodanthe   # one area, + overwash

Every frame is the end of one model year (Barrier3D keeps the state at the end of each year):
    (a) the model's ground that year: its two dune rows and its interior, placed on the lidar's cells by the run's
        own dune migration (as in the area report), domains side by side, ocean at the bottom;
    (b) the lidar: the latest survey at or before that model year (the area report's survey-to-year matching;
        the title says when it is an earlier year's), the 1996 start in the first frame;
    and, for a single area from the command line, (c) the model's overwash that year per domain (QowTS).
Both maps are drawn as distance from each profile's 1996 front-row pick, so the domains line up at the dune; the
1996 pick (dotted) and NC-12 (magenta; dashed, its line before a relocation during the hindcast) on both, and the
year's storm count and largest storm above.

Moved here from input_prep/1-barrier3d-domains/2-dune-topo/variants/first_above_berm/hindcast_tests/
(HAT_first_above_berm_area_gif.py) on 2026-12-07. It still draws on that folder's scripts: the area report
(HAT_first_above_berm_area_report.py: placing the model on the lidar's cells, NC-12, storm names), the model-vs-lidar
comparison (survey-to-year matching, the study's run folders) and the fab_manual picks and survey arrays.

Run by make_run_figures (figure_making/model_output/run_figures.py) after every hindcast that starts from the
fab_manual 1996 dunes, the only start the picks and survey arrays here are drawn for; other runs are skipped. The
island goes in AREAS: 12 named stretches of at most 8 domains (Hannah, 2026-12-07: "show panel a and b for all
future runs ... so I can always compare the modeled and observations").

Writes <run folder>/animations/model_vs_lidar_evolution/<nn>_<area>_gis<a>-<b>.gif; a single area (--gis) goes
to <study>/figures/5-model-dune-vs-lidar/<run>/areas/<name>_gis<a>-<b>_evolution.gif with its last frame as PNG.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-07
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.animation import PillowWriter  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

_HAT_DIR = next(_p for _p in Path(__file__).resolve().parents if (_p / "hatteras_paths.py").exists())
FAB_TESTS = (_HAT_DIR / "input_prep" / "1-barrier3d-domains" / "2-dune-topo" / "variants" / "first_above_berm"
             / "hindcast_tests")
for _p in (_HAT_DIR, FAB_TESTS):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
import HAT_first_above_berm_area_report as R  # noqa: E402  (the model-on-lidar placement, NC-12, storm names)
from HAT_first_above_berm_area_report import M, P  # noqa: E402  (study runs and survey matching; picks, surveys)
from cascade_pipeline.saved_runs import load_saved_cascade  # noqa: E402
from hatteras_paths import WORKSPACE  # noqa: E402
from site_layer.hat_figure_style import apply_style  # noqa: E402
from site_layer.hatteras_site_config import HATTERAS_DOMAINS  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
# (file number, file name, title, first GIS, last GIS): the site config's areas, the NCDOT hot spots and the
# village zones, at most 8 domains each (Hannah, 2026-12-07)
AREAS = (
    (1, "cape_point", "Cape Point", 1, 7),
    (2, "buxton", "Buxton (NCDOT hot spot)", 8, 14),
    (3, "buxton_avon", "Buxton to Avon", 15, 20),
    (4, "avon_village", "Avon village", 21, 27),
    (5, "avon_hotspot", "Avon (NCDOT hot spot)", 28, 35),
    (6, "mid_island_south", "Mid-island, south", 36, 43),
    (7, "mid_island_central", "Mid-island, central", 44, 51),
    (8, "mid_island_north", "Mid-island, north", 52, 59),
    (9, "wimble_shoals", "Wimble Shoals", 60, 67),
    (10, "salvo_waves", "Salvo and Waves", 68, 75),
    (11, "rodanthe", "Rodanthe", 76, 83),
    (12, "pea_island", "Pea Island (NCDOT S-curves)", 84, 90),
)
OUT_SUB = Path("animations") / "model_vs_lidar_evolution"
PRODUCT, DUNES = "1996-start", "fab_manual"    # the only start the picks and survey arrays here belong to
ROWS = (-5, 45)           # cells from each profile's 1996 front-row pick (ocean -, sound +); widened to fit NC-12
FPS = 1.0
HOLD_LAST = 3             # frames the last year is held
DPI = 85
C_Q = "#1f78b4"
# -----------------------------------------------------------------------------


def _months(flown):
    """'2004-04-01 to 2004-09-30' -> 'Apr–Sep' (as dune_crest_comparison._months; plotting modules don't import
    each other)."""
    parts = [pd.Timestamp(p) for p in str(flown).split(" to ")]
    names = [p.strftime("%b") for p in parts]
    return names[0] if len(set(names)) == 1 else f"{names[0]}–{names[-1]}"


def _picks_file(version):
    """The dune picks a run's start was built from: fab_manual's export, or a version's own dune_source_rows.csv
    (fab_crest, 2026-12-07: the same survey arrays, the rows moved); None if the version has none."""
    if version == DUNES:
        return P.EXPORT / "dune_source_rows.csv"
    if not version:
        return None
    from site_layer.hat_topo_version import dune_topo_variant_dir
    f = dune_topo_variant_dir(PRODUCT, version) / "dune_source_rows.csv"
    return f if f.is_file() else None


def applies(run_dir):
    """(True, "") if the run can be drawn here, else (False, why)."""
    run_dir = Path(run_dir)
    meta_file = run_dir / f"{run_dir.name}_run_metadata.json"
    if not meta_file.is_file():
        return False, f"no {meta_file.name}"
    ident = json.loads(meta_file.read_text(encoding="utf-8"))["identity"]
    if ident.get("topo_product") != PRODUCT or (ident.get("topo_dune_version") != DUNES
                                                and _picks_file(ident.get("topo_dune_version")) is None):
        return False, (f"starts from {ident.get('topo_product')} {ident.get('topo_dune_version')}; "
                       f"these are drawn for {PRODUCT} {DUNES} only")
    if not (run_dir / f"{run_dir.name}.npz").is_file():
        return False, "the run saved no model state"
    return True, ""


class RunData:
    """What every area of one run needs, loaded once."""

    def __init__(self, run_dir):
        self.run_dir = rd = Path(run_dir)
        self.meta = json.loads((rd / f"{rd.name}_run_metadata.json").read_text(encoding="utf-8"))
        self.first_model_year = int(self.meta["period"]["first_model_year"])
        self.cascade = load_saved_cascade(rd / f"{rd.name}.npz")
        self.dom = HATTERAS_DOMAINS.for_total(len(self.cascade.barrier3d))
        self.arrays = dict(np.load(P.CACHE))
        self.picks = pd.read_csv(_picks_file(self.meta["identity"].get("topo_dune_version")))
        self.states = M.survey_states(self.first_model_year)
        self.cat = pd.read_csv(WORKSPACE / "data" / "hatteras_init" / R.STORM_TYPES, parse_dates=["peak"])
        self.dune_moves = self._dune_moves()

    def _dune_moves(self):
        """{gis: (state, rows)} for a run with the 1999 dune move (dune_relocations): from that state on the
        model's dune and interior sit `rows` further landward than shoreline retreat alone puts them (the rows
        removed by the move, as roadway.apply_dune_relocation computed them)."""
        flag = self.meta.get("dunes and roadway", {}).get("dune_relocations", False)
        if not (flag[0] if isinstance(flag, (list, tuple)) else flag):
            return {}
        import os
        from site_layer.hatteras_site_config import hatteras_dune_events
        sched = self.meta["dunes and roadway"].get("dune_move_schedule", "")
        sched = sched[0] if isinstance(sched, (list, tuple)) else sched
        old = os.environ.get("HAT_DUNE_MOVE_SCHEDULE")
        if sched:                                       # the run's own schedule (older runs: the default)
            os.environ["HAT_DUNE_MOVE_SCHEDULE"] = sched
        try:
            events = hatteras_dune_events()
        finally:
            if old is None:
                os.environ.pop("HAT_DUNE_MOVE_SCHEDULE", None)
            else:
                os.environ["HAT_DUNE_MOVE_SCHEDULE"] = old
        moves = {}
        for event in events:
            t = event.year - self.first_model_year
            for g, move in event.move_rows.items():
                b = self.cascade.barrier3d[self.dom.gis_to_pad(g)]
                migrated = -int(round(float(np.sum(np.asarray(b.ShorelineChangeTS, float)[:t + 1]))))
                if move - migrated > 0:
                    moves[g] = (t, move - migrated)
        return moves

    def rows_of(self, g, k, col="full_source_row_zero_based"):
        p = self.picks
        return p[(p.domain == g) & (p.dune_row == k)].set_index("alongshore_profile")[col]


def area_gif(data, lo, hi, title, out, overwash=False, fps=FPS, last_png=False):
    """One area's GIF: (a) model and (b) lidar each model year, and (c) overwash bars if `overwash`."""
    gis_list = list(range(lo, hi + 1))
    states, arrays, cat = data.states, data.arrays, data.cat
    surveys = [s for s in states if f"{s}_{lo}" in arrays]
    d1s = {g: data.rows_of(g, 1) for g in gis_list}
    d2s = {g: data.rows_of(g, 2) for g in gis_list}
    firsts = {g: data.rows_of(g, 1, "interior_first_source_row") for g in gis_list}
    blocks = {g: data.cascade.barrier3d[data.dom.gis_to_pad(g)] for g in gis_list}
    lines = {g: {v: R.road_line(g, v) for v in (1978, 2008)} for g in gis_list}
    nt = len(blocks[lo].QowTS)
    years = [data.first_model_year - 1 + t for t in range(nt)]

    # Cross-shore range: ROWS, widened so NC-12 fits
    far = max((c[0] - d1s[g][j] for g in gis_list for v in (1978, 2008)
               for j, c in lines[g][v].crossings.items() if len(c) == 1 and j in d1s[g].index), default=0)
    r_lo, r_hi = ROWS[0], max(ROWS[1], int(far) + 6)
    n_rows, w = r_hi - r_lo, 50
    ext = (0, len(gis_list), r_lo * 10, r_hi * 10)

    def canvas_from(per_domain):
        """per_domain {g: {profile: (rows, z)}} -> (n_rows, w * domains) on offsets from the 1996 pick."""
        out_ = np.full((n_rows, w * len(gis_list)), np.nan)
        for k, g in enumerate(gis_list):
            for j, (rows, z) in per_domain[g].items():
                i = rows - d1s[g][j] - r_lo
                ok = (i >= 0) & (i < n_rows)
                out_[i[ok], k * w + j] = z[ok]
        return out_

    def lidar(key):
        return canvas_from({g: {j: (np.arange(arrays[f"{key}_{g}"].shape[1]), arrays[f"{key}_{g}"][j])
                                for j in d1s[g].index} for g in gis_list})

    def model(t):
        def moved(g):                                   # rows a dune move has added landward by state t
            t_ev, n = data.dune_moves.get(g, (None, 0))
            return n if t_ev is not None and t >= t_ev else 0
        return canvas_from({g: R.model_on_raw(blocks[g], t, firsts[g] + moved(g), d1s[g] + moved(g),
                                              d2s[g] + moved(g)) for g in gis_list})

    roads = {g: data.cascade.roadways[data.dom.gis_to_pad(g)] for g in gis_list}

    def model_road_offset(g, t):
        """Cells from the 1996 pick to the middle of the model's road at state t (None: no road)."""
        r = roads[g]
        if (r is None or getattr(r, "_road_setback_TS", None) is None
                or not data.cascade._roadway_management_module[data.dom.gis_to_pad(g)]):  # no road in the model
            return None
        sb = float(np.asarray(r._road_setback_TS, float)[t])
        if not np.isfinite(sb):
            return None
        t_ev, n = data.dune_moves.get(g, (None, 0))
        moved = n if t_ev is not None and t >= t_ev else 0
        shift = int(np.cumsum(np.asarray(blocks[g].ShorelineChangeTS, float))[t])
        first = float(np.median(firsts[g] - d1s[g]))
        width = float(np.asarray(r._road_width_TS, float)[t]) / 10 if hasattr(r, "_road_width_TS") else 2
        return first - shift + moved + int(sb / 10) + width / 2

    def survey_for(t):
        """The latest survey whose model state is at or before t (None: the 1996 start)."""
        done = [sv for sv in surveys if states[sv][0] <= t]
        return max(done, key=lambda sv: states[sv][0]) if done and t > 0 else None

    qow = np.array([[float(blocks[g].QowTS[t]) for g in gis_list] for t in range(nt)])

    apply_style()
    plt.rcParams.update({"font.family": "Arial", "axes.titleweight": "bold"})
    cmap = plt.get_cmap("terrain").copy()
    cmap.set_bad("0.85")
    if overwash:
        fig = plt.figure(figsize=(14, 10.5))
        gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, .42], width_ratios=[1, .015], left=.07, right=.93, top=.86,
                              bottom=.08, hspace=.38, wspace=.025)
        legend_y, head_y, sub_y = .905, .945, .915
    else:
        fig = plt.figure(figsize=(14, 8.6))
        gs = fig.add_gridspec(2, 2, width_ratios=[1, .015], left=.07, right=.93, top=.84, bottom=.1, hspace=.3,
                              wspace=.025)
        legend_y, head_y, sub_y = .895, .945, .91
    ax_m, ax_l = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0])
    ax_cb = fig.add_subplot(gs[:2, 1])
    ims, road_artists = [], {ax_m: [], ax_l: []}
    for ax in (ax_m, ax_l):
        im = ax.imshow(np.full((n_rows, w * len(gis_list)), np.nan), cmap=cmap, vmin=P.VMIN, vmax=P.VMAX,
                       origin="lower", aspect="auto", interpolation="nearest", extent=ext)
        ims.append(im)
        for k in range(1, len(gis_list)):
            ax.axvline(k, color="0.35", lw=.6)
        for k in range(len(gis_list)):  # the 1996 picks sit on 0 m by construction: a reference line
            ax.plot([k, k + 1], [5, 5], color=R.C_PICK, lw=.9, ls=(0, (1, 1.5)), zorder=4)
        ax.set_xlim(ext[0], ext[1])
        ax.set_ylim(ext[2], ext[3])
        ax.set_xticks(np.arange(len(gis_list)) + .5, [f"GIS {g}" for g in gis_list], fontsize=9.5)
        ax.tick_params(axis="x", length=0)
        ax.set_ylabel("Distance from the 1996 dune pick (m)\nocean ↓   sound ↑", fontsize=9.5)
    cb = fig.colorbar(ims[0], cax=ax_cb)
    cb.set_label("Elevation (m above MHW); grey, no data or outside the model grid", fontsize=9.5)
    t_m = ax_m.set_title("", loc="left", fontsize=11.5)
    t_l = ax_l.set_title("", loc="left", fontsize=11.5)

    if overwash:
        ax_q = fig.add_subplot(gs[2, 0])
        xq = np.arange(len(gis_list))
        bars = ax_q.bar(xq, np.zeros(len(gis_list)), width=.55, color=C_Q)
        q_txt = [ax_q.text(x, 0, "", ha="center", va="bottom", fontsize=9) for x in xq]
        ax_q.set_xticks(xq, [f"GIS {g}" for g in gis_list], fontsize=9.5)
        ax_q.set_xlim(-.5, len(gis_list) - .5)
        ax_q.set_ylim(0, max(1.0, qow.max() * 1.25))
        ax_q.set_ylabel("Model overwash\n(m³/m)", fontsize=9.5)
        ax_q.grid(axis="y", alpha=.3)
        t_q = ax_q.set_title("", loc="left", fontsize=11.5)

    fig.legend(handles=[Line2D([], [], color=R.C_PICK, lw=.9, ls=(0, (1, 1.5)), label="1996 dune pick (0 m)")]
               + (R.road_handles(gis_list) if any(lines[g][2008].crossings for g in gis_list) else []),
               loc="upper right", ncol=3, frameon=False, fontsize=9.5,
               bbox_to_anchor=(.93, legend_y))
    head = fig.text(.07, head_y, "", fontsize=15, fontweight="bold")
    sub = fig.text(.07, sub_y, "", fontsize=10, color="0.3")
    fig.text(.07, .02, f"Run {data.run_dir.name}. Each profile drawn from its 1996 front-row pick, so the domains "
             "line up at the dune; the model's ground is placed on the lidar's cells by the run's dune migration.",
             fontsize=8.5, color="0.35")

    def draw(t):
        y = years[t]
        ims[0].set_data(model(t))
        sv = survey_for(t)
        ims[1].set_data(lidar("start" if sv is None else sv))
        for ax, yr in ((ax_m, y), (ax_l, 1996 if sv is None else sv)):
            for a in road_artists[ax]:
                a.remove()
            road_artists[ax] = []
            if ax is ax_m and roads:  # HAT 2026-12-08 (Hannah): the model's NC-12 as the model has it, a straight
                # band setback/10 interior rows behind the dune, 2 cells wide (roadway_manager), at this state
                for k, g in enumerate(gis_list):
                    rs = model_road_offset(g, t)
                    if rs is not None:
                        road_artists[ax] += ax.plot([k, k + 1], [rs * 10, rs * 10], **R.road_kw(True, 1.6))
                continue
            for k, g in enumerate(gis_list):
                d1 = d1s[g]
                for v, cur in R.roads_for(g, yr):
                    for seg in lines[g][v].segments:
                        ok = np.isin(seg[:, 0].astype(int), d1.index)
                        if ok.any():
                            sg = seg[ok]
                            road_artists[ax] += ax.plot(k + (sg[:, 0] + .5) / 50,
                                                        (sg[:, 1] - d1[sg[:, 0].astype(int)].values + .5) * 10,
                                                        **R.road_kw(cur, 1.4))
        if t == 0:
            t_m.set_text("(a) Model, 1996 start (built from the 1996 lidar)")
            t_l.set_text("(b) Lidar, 1996 start")
        else:
            t_m.set_text(f"(a) Model, end of {y}")
            same = states[sv][0] == t if sv is not None else False
            t_l.set_text(f"(b) Lidar, {_months(states[sv][1])} {sv}" +
                         ("" if same else "  (no survey for this year: the latest one)"))
        if overwash:
            for bar, txt, v in zip(bars, q_txt, qow[t]):
                bar.set_height(v)
                txt.set_position((txt.get_position()[0], v))
                txt.set_text(f"{v:.0f}" if t else "")
            t_q.set_text(f"(c) Model overwash, {y}" if t else "(c) Model overwash")
        head.set_text(f"{title}, GIS {lo}–{hi}: " + ("1996, the start" if t == 0 else f"end of {y}"))
        if t == 0:
            sub.set_text("")
            return
        yr = cat[cat.calendar_year == y]
        if len(yr):
            big = yr.loc[yr.rhigh_m.idxmax()]
            txt = (f"{len(yr)} storms in {y}; largest {R.storm_name(big)}, {big.peak:%d %b}, peak runup "
                   f"{big.rhigh_m:.1f} m above MHW")
        else:
            txt = f"No storms in {y}"
        if overwash:
            txt += f"  ·  overwash since 1996, mean of the domains {qow[1:t + 1].sum(axis=0).mean():.0f} m³/m"
        sub.set_text(txt)

    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    writer = PillowWriter(fps=fps)
    with writer.saving(fig, str(out), dpi=DPI):
        for t in range(nt):
            draw(t)
            for _ in range(HOLD_LAST if t == nt - 1 else 1):
                writer.grab_frame()
    if last_png:
        fig.savefig(out.with_suffix(".png"), dpi=130, facecolor="white")
    plt.close(fig)
    return out


def run_area_gifs(run_dir, areas=AREAS, fps=FPS):
    """The pipeline's entry: every area's GIF into the run folder. Returns the paths ([] if the run is skipped)."""
    ok, why = applies(run_dir)
    if not ok:
        print(f"  model vs lidar GIFs  skipped: {why}")
        return []
    t0 = time.time()
    data = RunData(run_dir)
    paths = []
    for num, slug, title, lo, hi in areas:
        out = Path(run_dir) / OUT_SUB / f"{num:02d}_{slug}_gis{lo}-{hi}.gif"
        paths.append(area_gif(data, lo, hi, title, out, fps=fps))
    print(f"  model vs lidar GIFs  {len(paths)} areas -> {Path(run_dir) / OUT_SUB} ({time.time() - t0:.0f} s)")
    return paths


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--run-dir", type=Path, help="a run folder (default: the study run --run)")
    ap.add_argument("--run", default=M.RUN, help="a run of the first-above-berm study, by its folder name")
    ap.add_argument("--gis", type=int, nargs=2, metavar=("FIRST", "LAST"),
                    help="one area only, with the overwash bars, into the study's area-report folder")
    ap.add_argument("--name", default="area", help="with --gis: the file name")
    ap.add_argument("--fps", type=float, default=FPS)
    args = ap.parse_args()
    run_dir = args.run_dir or M.run_dir(args.run)
    if args.gis is None:
        run_area_gifs(run_dir, fps=args.fps)
        return
    lo, hi = args.gis
    ok, why = applies(run_dir)
    if not ok:
        raise SystemExit(why)
    out = M.OUT_ROOT / args.run / "areas" / f"{args.name}_gis{lo}-{hi}_evolution.gif"
    area_gif(RunData(run_dir), lo, hi, args.name.replace("_", " ").title(), out, overwash=True, fps=args.fps,
             last_png=True)
    print(f"wrote {out} and {out.with_suffix('.png').name}")


if __name__ == "__main__":
    main()
