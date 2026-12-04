"""
The first-above-berm review as one PDF to go through with a peer: the island, one page per domain, Table S1, methods.

    python HAT_first_above_berm_review_pdf.py                       # 1996, all 90 domains
    python HAT_first_above_berm_review_pdf.py --start 2009 --label "pass 2"
    python HAT_first_above_berm_review_pdf.py --domains 21 45 59    # just these pages
    python HAT_first_above_berm_review_pdf.py --layout editor       # domain pages as the editor draws them

Pages (2026-12-03): 1, the island (--summary-only writes just this): (a) lidar elevation with the reviewed front and
back dune crests and NC-12, (b) the model domains with NC-12 as the model's straight band, each domain at its BRIE
dune-line offset (--island straight: no offset), villages shaded, NCDOT hot spots in dashed boxes. Then five 9 km
sections (domains 1-18 ... 73-90; --no-sections leaves them out): the beach-dune band with each profile aligned on its
shoreline, and the crest heights alongshore, so joins between domains show. Then one page per
domain, after the lab's review figure: (a) aerial, (b) lidar elevation, (c) the dune crests zoomed with the profile
lines, (d) the model domain; (e) profiles 0, 50 ... 450 m with the berm line (--layout editor: the editor's Save
figure instead). Then Table S1 (every domain with an edit, a reason, a note, a flag left or no review yet), then
a methods and data page; 1996 sources are filled in (a 2009 start still gets [bracket] placeholders). Elevation colours: the editor's shared
terrain scale (a blue/YlGn scale was tried 2026-12-03 and reverted). Every page has a running footer and page number; PDF metadata is set.

Reads the live review (exclusions.json, review_progress.json); changes nothing. Writes
first_above_berm_review_<year>_<time>.pdf into the version's folder (2-dune-topo/2-first-above-berm/fab_manual for
1996), or into <review>/outlier_review/first_above_berm/review_pdf/ for a partial PDF.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-03
"""
from __future__ import annotations

import argparse
import os
import sys
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "editor"))  # interactive_first_above_berm.py

HOT_SPOTS = {"Buxton": (8, 14), "Avon": (28, 35), "Rodanthe": (84, 88)}  # NCDOT NC-12 hot spots (GIS)
HOT_C = "#fff3c4"  # pale yellow
D1_C, D2_C, AUTO_C = "black", "red", "0.45"  # black, red, grey (same as the editor)
PICK_C, EXCL_C = "#fd8d3c", "#6a51a3"


def _panel(ax, letter, title):
    ax.set_title(f"({letter})  {title}", loc="left", fontsize=11, fontweight="bold", pad=4)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(labelsize=9)


def _hot_spots(ax, label=False):
    for name, (lo, hi) in HOT_SPOTS.items():
        ax.axvspan(lo - .5, hi + .5, color=HOT_C, zorder=0, lw=0)
        if label:
            ax.text((lo + hi) / 2, .03, name, transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                    fontsize=8.5, style="italic", color="0.3")


def draw_summary(pdf, plt, np, ed, runner, review, rows, args, berm_navd, berm, blue):
    """Page 1: one figure in a journal style, a stats table and a caption."""
    from datetime import datetime
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D

    n_dom, n_prof = len(rows), runner.ALONG_COLS
    gis = np.arange(1, n_dom + 1)
    fig = plt.figure(figsize=(17, 10.5))
    gs = fig.add_gridspec(4, 2, width_ratios=[3.1, 1], height_ratios=[1.35, 1, .55, .62],
                          left=.055, right=.985, top=.88, bottom=.15, hspace=.42, wspace=.12)
    ax_h, ax_s, ax_p, ax_r = (fig.add_subplot(gs[i, 0]) for i in range(4))
    for ax in (ax_s, ax_p, ax_r):
        ax.sharex(ax_h)

    # (a) heights
    _panel(ax_h, "a", "Dune crest height along the island")
    _hot_spots(ax_h, label=True)
    for q, colour, ls in ((1, D2_C, "--"), (0, D1_C, "-")):
        hq = np.array([r["h"][:, q] for r in rows])
        lo, med, hi = np.nanpercentile(hq, [25, 50, 75], axis=1)
        ax_h.fill_between(gis, lo, hi, color=colour, alpha=.13, lw=0, step="mid")
        ax_h.plot(gis, med, color=colour, lw=1.5, ls=ls, drawstyle="steps-mid")
    auto_med = np.nanmedian(np.array([r["h_auto"] for r in rows]), axis=1)
    ax_h.plot(gis, auto_med, color=AUTO_C, lw=1, ls=":", drawstyle="steps-mid")
    ax_h.axhline(0, color="0.3", lw=.8)
    ax_h.set_ylabel("Height above berm (m)", fontsize=10)
    sec = ax_h.secondary_yaxis("right", functions=(lambda y: y + berm_navd, lambda y: y - berm_navd))
    sec.set_ylabel("Elevation (m NAVD88)", fontsize=10, color="0.35")
    sec.tick_params(labelsize=9, colors="0.35")
    ax_h.spines["right"].set_visible(True)
    ax_h.spines["right"].set_color("0.6")
    ax_h.legend(handles=[Line2D([], [], color=D1_C, lw=1.5, label="D1 front row, hand reviewed"),
                         Line2D([], [], color=D2_C, lw=1.5, ls="--", label="D2 back row, hand reviewed"),
                         Line2D([], [], color=AUTO_C, lw=1, ls=":", label="D1 by the rule alone (before review)"),
                         Patch(color=D1_C, alpha=.13, label="interquartile range of 50 profiles"),
                         Patch(color=HOT_C, label="NCDOT NC-12 hot spot")],
                loc="upper left", bbox_to_anchor=(0, 1.0), ncol=5, fontsize=8, frameon=False,
                handlelength=2.2, columnspacing=1.4)
    top = np.nanmax(np.nanpercentile(np.array([r["h"][:, 1] for r in rows]), 75, axis=1))
    ax_h.set_ylim(min(-.6, np.nanmin(auto_med) - .3), top * 1.32)
    ax_h.grid(axis="y", alpha=.25, lw=.6)

    # (b) cross-shore move of D1 from the rule
    _panel(ax_s, "b", "Where the review moved D1, relative to the rule (positive = landward)")
    _hot_spots(ax_s)
    sh = np.array([r["shift"] for r in rows])
    lo, med, hi = np.nanpercentile(sh, [25, 50, 75], axis=1)
    ax_s.vlines(gis, lo, hi, color=blue, lw=3.2, alpha=.35)
    ax_s.scatter(gis, med, s=14, color=blue, zorder=3)
    ax_s.axhline(0, color="0.3", lw=.8)
    ax_s.set_ylabel("D1 shift (m)", fontsize=10)
    ax_s.grid(axis="y", alpha=.25, lw=.6)
    ax_s.legend(handles=[Line2D([], [], marker="o", ls="", color=blue, ms=4, label="median of 50 profiles"),
                         Line2D([], [], color=blue, lw=3.2, alpha=.35, label="interquartile range")],
                loc="upper left", ncol=2, fontsize=8, frameon=False)

    # (c) how much was edited
    _panel(ax_p, "c", "Hand edits per domain")
    _hot_spots(ax_p)
    picks = np.array([r["picks"] for r in rows])
    cells = np.array([r["cells"] for r in rows])
    ax_p.bar(gis, 100 * picks / n_prof, width=.8, color=PICK_C, lw=0)
    ax_p.set_ylabel("Profiles\nhand-picked (%)", fontsize=10)
    ax_p.set_ylim(0, 105)
    ax_p.set_yticks([0, 50, 100])
    ax_p.grid(axis="y", alpha=.25, lw=.6)
    tw = ax_p.twinx()
    has = cells > 0
    tw.scatter(gis[has], cells[has], marker="v", s=22, color=EXCL_C, zorder=4)
    tw.set_ylim(0, max(4, cells.max()) * 1.25)
    tw.set_ylabel("Excluded cells", fontsize=10, color=EXCL_C)
    tw.tick_params(labelsize=9, colors=EXCL_C)
    tw.spines["top"].set_visible(False)
    ax_p.legend(handles=[Patch(color=PICK_C, label="profiles with a hand-picked D1 (left axis)"),
                         Line2D([], [], marker="v", ls="", color=EXCL_C, label="excluded cells (right axis)")],
                loc="lower right", bbox_to_anchor=(1, 1.0), ncol=2, fontsize=8, frameon=False, borderaxespad=.2)

    # (d) reasons and review
    _panel(ax_r, "d", "Reason recorded for the edits, and review status")
    labels = [*ed.TAGS, "Reviewed"]
    for i, tag in enumerate(ed.TAGS):
        x = [r["n"] for r in rows if tag in r["tags"]]
        ax_r.scatter(x, [i] * len(x), marker="s", s=26, color=PICK_C, lw=0)
    done = [r["n"] for r in rows if r["reviewed"]]
    ax_r.scatter(done, [len(ed.TAGS)] * len(done), marker="s", s=26, color=blue, lw=0, alpha=.6)
    ax_r.set_yticks(range(len(labels)), labels, fontsize=9)
    ax_r.set_ylim(len(labels) - .4, -.6)
    ax_r.set_xlim(.3, n_dom + .7)
    ax_r.set_xticks([1, *range(10, n_dom + 1, 10)])
    ax_r.set_xlabel("GIS domain, south (Buxton) to north (Rodanthe); 500 m each", fontsize=10)
    ax_r.grid(axis="x", alpha=.25, lw=.6)
    ax_r.tick_params(axis="y", length=0)
    for ax in (ax_h, ax_s, ax_p):
        ax.tick_params(labelbottom=False)

    # stats table
    tx = fig.add_subplot(gs[:, 1])
    tx.axis("off")
    allh = np.concatenate([r["h"] for r in rows])
    alla = np.concatenate([r["h_auto"] for r in rows])
    alls = np.concatenate([r["shift"] for r in rows])

    def stat(v, off, fmt=".2f"):
        v = v[np.isfinite(v)]
        p25, p50, p75 = np.percentile(v, [25, 50, 75])
        return f"{p50 + off:{fmt}}", f"{p25 + off:{fmt}}–{p75 + off:{fmt}}"

    moved = alls[np.isfinite(alls)]
    tag_counts = {t_: sum(t_ in r["tags"] for r in rows) for t_ in ed.TAGS}
    table = [("Review", None, None),
             ("Domains reviewed", f"{len(done)} / {n_dom}", ""),
             ("Domains edited by hand", f"{sum(1 for r in rows if r['picks'] or r['cells'])}", ""),
             ("Profiles hand-picked", f"{picks.sum():,} / {n_dom * n_prof:,}",
              f"{100 * picks.sum() / (n_dom * n_prof):.0f}%"),
             ("Excluded cells", f"{cells.sum()}", f"{(cells > 0).sum()} domains"),
             ("Profiles missing D1 or D2", f"{sum(len(r['missing']) for r in rows)}", ""),
             ("Reason recorded (domains)", None, None),
             *[(f"   {k}", f"{v}", "") for k, v in tag_counts.items()],
             ("Crest height, m NAVD88", None, None),
             ("", "median", "IQR"),
             ("D1, reviewed", *stat(allh[:, 0], berm_navd)),
             ("D2, reviewed", *stat(allh[:, 1], berm_navd)),
             ("D1, rule alone", *stat(alla, berm_navd)),
             ("Crest height, m above berm", None, None),
             ("D1, reviewed", *stat(allh[:, 0], 0)),
             ("D2, reviewed", *stat(allh[:, 1], 0)),
             ("D1 move from the rule", None, None),
             ("Shift, m (+ landward)", *stat(alls, 0, ".0f")),
             ("Profiles moved landward", f"{(moved > 0).sum():,}", f"{100 * (moved > 0).mean():.0f}%"),
             ("Profiles unchanged", f"{(moved == 0).sum():,}", f"{100 * (moved == 0).mean():.0f}%"),
             ("Profiles moved seaward", f"{(moved < 0).sum():,}", f"{100 * (moved < 0).mean():.0f}%")]
    y, step = .985, .0335
    for name, v1, v2 in table:
        if v1 is None:
            y -= .012
            tx.text(0, y, name, transform=tx.transAxes, fontsize=10, fontweight="bold", color=blue, va="top")
            tx.plot([0, 1], [y - .027, y - .027], transform=tx.transAxes, color=blue, lw=.8, clip_on=False)
            y -= step + .004
            continue
        style = dict(transform=tx.transAxes, fontsize=9, va="top", color=ed.INK)
        if name == "":
            style.update(color="0.4", style="italic")
        tx.text(0, y, name, **style)
        tx.text(.74, y, v1, ha="right", **style)
        tx.text(1.0, y, v2, ha="right", **style)
        y -= step

    # title and caption
    label = f" ({args.label})" if args.label else ""
    fig.text(.055, .965, f"Hand-reviewed dune crests for the {args.start} model start, Hatteras Island{label}",
             fontsize=16, fontweight="bold", color=ed.INK)
    fig.text(.055, .937, f"First cell above the berm ({berm_navd:g} m NAVD88, {berm:.2f} m MHW) on each "
             f"shore-normal profile, checked by hand  ·  GIS domains 1–{n_dom}, {n_prof} profiles each, 10 m spacing",
             fontsize=11, color="0.35")
    caption = (
        f"Figure 1. Summary of the {args.start} first-above-berm dune review{label}. D1 is the first cell above the "
        f"berm on each profile, read from ocean to land; D2 is the next landward cell. Each domain was then reviewed by "
        f"hand: D1 was re-picked where the rule caught a spike, a pier or structure, a data gap or a low ridge in front "
        f"of the dune, and single bad cells were excluded. "
        f"(a) Median crest height of the 50 profiles in each domain, with the interquartile range, and D1 by the rule "
        f"alone for comparison. (b) Cross-shore distance from the rule's D1 to the reviewed D1 (10 m cells). "
        f"(c) Share of profiles with a hand-picked D1, and cells excluded. (d) Reason recorded in the editor, "
        f"and domains marked reviewed. Shading: NCDOT NC-12 hot spots (Buxton GIS 8–14, Avon 28–35, Rodanthe 84–88). "
        f"Elevation: {args.start} lidar DEM profiles; MHW = NAVD88 − {runner.MHW_M:g} m. "
        f"Source: {review.marks_path.name}, {review.progress_path.name}; drawn {datetime.now():%d %B %Y}.")
    import textwrap
    fig.text(.055, .095, textwrap.fill(caption, 245), fontsize=9, va="top", color="0.2", linespacing=1.45)
    pdf.savefig(fig)
    plt.close(fig)


def brie_offsets_m(start):
    """The start's BRIE dune-line offsets (m, one per GIS domain, larger = landward), the file the runs read."""
    sys.path.insert(0, str(HERE.parents[5]))  # Hatteras/, for site_layer
    from site_layer.hat_topo_version import offset_file
    import numpy as np
    path = offset_file(start, "unpadded", 90)
    table = np.loadtxt(path, delimiter=",", skiprows=1)
    return table[:, 1], path


ROAD_WIDTH_M = 20.0  # the runs' road_width


def model_road_setbacks(start, version):
    """NC-12 as the model sees it: {GIS: setback in m behind the dune rows} from the version's road_setback.csv
    (only v3's road span has one), and the file."""
    sys.path.insert(0, str(HERE.parents[5]))
    from site_layer.hat_topo_version import dune_topo_variant_dir
    path = dune_topo_variant_dir(f"{start}-start", version) / "road_setback.csv"
    import numpy as np
    gis, setback = np.loadtxt(path, delimiter=",")
    return dict(zip(gis.astype(int).tolist(), setback.tolist())), path


def model_road_rows(setback_m, cell_m):
    """First and last model-grid row of the road band (the grid is 2 dune rows, then the interior)."""
    first = 2 + int(setback_m / cell_m)  # truncation, as the road module does
    return first, first + int(ROAD_WIDTH_M / cell_m) - 1


# The villages as the runs define them (HAT_dune_collision.py VILLAGE_DOMAINS), one ROYGBIV colour each
VILLAGES = {"Buxton": (7, 8), "Avon": (21, 31), "Salvo": (68, 71), "Waves": (72, 76), "Rodanthe": (77, 83)}
VILLAGE_C = {"Buxton": "#e41a1c", "Avon": "#f2c200", "Salvo": "#4daf4a", "Waves": "#377eb8", "Rodanthe": "#984ea3"}
VILLAGE_TINT = .30  # village shading strength, 0 = white, 1 = full colour
WATER_C = "white"  # water on the island page (option D, 2026-12-03)
VILLAGE_ONE_C = "#555555"  # grey, for the one-colour options (Hannah, 2026-12-03; violet and pink tried)


ROAD_C = "#AE017E"  # NC-12: the magenta of the lidar figures (hat_lidar_strips.ROAD_C; Hannah, 2026-12-03)
HOT_C = "#b2182b"  # NC-12 hot spots: dark red, readable as small text and apart from the D2 red (2026-12-03)
HOT_NAMES = {"Buxton": "Buxton hot spot", "Avon": "Avon hot spot", "Rodanthe": "Rodanthe 'S' Curves"}  # NCDOT names


def draw_places(fig, ax_g, ax_m, dom_km, villages, hotspots):
    """Villages (bar under each map / shading behind / one-colour bar) and NCDOT hot spots (hatched row above /
    dashed boxes / numbered markers). Returns the caption sentence."""
    from matplotlib.patches import Rectangle
    span = lambda lo, hi: ((lo - 1) * dom_km, hi * dom_km)
    for ax in (ax_g, ax_m):
        if villages in ("bar", "single"):
            ax.tick_params(axis="x", pad=15)
        for name, (lo, hi) in VILLAGES.items():
            x0, x1 = span(lo, hi)
            colour = VILLAGE_ONE_C if villages in ("single", "shade1") else VILLAGE_C[name]
            if villages in ("shade", "shade1"):
                from matplotlib.colors import to_rgb  # a solid pale tint: see-through colour over the blue water muddies
                tint = [1 - VILLAGE_TINT * (1 - c) for c in to_rgb(colour)]
                ax.axvspan(x0, x1, color=tint, lw=0, zorder=-1)  # under the island, over the water
                ax.text((x0 + x1) / 2, .97, name, transform=ax.get_xaxis_transform(), ha="center", va="top",
                        fontsize=8.5, color=[.7 * c for c in to_rgb(colour)], fontweight="bold")  # darker, readable
            else:
                ax.add_patch(Rectangle((x0, -.055), x1 - x0, .045, transform=ax.get_xaxis_transform(),
                                       color=colour, clip_on=False, lw=0))
                ax.text((x0 + x1) / 2, -.0325, name, transform=ax.get_xaxis_transform(), ha="center",
                        va="center", fontsize=7, color="white", fontweight="bold", clip_on=False)
    if villages == "shade1":  # one colour: a solid line where two villages touch (Salvo | Waves | Rodanthe)
        from matplotlib.colors import to_rgb
        spans = sorted(VILLAGES.values())
        for (_, hi), (lo, _) in zip(spans, spans[1:]):
            if lo == hi + 1:
                for ax in (ax_g, ax_m):
                    ax.axvline(hi * dom_km, color=[.7 * c for c in to_rgb(VILLAGE_ONE_C)], lw=1, zorder=-.5)
    xt = ax_g.get_xaxis_transform()
    for i, (name, (lo, hi)) in enumerate(HOT_SPOTS.items(), 1):
        x0, x1 = span(lo, hi)
        if hotspots == "none":  # the section pages draw their own
            continue
        if hotspots == "hatch":
            ax_g.add_patch(Rectangle((x0, 1.012), x1 - x0, .035, transform=xt, facecolor="white", edgecolor="0.25",
                                     hatch="////", lw=.8, clip_on=False))
            ax_g.text((x0 + x1) / 2, 1.055, f"NC-12 hot spot, domains {lo}–{hi}", transform=xt, ha="center",
                      fontsize=8.5, color="0.2")
        elif hotspots == "box":
            for ax in (ax_g, ax_m):
                ax.add_patch(Rectangle((x0, 0), x1 - x0, 1, transform=ax.get_xaxis_transform(), fill=False,
                                       edgecolor=HOT_C, ls="--", lw=1.1, zorder=9))
            ax_g.text((x0 + x1) / 2, 1.015, HOT_NAMES[name], transform=xt, ha="center", fontsize=8.5, color=HOT_C)
        else:
            ax_g.plot((x0 + x1) / 2, 1.04, marker="v", ms=13, color="black", transform=xt, clip_on=False)
            ax_g.text((x0 + x1) / 2, 1.047, str(i), transform=xt, ha="center", va="center", fontsize=8,
                      color="white", fontweight="bold")
    names = ", ".join(f"{n} {a}–{b}" for n, (a, b) in VILLAGES.items())
    village_note = {"bar": f"Coloured bars: villages (domains {names}).",
                    "shade": f"Shading: villages (domains {names}).",
                    "shade1": f"Shading: villages, with a solid line between adjoining villages (domains {names}).",
                    "single": f"Purple bars: villages (domains {names})."}[villages]
    spots = "domains " + ", ".join(f"{n} {a}–{b}" for n, (a, b) in HOT_SPOTS.items())
    hot_note = {"none": f"NCDOT NC-12 hot spots ({spots}): dark red bar above (a), dark red dashed lines at their ends.",
                "hatch": f"Hatched: NCDOT NC-12 hot spots ({spots}).",
                "box": f"Red dashed boxes: NCDOT NC-12 hot spots ({spots}).",
                "marker": "Numbered markers: NCDOT NC-12 hot spots (" +
                          ", ".join(f"{i} {n} {a}–{b}" for i, (n, (a, b)) in enumerate(HOT_SPOTS.items(), 1))
                          + ")."}[hotspots]
    return f"{village_note} {hot_note}"


DOC_TITLE = "Hatteras Island: hand-reviewed dune crests for the {start} model start"
def metres(ax, axis="both"):
    """Tick labels in metres on a 10 m cell axis."""
    from matplotlib.ticker import FuncFormatter, MultipleLocator
    f = FuncFormatter(lambda v, _: f"{v * 10:.0f}")
    if axis in ("x", "both"):
        ax.xaxis.set_major_formatter(f)
    if axis in ("y", "both"):
        ax.yaxis.set_major_formatter(f)


def panel(ax, letter, title):
    ax.set_title(f"({letter}) {title}", loc="left", fontsize=10.5, fontweight="bold", pad=4)


def scale_bar(ax, cells, label):
    from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
    bar = AnchoredSizeBar(ax.transData, cells, label, "lower right", pad=.3, borderpad=.4, sep=2,
                          size_vertical=.4, color="black", frameon=True, fontproperties=dict(size=7.5))
    bar.patch.set(facecolor="white", alpha=.85, edgecolor="none")
    ax.add_artist(bar)


def draw_island_page(pdf, plt, np, ed, runner, review, rows, args, berm, cmap, norm, follow=True):
    """Page 1: the whole reach, the reviewed lidar elevation with the dune crests above, the model domains below. Each
    domain is lined up on its median D1 so the dune line runs on; with follow=True it is also shifted cross-shore by
    its BRIE dune-line offset, so the island bends as it really does (domains are shifted, not rotated). BRIE measures
    x landward, so a LARGER offset is MORE LANDWARD (Buxton, 6.2 km, sits ~6 km west of Rodanthe); column 0 is the
    domain's south end. Checked 2026-12-03: the road-to-dune gap joins across boundaries only with column 0 south
    (0.5 vs 4 cells), and with that the dune line joins with this sign (8 m median jump, 158 m with the other)."""
    n_dom, w = len(rows), runner.ALONG_COLS
    cell_km = runner.CELL_SIZE_M / 1000
    offsets, offset_path = brie_offsets_m(args.start)
    off_cells = np.round(offsets / runner.CELL_SIZE_M).astype(int) if follow else np.zeros(n_dom, int)

    gis_parts, model_parts = [], []
    for r in rows:
        n = r["n"]
        src = review.sources[n]
        res = review.evaluate(n)
        d = res["rows"]
        y0 = off_cells[n - 1]  # canvas row of this domain's dune line; larger offset = landward = down
        med = int(np.nanmedian(d[:, 0])) if np.isfinite(d[:, 0]).any() else 0
        gis_parts.append((n, src, y0 - med, d, review.roads[n].segments))
        dunes = np.where(res["dunes"].T > runner.WATER_M,
                         res["dunes"].T + review.settings["BERM_ELEV_NAVD_M"] - runner.MHW_M, np.nan)
        grid = np.vstack([dunes, res["topo"]])
        sb = args.setbacks.get(n)  # the model's road: a straight band at the version's setback
        band = [] if sb is None else [np.array([[-.5, (a + b) / 2], [w - .5, (a + b) / 2]])
                                      for a, b in [model_road_rows(sb, runner.CELL_SIZE_M)]]
        model_parts.append((n, grid, y0, band))

    def canvas(parts):
        top = min(p[2] for p in parts)
        bottom = max(p[2] + len(p[1]) for p in parts)
        out = np.full((bottom - top, n_dom * w), np.nan)
        for n, grid, y, *_ in parts:
            block = np.where(grid > runner.WATER_M + 1e-9, grid, np.nan)
            out[y - top:y - top + len(grid), (n - 1) * w:n * w] = block
        return out, top

    fig = plt.figure(figsize=(17, 10.5))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, .012], left=.05, right=.95, top=.85, bottom=.17, hspace=.36,
                          wspace=.02)
    ax_g, ax_m, ax_cb = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])
    span_km = n_dom * w * cell_km
    for ax, parts, letter, title in (
            (ax_g, gis_parts, "a", f"Lidar elevation ({args.start}) with the reviewed dune crests"),
            (ax_m, model_parts, "b", "Model domains: two dune rows and the interior at the start of the run")):
        grid, top = canvas(parts)
        extent = (0, span_km, (top + len(grid)) * cell_km, top * cell_km)
        image = ax.imshow(grid, cmap=cmap, norm=norm, extent=extent, aspect="auto", interpolation="nearest")
        ax.set_facecolor(WATER_C)  # water
        for n, g, y, *rest in parts:
            for s in rest[-1]:
                ax.plot(((n - 1) * w + s[:, 0]) * cell_km, (y + s[:, 1]) * cell_km, color=ROAD_C, lw=1.6)
        ax.set_title(f"({letter}) {title}", loc="left", fontsize=12, fontweight="bold", color=ed.INK, pad=30)
        ax.set_xlim(0, span_km)
        ax.set_ylim(extent[3], extent[2])  # ocean at the bottom, sound at the top
        ticks = [1, 10, 20, 30, 40, 50, 60, 70, 80, 90]
        ax.set_xticks([(t - .5) * w * cell_km for t in ticks], [str(t) for t in ticks])
        ax.set_ylabel("Cross-shore distance (km)\nocean ↓   sound ↑", fontsize=10)
        ax.tick_params(labelsize=9)
        from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
        bar = AnchoredSizeBar(ax.transData, 5, "5 km", "lower left", pad=.3, borderpad=.5, sep=2,
                              size_vertical=.04, color="black", frameon=False, fontproperties=dict(size=8))
        ax.add_artist(bar)
    for n, src, y, d, _ in gis_parts:
        x = ((n - 1) * w + np.arange(w)) * cell_km
        ax_g.plot(x, (y + d[:, 1]) * cell_km, color=ed.D2_C, lw=.5)
        ax_g.plot(x, (y + d[:, 0]) * cell_km, color=ed.D1_C, lw=.5)
    ax_m.set_xlabel("Domain (500 m alongshore each): Buxton (south) → Rodanthe (north)", fontsize=10)
    fig.colorbar(image, cax=ax_cb).set_label("Elevation (m above MHW)", fontsize=10)
    hot_note = draw_places(fig, ax_g, ax_m, w * cell_km, args.villages, args.hotspots)
    fig.canvas.draw()
    exag = []
    for ax in (ax_g, ax_m):
        bb = ax.get_window_extent()
        (x0, x1), (y1, y0) = ax.get_xlim(), ax.get_ylim()
        exag.append(abs(((x1 - x0) / bb.width) / ((y1 - y0) / bb.height)))
    fig.text(.05, .955, DOC_TITLE.format(start=args.start), fontsize=16, fontweight="bold", color=ed.INK)
    n_rev = sum(r["reviewed"] for r in rows)
    n_picks = sum(r["picks"] for r in rows)
    fig.text(.05, .93, f"{n_rev} of {n_dom} domains reviewed  ·  front dune crest hand-picked on {n_picks:,} of "
             f"{n_dom * w:,} profiles  ·  {sum(r['cells'] for r in rows)} cells excluded", fontsize=11, color="0.35")
    import textwrap
    caption = (f"Front dune crest (D1, black line): the first cell above the berm "
               f"({review.settings['BERM_ELEV_NAVD_M']:g} m NAVD88, {berm:.2f} m above MHW) on each cross-shore "
               f"profile after hand review; back dune crest (D2, red): the next landward cell. NC-12 (magenta) is "
               f"drawn where it lies in the lidar in (a) and as the model represents it in (b), a straight "
               f"{ROAD_WIDTH_M:g} m band in each domain at that domain's road setback; domains without a line have "
               f"no road in the model. {hot_note} Each domain is aligned on its median front dune crest"
               + (" and shifted cross-shore by its BRIE dune-line offset; domains are shifted, not rotated"
                  if follow else "") +
               f". Vertical exaggeration {exag[0]:.1f}× (a) and {exag[1]:.1f}× (b). Water is "
               f"{'white' if WATER_C.lower() in ('white', '#ffffff') else 'shaded'}. Methods and sources: last page.")
    fig.text(.05, .095, textwrap.fill(caption, 230), fontsize=9, va="top", color="0.2", linespacing=1.45)
    return fig


SECTIONS = [(1, 18), (19, 36), (37, 54), (55, 72), (73, 90)]  # the island in five 9 km pages (Hannah, 2026-12-03)
SEA_CELLS, LAND_CELLS = 8, 42  # section band: 80 m seaward to 420 m landward of each domain's median shoreline


def draw_section_page(plt, np, ed, runner, review, rows, args, berm, cmap, norm, lo, hi, letter_base=0):
    """One 9 km stretch: (a) the beach and dune band in the lidar with the front (black) and back (red) crests and
    NC-12; (b) the crest heights above the berm along every profile. Each PROFILE is lined up on its own shoreline
    (first cell above MHW from the ocean; a profile with none takes its neighbours'), which does not depend on the
    picks: aligning whole domains left each 500 m block tilted (the grids sit at an angle to the coast) and hid the
    joins. A domain picked too far seaward or landward shows as a step at its boundary (faint vertical lines). Village
    shading only in (b): in (a) it filled the water gaps and read as data."""
    w = runner.ALONG_COLS
    cell_km = runner.CELL_SIZE_M / 1000
    band = SEA_CELLS + LAND_CELLS
    doms = list(range(lo, hi + 1))
    canvas = np.full((band, len(doms) * w), np.nan)
    x_of = lambda n, cols: ((n - 1) * w + np.asarray(cols)) * cell_km  # km from the south end of domain 1
    crest_y, heights, roads = {}, {}, {}
    for i, n in enumerate(doms):
        src = review.sources[n]
        d = review.evaluate(n)["rows"]
        land = src > 0
        first = np.array([np.flatnonzero(land[:, c])[0] if land[:, c].any() else -1 for c in range(w)], float)
        if (first < 0).all():
            first[:] = 0
        good_c = first >= 0  # a profile with no land takes its neighbours' shoreline
        first = np.interp(np.arange(w), np.flatnonzero(good_c), first[good_c])
        pad = np.pad(first, 2, mode="edge")  # 5-profile running median: one stray land cell in the surf made a spike
        first = np.median(np.lib.stride_tricks.sliding_window_view(pad, 5), axis=1)
        r0 = np.round(first).astype(int) - SEA_CELLS  # each profile on its own shoreline
        block = np.full((band, w), np.nan)
        for c in range(w):
            rr = np.arange(r0[c], r0[c] + band)
            ok = (rr >= 0) & (rr < len(src))
            block[ok, c] = src[rr[ok], c]
        canvas[:, i * w:(i + 1) * w] = np.where(block > runner.WATER_M + 1e-9, block, np.nan)
        crest_y[n] = d - r0[:, None]  # canvas rows
        h = np.full((w, 2), np.nan)
        for k in (0, 1):
            good = np.isfinite(d[:, k])
            h[good, k] = src[d[good, k].astype(int), np.flatnonzero(good)] - berm
        heights[n] = h
        roads[n] = [np.c_[s[:, 0], s[:, 1] - np.interp(s[:, 0], np.arange(w), r0)] for s in review.roads[n].segments]

    fig = plt.figure(figsize=(17, 10.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.6, 1], width_ratios=[1, .012], left=.07, right=.94, top=.825,
                          bottom=.19, hspace=.3, wspace=.02)
    ax_g, ax_h, ax_cb = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[0, 1])
    x0, x1 = (lo - 1) * w * cell_km, hi * w * cell_km
    image = ax_g.imshow(canvas, cmap=cmap, norm=norm, aspect="auto", interpolation="nearest", origin="lower",
                        extent=(x0, x1, -SEA_CELLS * 10 - 5, LAND_CELLS * 10 - 5))
    ax_g.set_facecolor(WATER_C)
    for n in doms:
        xs = x_of(n, np.arange(w))
        for k, colour in ((1, D2_C), (0, D1_C)):
            ax_g.scatter(xs, (crest_y[n][:, k] - SEA_CELLS) * 10, s=4, color=colour, lw=0, zorder=5)  # dots
            ax_h.plot(xs, heights[n][:, k], color=colour, lw=1.1)
        for s in roads[n]:
            ax_g.plot(x_of(n, s[:, 0]), (s[:, 1] - SEA_CELLS) * 10, color=ROAD_C, lw=2.2)
    for ax in (ax_g, ax_h):
        for n in doms[1:]:
            ax.axvline((n - 1) * w * cell_km, color="0.55", lw=.5, zorder=0)
        ax.set_xlim(x0, x1)
        ax.set_xticks([(n - .5) * w * cell_km for n in doms], [str(n) for n in doms])
        ax.tick_params(labelsize=9)
    ax_g.set_ylim(-SEA_CELLS * 10, LAND_CELLS * 10)
    ax_g.set_ylabel("Distance landward of the\nshoreline (m), ocean ↓", fontsize=10)
    ax_h.axhline(0, color="0.45", lw=.9)
    from matplotlib.lines import Line2D
    ax_h.legend(handles=[Line2D([], [], color=D1_C, lw=1.3, label="Front dune crest (D1)"),
                         Line2D([], [], color=D2_C, lw=1.3, label="Back dune crest (D2)"),
                         Line2D([], [], color="0.45", lw=.9, label="Berm")],
                loc="upper right", ncol=3, fontsize=8, frameon=True, framealpha=.92, edgecolor="none",
                bbox_to_anchor=(1, 1.13), borderaxespad=0)
    ax_h.set_ylabel("Crest height above\nthe berm (m)", fontsize=10)
    ax_h.set_xlabel(f"Domain (500 m alongshore each), south → north", fontsize=10)
    ax_g.set_title(f"(a) Beach and dunes in the lidar ({args.start}), each profile aligned on its shoreline", loc="left",
                   fontsize=12, fontweight="bold", pad=50)
    ax_h.set_title("(b) Front and back dune crest heights along every profile", loc="left", fontsize=12,
                   fontweight="bold", pad=6)
    fig.colorbar(image, cax=ax_cb).set_label("Elevation (m above MHW)", fontsize=9.5)
    from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
    ax_g.add_artist(AnchoredSizeBar(ax_g.transData, 1, "1 km", "lower right", pad=.3, borderpad=.5, sep=2,
                                    size_vertical=2, color="black", frameon=True,
                                    fontproperties=dict(size=8)))
    note = draw_places(fig, ax_g, ax_h, w * cell_km, args.villages, "none")
    for item in list(ax_g.patches) + list(ax_g.lines):  # no village shading on the map: it reads as data in the gaps
        if item.get_zorder() < 0:
            item.remove()
    from matplotlib.colors import to_rgb
    from matplotlib.patches import Rectangle
    for txt in list(ax_g.texts):  # village names go on a bar above the map, not over the elevation
        if txt.get_text() in VILLAGES:
            txt.remove()
    bar_c = [1 - VILLAGE_TINT * (1 - c) for c in to_rgb(VILLAGE_ONE_C)]
    ink = [.7 * c for c in to_rgb(VILLAGE_ONE_C)]
    xt_g = ax_g.get_xaxis_transform()
    rows_used = set()
    for name, (vlo, vhi) in VILLAGES.items():
        a, b = max((vlo - 1) * w * cell_km, x0), min(vhi * w * cell_km, x1)
        if a >= b:
            continue
        rows_used.add("Villages")
        ax_g.add_patch(Rectangle((a, 1.012), b - a, .07, transform=xt_g, facecolor=bar_c, edgecolor="white", lw=1.2,
                                 clip_on=False))
        ax_g.text((a + b) / 2, 1.047, name, transform=xt_g, ha="center", va="center", fontsize=8.5,
                  fontweight="bold", color=ink, clip_on=False)
    hot_bar = [1 - .18 * (1 - c) for c in to_rgb(HOT_C)]
    for name, (hlo, hhi) in HOT_SPOTS.items():  # second label row, ends marked by thin lines, pale shading in (b)
        ea, eb = (hlo - 1) * w * cell_km, hhi * w * cell_km
        a, b = max(ea, x0), min(eb, x1)
        if a >= b:
            continue
        rows_used.add("NC-12 hot spots")
        ax_g.add_patch(Rectangle((a, 1.09), b - a, .07, transform=xt_g, facecolor=hot_bar, edgecolor="white", lw=1.2,
                                 clip_on=False))
        ax_g.text((a + b) / 2, 1.125, HOT_NAMES[name], transform=xt_g, ha="center", va="center", fontsize=8.5,
                  fontweight="bold", color=HOT_C, clip_on=False)
        for e in (ea, eb):
            if x0 < e < x1:
                for ax in (ax_g, ax_h):
                    ax.axvline(e, color=HOT_C, lw=.9, ls=(0, (3, 2)), zorder=4)
    for y, label, colour in ((1.047, "Villages", ink), (1.125, "NC-12 hot spots", HOT_C)):  # row titles
        if label not in rows_used:
            continue
        ax_g.text(-.006, y, label, transform=ax_g.transAxes, ha="right", va="center", fontsize=8.5,
                  fontweight="bold", color=colour, clip_on=False)
    for ax in (ax_g, ax_h):  # drop labels of places off this page
        for t in list(ax.texts):
            if t.get_transform() != ax.transAxes and not x0 <= t.get_position()[0] <= x1:
                t.remove()
    fig.canvas.draw()
    bb = ax_g.get_window_extent()
    exag = ((x1 - x0) * 1000 / bb.width) / ((LAND_CELLS + SEA_CELLS) * 10 / bb.height)
    k = SECTIONS.index((lo, hi)) + 1 if (lo, hi) in SECTIONS else 0
    fig.text(.06, .955, f"Section {k} of {len(SECTIONS)}: domains {lo}–{hi}", fontsize=15, fontweight="bold",
             color=ed.INK)
    picks = sum(rows[n - 1]["picks"] for n in doms)
    fig.text(.06, .928, f"{(hi - lo + 1) * w * runner.CELL_SIZE_M / 1000:g} km of coast  ·  front dune crest "
             f"hand-picked on {picks} of {len(doms) * w} profiles", fontsize=11, color="0.35")
    import textwrap
    cap = (f"Front dune crest (D1, black dots in (a), black line in (b)) and back dune crest (D2, red) after hand "
           f"review; NC-12 (magenta) where it lies in the lidar. Each profile is lined up on its own shoreline (first cell above MHW), not on its "
           f"picks, so (a) shows how far each crest lies behind the shoreline and a step at a domain boundary (grey "
           f"lines) is a real difference in the picks or the coast. (b) Height of each crest above the berm ({berm:.2f} m above MHW, grey line); gaps are profiles "
           f"with no crest. Villages: grey bar above (a), shading in (b), a solid line between adjoining villages (domains "
           + ", ".join(f"{k} {a}–{b}" for k, (a, b) in VILLAGES.items()) + f"). {note.split('. ', 1)[1] if '. ' in note else note} Vertical exaggeration in (a) {exag:.0f}×.")
    fig.text(.06, .115, textwrap.fill(cap, 225), fontsize=9, va="top", color="0.2", linespacing=1.45)
    return fig


PROFILE_COLS = range(0, 50, 5)  # every 5th profile, the same on every page
EXCL_X = "#ff26ef"  # excluded cell, as in the editor


def draw_domain_page(pdf, plt, np, ed, runner, review, row, args, berm, cmap, norm):
    """One domain: (a) aerial, (b) lidar elevation, (c) the dune crests zoomed, (d) the model domain; (e) ten
    cross-shore profiles. Distances in metres (10 m cells)."""
    n = row["n"]
    source = review.sources[n]
    result = review.evaluate(n)
    road = review.roads[n]
    d = result["rows"]  # (50, 2) D1, D2 cross-shore cells
    picks = review.picks[n]
    cells = sorted(review.cells[n])
    land = np.where(source > runner.WATER_M + 1e-9, source, np.nan)
    cols = np.arange(runner.ALONG_COLS)

    fig = plt.figure(figsize=(17, 10.5))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.75, 1, 1], left=.05, right=.985, top=.9, bottom=.115, hspace=.36)
    top = gs[0].subgridspec(1, 5, width_ratios=[1, 1, 1.5, 1, .06], wspace=.3)
    ax_air, ax_gis, ax_zoom, ax_cas, ax_cb = (fig.add_subplot(top[i]) for i in range(5))
    low, high = runner.land_limits(source)

    def dots(ax, s, edge="white"):
        ax.scatter(cols, d[:, 0], s=s, color=D1_C, edgecolors=edge, linewidths=.3, zorder=6)
        ax.scatter(cols, d[:, 1], s=s, color=D2_C, edgecolors=edge, linewidths=.3, zorder=6)

    # (a) aerial
    path = runner.BASE / "aerial" / f"aerial_domain_{n}.png"
    if path.is_file():
        image = plt.imread(path)
        ax_air.imshow(image, extent=(-.5, runner.ALONG_COLS - .5, image.shape[0] / 10 - .5, -.5),
                      interpolation="bilinear", aspect="auto")
        dots(ax_air, 6)
        ax_air.set_ylim(high, low)
    else:
        ax_air.text(.5, .5, "no aerial photograph", ha="center", transform=ax_air.transAxes, color="0.5")
    panel(ax_air, "a", f"Aerial photograph ({args.start})")

    # (b) lidar elevation, whole domain
    ax_gis.imshow(source, cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")
    for seg in road.segments:
        ax_gis.plot(seg[:, 0], seg[:, 1], color=ROAD_C, lw=1.8)
    ax_gis.set_ylim(high, low)
    panel(ax_gis, "b", "Lidar elevation")

    # (c) dune crests, zoomed, with the profile lines
    z_lo = max(-.5, np.nanmin(d) - 6)
    z_hi = min(len(source) - .5, np.nanmax(d) + 25)
    ax_zoom.imshow(source, cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")
    for c in PROFILE_COLS:
        ax_zoom.axvline(c, color="0.35", lw=.6, alpha=.8)
    for seg in road.segments:
        ax_zoom.plot(seg[:, 0], seg[:, 1], color=ROAD_C, lw=1.8)
    dots(ax_zoom, 12, edge="none")
    if cells:
        r_, c_ = np.asarray(cells).T
        ax_zoom.scatter(c_, r_, marker="x", s=40, color=EXCL_X, linewidths=1.5, zorder=8)
    ax_zoom.set_ylim(z_hi, z_lo)
    panel(ax_zoom, "c", "Front (D1) and back (D2) dune crests")

    # (d) model domain
    image = runner.draw_cascade(ax_cas, result, road, cmap, norm, berm_elevation=review.settings["BERM_ELEV_NAVD_M"])
    ax_cas.set(title="", xlabel="", ylabel="")
    for line in list(ax_cas.lines):  # the runner draws the lidar road there; the model's road is straight
        line.remove()
    sb = args.setbacks.get(n)
    if sb is not None:
        a, b = model_road_rows(sb, runner.CELL_SIZE_M)
        ax_cas.axhspan(a - .5, b + .5, color=ROAD_C, alpha=.75, lw=0)
        ax_cas.text(runner.ALONG_COLS - 1, a - 1, f"NC-12, {sb:.0f} m behind the dunes", ha="right", va="bottom",
                    fontsize=8, color=ROAD_C, fontweight="bold")
    panel(ax_cas, "d", "Model domain (CASCADE)")
    fig.colorbar(image, cax=ax_cb).set_label("Elevation (m above MHW)", fontsize=10)
    for ax in (ax_air, ax_gis, ax_zoom, ax_cas):
        ax.tick_params(labelsize=8.5)
        ax.set_xlim(-.5, runner.ALONG_COLS - .5)
        metres(ax)
        ax.set_xlabel("Alongshore distance (m)", fontsize=9, labelpad=1)
    for ax in (ax_air, ax_gis, ax_zoom):
        scale_bar(ax, 10, "100 m")
    ax_air.set_ylabel("Cross-shore distance (m), ocean ↑", fontsize=9.5)

    # (e) ten profiles, shared y so heights compare across the page
    bottom = gs[1:].subgridspec(2, 5, hspace=.45, wspace=.18)
    reach = np.nanmax(d) if np.isfinite(d).any() else high
    y_top = max(berm + 2, np.nanmax(land[:int(reach) + 16]) + .5) if np.isfinite(land).any() else berm + 2
    for i, c in enumerate(PROFILE_COLS):
        ax = fig.add_subplot(bottom[i // 5, i % 5])
        z = land[:, c]
        wet = np.flatnonzero(source[:, c] > 0)
        x0 = (wet[0] if wet.size else 0) - 2
        x1 = (d[c, 0] if np.isfinite(d[c, 0]) else x0 + 5) + 15
        x = np.arange(len(z))
        ax.plot(x, z, color="#2171b5", lw=1, marker="o", ms=3.2, zorder=3)
        ax.axhline(berm, color="0.45", lw=.9)
        for k, colour in ((0, D1_C), (1, D2_C)):
            if np.isfinite(d[c, k]):
                r = int(d[c, k])
                ax.plot(r, source[r, c], "o", ms=5.5, color=colour, zorder=5)
        if c in picks:
            ax.plot(picks[c], source[picks[c], c], "o", ms=10, mfc="none", mec=D1_C, mew=1, zorder=6)
        bad = [r for r, cc in cells if cc == c]
        if bad:
            ax.scatter(bad, source[bad, c], marker="x", s=36, color=EXCL_X, linewidths=1.5, zorder=6)
        ax.set_xlim(x0, x1)
        ax.set_ylim(-1, y_top)
        ax.xaxis.set_major_locator(plt.MaxNLocator(5, integer=True))
        metres(ax, "x")
        ax.tick_params(labelsize=8.5)
        tail = ", hand-picked" if c in picks else (", no front crest" if not np.isfinite(d[c, 0]) else "")
        ax.set_title(f"Profile at {c * 10} m{tail}", fontsize=9.5, pad=3)
        if i == 0:
            ax.text(0, 1.2, "(e) Cross-shore profiles", transform=ax.transAxes, fontsize=10.5, fontweight="bold")
        if i % 5 == 0:
            ax.set_ylabel("Elevation\n(m above MHW)", fontsize=9)
    fig.text(.5, .075, "Cross-shore distance (m), ocean → land", ha="center", fontsize=10)

    # title and the domain's review record
    fig.suptitle(f"Domain {n}", fontsize=15, fontweight="bold", y=.975, x=.05, ha="left", color=ed.INK)
    status = "Reviewed" if row["reviewed"] else "Not reviewed"
    bits = [status, f"front dune crest hand-picked on {row['picks']} of {runner.ALONG_COLS} profiles",
            f"{row['cells']} excluded cell{'s' * (row['cells'] != 1)}"]
    if row["tags"]:
        bits.append("reason: " + ", ".join(row["tags"]).lower())
    if row["note"]:  # beside the title: a long note does not fit the footer line
        import textwrap
        fig.text(.13, .978, "\n".join(textwrap.wrap("Note: " + row["note"], 190)), fontsize=9.5, color="0.25",
                 va="top", style="italic", linespacing=1.35)
    fig.text(.05, .036, "   ·   ".join(bits), fontsize=9.5, color=ed.INK)
    fig.text(.985, .054, f"Black dot: front dune crest (D1); red dot: back dune crest (D2); ring: hand-picked D1; "
             f"×: excluded cell; grey line: berm, {review.settings['BERM_ELEV_NAVD_M']:g} m NAVD88 "
             f"({berm:.2f} m above MHW); magenta line: NC-12", fontsize=8.5, color="0.35", ha="right")
    if getattr(args, "domain_ocean", "top") == "bottom":  # ocean at the bottom, as on page 1 and the sections
        for ax in (ax_air, ax_gis, ax_zoom, ax_cas):
            ax.invert_yaxis()
        ax_air.set_ylabel("Cross-shore distance (m), ocean ↓", fontsize=9.5)
        for txt in ax_cas.texts:
            if txt.get_text().startswith("NC-12,"):
                txt.set_va("top")
    return fig


def draw_table_pages(plt, ed, rows):
    """Table S1, journal style: horizontal rules only (top, under the header, bottom), no shading, numbers
    right-aligned. Lists every domain with an edit, a reason, a note, a flag still showing, or no review yet."""
    listed = [r for r in rows if r["picks"] or r["cells"] or r["tags"] or r["note"] or r["flags"]
              or r["missing"] or not r["reviewed"]]
    cols = ["Domain", "Reviewed", "Hand-picked\nprofiles", "Excluded\ncells", "Profiles still flagged", "Reason",
            "Note"]
    widths = [.05, .06, .07, .06, .2, .16, .4]
    right = {0, 2, 3}
    import textwrap
    wrap = lambda s: textwrap.wrap(s, 88) or ["–"]  # long notes wrap inside their row
    pages, page, used = [], [], 0
    for r in listed:  # page breaks by lines, not rows
        n = len(wrap(r["note"]))
        if page and used + n > 30:
            pages.append(page)
            page, used = [], 0
        page.append(r)
        used += n
    pages.append(page)
    figs = []
    for k, chunk in enumerate(pages):
        fig, ax = plt.subplots(figsize=(17, 10.5))
        fig.subplots_adjust(left=.05, right=.95, top=.86, bottom=.08)
        ax.axis("off")
        body = [[str(r["n"]), "yes" if r["reviewed"] else "no", str(r["picks"] or "–"), str(r["cells"] or "–"),
                 ed.ranges(r["flags"])[:60] or "–", ", ".join(r["tags"]).lower() or "–", "\n".join(wrap(r["note"]))]
                for r in chunk] or [["–"] * 6 + ["nothing to list"]]
        table = ax.table(cellText=body, colLabels=cols, loc="upper center", colWidths=widths)
        table.auto_set_font_size(False)
        table.set_fontsize(9)
        table.scale(1, 1.55)
        last = len(body)
        for (i, j), cell in table.get_celld().items():
            cell.set_facecolor("white")
            cell.set_linewidth(.8)
            cell.visible_edges = "TB" if i == 0 else ("B" if i == last else "")
            cell.get_text().set_ha("right" if j in right else "left")
            cell._loc = "right" if j in right else "left"
            if i == 0:
                cell.get_text().set(fontweight="bold")
                cell.set_height(cell.get_height() * 1.5)
            else:
                cell.set_height(cell.get_height() * (body[i - 1][6].count("\n") * .62 + 1))
        more = "" if k == 0 else " (continued)"
        fig.text(.05, .92, f"Table S1{more}.", fontsize=12, fontweight="bold")
        if k == 0:
            fig.text(.115, .92, f"Domains with a hand edit, a recorded reason or note, a profile still flagged by "
                     f"the editor, or no review yet ({len(listed)} of {len(rows)}). Flagged profiles are listed by "
                     f"number (0–49, 10 m apart); – = none.", fontsize=11, color="0.2")
        figs.append(fig)
    return figs


# Sources for the methods page, by start, as recorded on D: (checked 2026-12-03): gis_sources/DATA_CITATIONS.md,
# gis_sources/elevation/README.md, gis_sources/aerial_imagery/1996/README.md, hatteras_init/0-elevation/
# 2009-2014-1996/README.md, 4-mgmt-forcings/road_offset/raw_offset/1978/PROVENANCE.md, 4-mgmt-forcings/ncdot_hotspots/
# README.md. A start not listed keeps [bracket] placeholders.
DATA_TEXT = {
    "1996": (
        "Elevation: a mosaic built for the 1996 model start (product 2009-2014-1996). The beach and foredune are the "
        "1996 Fall East Coast NOAA/NASA Airborne LiDAR Assessment of Coastal Erosion (ALACE) survey, flown 9-16 October "
        "1996 (NOAA Office for Coastal Management, Digital Coast, InPort item 48147, published 2000), corrected by "
        "-0.24 m for an offset measured on NC-12 pavement against the 2009 survey; ALACE covered the beach to the "
        "landward base of the dunes, so the island behind is the 2009 USACE NCMP Topobathy Lidar DEM: North Carolina "
        "(flown 16-24 August 2009; InPort item 67632), with gaps filled from the 2014 NOAA Post-Sandy Topobathymetric "
        "Lidar DEMs: South Carolina to New York (InPort item 48367, published 2015). Gridded to 10 m cells in m NAVD88. "
        "Aerial photographs: 1996-10-14 greyscale frames of the USACE Field Research Facility (Duck, NC), 1:12,000, "
        "georeferenced by the USGS: Henderson, R.E., in prep., Georeferenced Aerial Imagery of Hatteras Island from "
        "Oregon Inlet to Cape Hatteras, North Carolina - fourteen datasets from 1978 to 2002, U.S. Geological Survey "
        "data release, https://doi.org/10.5066/P1CXBCDW. NC-12: the alignment digitised for this study from 1978 "
        "aerial imagery (the line used for the 1984 and 1996 periods), rasterised onto each domain. NC-12 hot spots: "
        "Midgett (NCDOT Division 1), 2021, NC 12 Hot Spots, North Carolina Department of Transportation, June 2021; "
        "and NCDOT, 2015, R-4070B Buxton to Avon feasibility study, December 2015; ranges georeferenced onto the "
        "domains for this study."),
}
REVIEW_DONE = {("1996", "pass 2"): "2 December 2026 (export 20261202_001154_pass2) and updated on 3 December 2026 "
                                   "for domains 35, 49, 50, 63-66 and 81 (export 20261203_172054_pass2_update)"}
COLLEAGUE = "a method developed in the Coastal Environmental Change Lab"  # generic lab credit (Hannah, 2026-12-03)


def draw_methods_page(plt, review, rows, args, berm, runner, offset_name):
    """The last page: how the crests were picked and reviewed, and where the data came from. Text in [brackets] is
    for Hannah to fill in; nothing there was guessed."""
    import textwrap
    n_dom, w = len(rows), runner.ALONG_COLS
    berm_navd = review.settings["BERM_ELEV_NAVD_M"]
    n_picks = sum(r["picks"] for r in rows)
    n_cells = sum(r["cells"] for r in rows)
    n_edit = sum(1 for r in rows if r["picks"] or r["cells"])
    tags = {}
    for r in rows:
        for t_ in r["tags"]:
            tags[t_] = tags.get(t_, 0) + 1
    paragraphs = [
        ("Dune crests",
         f"Hatteras Island from Buxton to Rodanthe is divided into {n_dom} domains, each 500 m alongshore, with "
         f"{w} shore-normal profiles per domain at 10 m spacing and 10 m cells cross-shore. On each profile the front "
         f"dune crest (D1) is the first cell, read from the ocean landward, whose elevation is above the berm, "
         f"{berm_navd:g} m NAVD88 ({berm:.2f} m above mean high water, MHW = NAVD88 − {runner.MHW_M:g} m). The back "
         f"dune crest (D2) is the next cell landward. The model takes D1 and D2 as its two dune rows; the island "
         f"interior begins behind D2. The rule, with hand quality control for spikes and stray high cells, follows {COLLEAGUE}."),
        ("Hand review",
         f"Every domain was then reviewed by hand in an interactive editor showing the aerial photograph, the lidar "
         f"elevation and each profile. Where the rule caught a spike, a structure, a data gap or a low ridge in front "
         f"of the dune, D1 was re-picked by hand, and single erroneous cells were excluded. This is the second review "
         f"pass{f' ({args.label})' if args.label else ''}, completed {REVIEW_DONE.get((str(args.start), args.label), '[date]')}. In total {sum(r['reviewed'] for r in rows)} "
         f"of {n_dom} domains were reviewed, {n_edit} were edited, D1 was hand-picked on {n_picks:,} of "
         f"{n_dom * w:,} profiles ({100 * n_picks / (n_dom * w):.0f}%), and {n_cells} cells were excluded."
         + ((" Reasons recorded: " + ", ".join(f"{k.lower()} ({v} domain{'s' * (v != 1)})" for k, v in tags.items()) + ".")
            if tags else "")),
        ("Model domains and NC-12",
         f"Each model domain holds the two dune rows followed by the interior, in 10 m cells. NC-12 is represented in "
         f"the model as a straight {ROAD_WIDTH_M:g} m band in each domain at a fixed setback behind the dune rows, "
         f"the median distance from the interior boundary to the road over that domain's profiles (version "
         f"{args.version}). Domains {', '.join(str(g) for g in sorted(set(range(1, n_dom + 1)) - set(args.setbacks)))} "
         f"have no road in the model."),
        ("Island and section pages",
         f"On page 1 each domain is aligned on its median front dune crest and shifted cross-shore by its BRIE "
         f"dune-line offset ({offset_name}), so the island follows its true bend; domains are shifted, not rotated. "
         f"The five section pages that follow cover the island in 9 km stretches (domains 1–18, 19–36, 37–54, 55–72, "
         f"73–90); there each profile is aligned on its own shoreline, the first cell above MHW, so the crests' "
         f"distance behind the shoreline can be compared across domain boundaries. "
         f"Villages (shaded) are the domain ranges used in the model runs: "
         + ", ".join(f"{k} {a}–{b}" for k, (a, b) in VILLAGES.items()) +
         f". NC-12 hot spots (dashed boxes) are NCDOT's (2021), georeferenced onto the domains (see Data): "
         + ", ".join(f"{k} {a}–{b}" for k, (a, b) in HOT_SPOTS.items()) + "."),
        ("Data",
         DATA_TEXT.get(str(args.start), f"Elevation: [{args.start} lidar survey, provider, citation]. Aerial "
                       f"photographs: [source, citation]. NC-12: [source, year]. NC-12 hot spots: [NCDOT citation].")
         + f" Elevations are relative to MHW unless stated; the colour scale is shared by every map and runs from "
         f"{review.color_limits[0]:.1f} to {review.color_limits[1]:.1f} m above MHW, the range over all {n_dom} "
         f"domains."),
    ]
    fig = plt.figure(figsize=(17, 10.5))
    fig.text(.07, .93, "Methods and data sources", fontsize=16, fontweight="bold")
    y = .87
    for head, body in paragraphs:
        fig.text(.07, y, head, fontsize=12, fontweight="bold")
        lines = textwrap.wrap(body, 185)
        fig.text(.07, y - .022, "\n".join(lines), fontsize=10.5, va="top", linespacing=1.45)
        y -= .055 + .0215 * len(lines)
    fig.text(.07, .04, f"Prepared by Hannah A. Henry, Coastal Environmental Change Lab, University of North "
             f"Carolina at Chapel Hill. Drawn {datetime.now():%d %B %Y}.",
             fontsize=9.5, color="0.35")
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--start", type=int, choices=(1996, 2009), default=1996)
    ap.add_argument("--label", default="", help='shown in the title, e.g. "pass 2"')
    ap.add_argument("--summary-only", action="store_true", help="just page 1 (quick look)")
    ap.add_argument("--domains", type=int, nargs="+", help="only these domain pages (the summary is always whole)")
    ap.add_argument("--layout", choices=("simple", "editor"), default="simple",
                    help="domain pages: simple (maps + 10 profiles, default) or editor (the editor's Save figure)")
    ap.add_argument("--island", choices=("follow", "straight"), default="follow",
                    help="page 1 island map: follow (BRIE offsets, the island's bend) or straight (no offset)")
    ap.add_argument("--version", help="the dune-topo version whose road_setback.csv shows NC-12 in the model "
                    "(default fab_<start>_pass2)")
    ap.add_argument("--domain-ocean", choices=("top", "bottom"), default="bottom",  # Hannah, 2026-12-03
                    help="domain pages: ocean at the top (the lab figure) or at the bottom (as page 1 and the sections)")
    ap.add_argument("--no-sections", action="store_true", help="leave out the five 9 km section pages")
    ap.add_argument("--villages", choices=("bar", "shade", "shade1", "single"), default="shade1",
                    help="island page villages: coloured bar under each map, coloured shading behind, one-colour "
                         "shading with lines between adjoining villages (default, 2026-12-03), or one-colour bar")
    ap.add_argument("--hotspots", choices=("hatch", "box", "marker"), default="box",
                    help="island page NCDOT hot spots: hatched row above, dashed boxes, or numbered markers")
    ap.add_argument("--tint", type=float, help="village shading strength 0-1 (default 0.30)")
    ap.add_argument("--water", help="water colour on the island page (default white)")
    ap.add_argument("--out", type=Path, help="write here instead of the review's review_pdf/ folder")
    args = ap.parse_args()
    os.environ["HAT_FAB_START"] = f"{args.start}-start"  # read by run_first_above_berm.py on import

    import numpy as np
    from matplotlib.backends.backend_pdf import PdfPages
    import interactive_first_above_berm as ed

    runner, plt = ed.runner, ed.runner.plt
    for key in [k for k in plt.rcParams if k.startswith("keymap.")]:
        plt.rcParams[key] = []
    ed.figure_style()
    review = ed.Review(ed.DEFAULT_RUN, ed.berm_review_marks(ed.DEFAULT_RUN),
                       berm_elevation=ed.DEFAULT_BERM_ELEV_NAVD_M, road_geometry=ed.DEFAULT_ROAD,
                       selection_rule="first_above_berm", data_year=args.start)
    progress = review.progress()
    n_dom = ed.N_DOMAINS
    berm_navd = review.settings["BERM_ELEV_NAVD_M"]
    berm = berm_navd - runner.MHW_M
    blue = ed.START_BLUE.get(args.start, ed.INK)

    # per-domain numbers
    rows = []
    for n in range(1, n_dom + 1):
        result = review.evaluate(n)
        src = review.sources[n]
        h = np.array([[src[int(r), c] - berm if np.isfinite(r) else np.nan for r in result["rows"][c]]
                      for c in range(runner.ALONG_COLS)])
        entry = progress.get(str(n), {})
        missing = np.flatnonzero(np.any(result["dunes"] <= runner.WATER_M, axis=1))
        auto = review.auto_rows(n)  # the rule alone, before hand edits
        h_auto = np.array([src[int(r), c] - berm if np.isfinite(r) else np.nan for c, r in enumerate(auto)])
        shift = (result["rows"][:, 0] - auto) * runner.CELL_SIZE_M  # m, + = landward of the rule's D1
        rows.append(dict(n=n, h=h, h_auto=h_auto, shift=shift, picks=len(review.picks[n]), cells=len(review.cells[n]),
                         flags=sorted(review.flags(n, result)), missing=missing.tolist(),
                         reviewed=bool(entry.get("reviewed")), tags=entry.get("tags", []),
                         note=entry.get("note", "")))
    gis = np.arange(1, n_dom + 1)
    title_tail = f" — {args.label}" if args.label else ""
    args.version = args.version or f"fab_{args.start}_pass2"
    # A whole PDF goes in the version's own folder, beside the dunes it shows (fab_manual for 1996; Hannah,
    # 2026-12-04); a partial one (--domains, --summary-only) or a start with no such version goes to review_pdf/
    from site_layer.hat_topo_version import version_dir
    name = f"first_above_berm_review_{args.start}_{datetime.now():%Y%m%d_%H%M}.pdf"
    vdir = version_dir(f"{args.start}-start", args.version)
    whole = not (args.domains or args.summary_only)
    out = args.out or (vdir / name if whole and vdir.is_dir() else review.marks_path.parent / "review_pdf" / name)
    global VILLAGE_TINT, WATER_C
    VILLAGE_TINT = VILLAGE_TINT if args.tint is None else args.tint
    WATER_C = args.water or WATER_C
    args.setbacks, setback_path = model_road_setbacks(args.start, args.version)
    print(f"model road from {setback_path} ({len(args.setbacks)} domains)")
    out.parent.mkdir(exist_ok=True)
    cmap, norm = runner.map_colors(limits=review.color_limits)  # the editor's colours (Hannah kept them, 2026-12-03)
    _, offset_path = brie_offsets_m(args.start)
    wanted = args.domains or list(range(1, n_dom + 1))
    doc_title = DOC_TITLE.format(start=args.start)

    with PdfPages(out) as pdf:
        meta = pdf.infodict()
        meta.update(Title=doc_title, Author="Hannah A. Henry", Subject="Hand review of first-above-berm dune crests, "
                    "Hatteras Island model domains", Keywords="Hatteras Island; dunes; CASCADE; Barrier3D; lidar",
                    CreationDate=datetime.now())
        # 1. island, 2. one page per domain, 3. Table S1, 4. methods (Hannah, 2026-12-03)
        figs = [lambda: draw_island_page(pdf, plt, np, ed, runner, review, rows, args, berm, cmap, norm,
                                         follow=args.island == "follow")]
        if not args.summary_only:
            if not args.no_sections:  # the five 9 km sections, after the island (Hannah, 2026-12-03)
                figs += [lambda s=s: draw_section_page(plt, np, ed, runner, review, rows, args, berm, cmap, norm, *s)
                         for s in SECTIONS]
            if args.layout == "simple":
                figs += [lambda n=n: draw_domain_page(pdf, plt, np, ed, runner, review, rows[n - 1], args, berm,
                                                      cmap, norm) for n in wanted]
            else:
                editor = ed.Editor(review, wanted[0], clean=True)
                editor.figure.set_size_inches(17, 9.5)

                def editor_page(n):
                    editor.number, editor.selected_profile = n, 25
                    editor.focus_problem()
                    editor.redraw()
                    return editor.figure
                figs += [lambda n=n: editor_page(n) for n in wanted]
            tables = draw_table_pages(plt, ed, rows)
            figs += [lambda f=f: f for f in tables]
            figs += [lambda: draw_methods_page(plt, review, rows, args, berm, runner, offset_path.name)]
        total = len(figs)
        for page, make in enumerate(figs, 1):
            fig = make()
            footer = [fig.text(.05, .012, f"{doc_title}  ·  {datetime.now():%d %B %Y}", fontsize=8, color="0.45"),
                      fig.text(.985, .012, f"{page} / {total}", fontsize=8, color="0.45", ha="right")]
            pdf.savefig(fig)
            if args.layout == "editor" and 1 < page <= 1 + len(wanted):
                for item in footer:  # the editor's figure is reused page to page
                    item.remove()
            else:
                plt.close(fig)
            print(f"{page}", end=" ", flush=True)
    print(f"\nwrote {out}")

if __name__ == "__main__":
    main()
