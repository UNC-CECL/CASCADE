"""
The first-above-berm review as one PDF to go through with a peer: a summary, a table, then one page per domain.
Step 3 of 4 (order in README.md): after the review in the editor, before --export.

    python 3_review_pdf.py                          # all domains
    python 3_review_pdf.py --label "pass 2"         # shown in the title
    python 3_review_pdf.py --domains 3 7 12         # just these domain pages (the summary is always whole)
    python 3_review_pdf.py --summary-only           # just page 1 (quick look)

Page 1 (Figure 1, journal style): (a) D1 and D2 crest height above the berm along the island (median and IQR of
each domain's profiles, NAVD88 on the right) with D1 by the rule alone, HOT_SPOTS from 1_site_config.py shaded;
(b) how far the review moved D1 from the rule's cell; (c) share of profiles hand-picked and cells excluded;
(d) reasons and review status; a stats table and a caption. Then a table of every domain with an edit, a reason,
a note, a flag left or no review yet. Then each domain as the editor draws it without its controls (the editor's
Save figure), with the note, the flags and the hand picks in the footer.

Reads the live review (exclusions.json, review_progress.json); changes nothing. Writes
<review>/outlier_review/first_above_berm/review_pdf/first_above_berm_review_<year>_<time>.pdf.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-02
"""
from __future__ import annotations

import argparse
import importlib
import sys
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

cfg = importlib.import_module("1_site_config")  # the file name starts with its step number

HOT_SPOTS = dict(cfg.HOT_SPOTS)  # {"name": (first domain, last domain)}, shaded on page 1
HOT_C = "#fff3c4"  # pale yellow
D1_C, D2_C, AUTO_C = "#d7301f", "#7a0177", "0.45"  # red, purple, grey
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
                         Patch(color=D1_C, alpha=.13, label=f"interquartile range of {n_prof} profiles"),
                         *([Patch(color=HOT_C, label="hot spot")] if HOT_SPOTS else [])],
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
    ax_s.legend(handles=[Line2D([], [], marker="o", ls="", color=blue, ms=4, label=f"median of {n_prof} profiles"),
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
    ax_r.set_xticks(list(range(1, n_dom + 1)) if n_dom <= 20 else [1, *range(10, n_dom + 1, 10)])
    ax_r.set_xlabel(f"Domain; {n_prof * runner.CELL_SIZE_M:g} m alongshore each", fontsize=10)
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
    fig.text(.055, .965, f"Hand-reviewed dune crests for the {args.start} model start, {cfg.SITE}{label}",
             fontsize=16, fontweight="bold", color=ed.INK)
    fig.text(.055, .937, f"First cell above the berm ({berm_navd:g} m NAVD88, {berm:.2f} m MHW) on each "
             f"shore-normal profile, checked by hand  ·  domains 1–{n_dom}, {n_prof} profiles each, "
             f"{runner.CELL_SIZE_M:g} m spacing",
             fontsize=11, color="0.35")
    caption = (
        f"Figure 1. Summary of the {args.start} first-above-berm dune review{label}. D1 is the first cell above the "
        f"berm on each profile, read from ocean to land; D2 is the next landward cell. Each domain was then "
        f"reviewed by hand: D1 was re-picked where the rule caught a spike, a pier or structure, a data gap or a "
        f"low ridge in front "
        f"of the dune, and single bad cells were excluded. "
        f"(a) Median crest height of the {n_prof} profiles in each domain, with the interquartile range, and D1 "
        f"by the rule alone for comparison. (b) Cross-shore distance from the rule's D1 to the reviewed D1 "
        f"({runner.CELL_SIZE_M:g} m cells). "
        f"(c) Share of profiles with a hand-picked D1, and cells excluded. (d) Reason recorded in the editor, "
        f"and domains marked reviewed. "
        + (("Shading: hot spots (" + ", ".join(f"{k} {a}–{b}" for k, (a, b) in HOT_SPOTS.items()) + "). ")
           if HOT_SPOTS else "") +
        f"Elevation: {args.start} lidar DEM profiles; MHW = NAVD88 − {runner.MHW_M:g} m. "
        f"Source: {review.marks_path.name}, {review.progress_path.name}; drawn {datetime.now():%d %B %Y}.")
    import textwrap
    fig.text(.055, .095, textwrap.fill(caption, 245), fontsize=9, va="top", color="0.2", linespacing=1.45)
    pdf.savefig(fig)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--label", default="", help='shown in the title, e.g. "pass 2"')
    ap.add_argument("--summary-only", action="store_true", help="just page 1 (quick look)")
    ap.add_argument("--domains", type=int, nargs="+", help="only these domain pages (the summary is always whole)")
    args = ap.parse_args()
    args.start = cfg.DATA_YEAR

    import numpy as np
    from matplotlib.backends.backend_pdf import PdfPages
    ed = importlib.import_module("2_interactive_first_above_berm")

    runner, plt = ed.runner, ed.runner.plt
    for key in [k for k in plt.rcParams if k.startswith("keymap.")]:
        plt.rcParams[key] = []
    ed.figure_style()
    review = ed.Review()
    progress = review.progress()
    n_dom = ed.N_DOMAINS
    berm_navd = review.settings["BERM_ELEV_NAVD_M"]
    berm = berm_navd - runner.MHW_M
    blue = ed.TITLE_COLOR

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
    out = (review.marks_path.parent / "review_pdf"
           / f"first_above_berm_review_{args.start}_{datetime.now():%Y%m%d_%H%M}.pdf")
    out.parent.mkdir(exist_ok=True)

    with PdfPages(out) as pdf:
        # 1. summary
        draw_summary(pdf, plt, np, ed, runner, review, rows, args, berm_navd, berm, blue)
        if args.summary_only:
            print(f"wrote {out}")
            return

        # 2. the table: anything to talk about
        listed = [r for r in rows if r["picks"] or r["cells"] or r["tags"] or r["note"] or r["flags"]
                  or r["missing"] or not r["reviewed"]]
        per_page = 28
        for page in range(0, max(len(listed), 1), per_page):
            fig, ax = plt.subplots(figsize=(17, 9.5))
            ax.axis("off")
            cols = ["Domain", "Reviewed", "Hand picks", "Excluded", "Flags still showing (profiles)", "Reason", "Note"]
            body = [[str(r["n"]), "yes" if r["reviewed"] else "no", str(r["picks"] or ""), str(r["cells"] or ""),
                     ed.ranges(r["flags"])[:60], ", ".join(r["tags"]), r["note"][:90]]
                    for r in listed[page:page + per_page]] or [["", "", "", "", "", "", "nothing to list"]]
            table = ax.table(cellText=body, colLabels=cols, loc="upper center", cellLoc="left",
                             colWidths=[.04, .06, .06, .06, .22, .17, .39])
            table.auto_set_font_size(False)
            table.set_fontsize(8.5)
            table.scale(1, 1.45)
            for (i, j), cell in table.get_celld().items():
                cell.set_edgecolor("0.85")
                if i == 0:
                    cell.set_facecolor(blue)
                    cell.get_text().set(color="white", fontweight="bold")
                elif i % 2 == 0:
                    cell.set_facecolor("#f3f3f3")
            ax.set_title(f"Domains to talk about ({len(listed)}): an edit, a reason, a note, a flag still showing "
                         f"or not reviewed yet{'' if page == 0 else ' (continued)'}", loc="left", fontsize=12,
                         fontweight="bold", color=blue)
            pdf.savefig(fig)
            plt.close(fig)

        # 3. one page per domain, as the editor's Save figure draws it
        wanted = args.domains or list(range(1, n_dom + 1))
        editor = ed.Editor(review, wanted[0], clean=True)
        editor.figure.set_size_inches(17, 9.5)
        for n in wanted:
            editor.number, editor.selected_profile = n, 25
            editor.focus_problem()
            editor.redraw()
            pdf.savefig(editor.figure)
            print(f"domain {n}", end=" ", flush=True)
        plt.close(editor.figure)
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
