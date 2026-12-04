"""
The starting dunes the model gets two ways, the original (v3) against the first-above-berm version, for an advisor.

    python HAT_first_above_berm_v3_vs_pass2_island.py                       # 1996, fab_1996_pass2
    python HAT_first_above_berm_v3_vs_pass2_island.py --version fab_1996_pass1

Pages 1-5, one per 9 km section (the review PDF's SECTIONS): (a) v3 and (b) the version as the model grids, a band
from 80 m seaward to 520 m landward of the version's front dune row, NC-12 a straight 20 m band at each start's own road setback
(the dots and the height strip (c) dropped, Hannah 2026-12-03). The
two starts are lined up on each domain's LANDWARD end (the island ends in the same place in both; checked
2026-12-03, interiors match there to ~0.1 m in the same alongshore orientation), so a crest picked further seaward
or landward shows as a step between (a) and (b). Page 6, the whole island, both panels in the style of panel (b) of
the review PDF's island page (HAT_first_above_berm_review_pdf.py, draw_island_page): BRIE offsets, ocean at the
bottom, villages and NCDOT hot spots. Read from the starts the runs load (2-dune-topo/v3 and variants/<version>),
not from the review. Writes starting_dunes_v3_vs_<version>_<start>.pdf (+ the island page as _island.png) to
<workspace>/output/raw_runs/experiments/2026-12-02-dunes-first-above-berm-start/figures/
1-starting-dunes/.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-03
"""
from __future__ import annotations

import argparse
import os
import sys
import textwrap
from pathlib import Path

HERE = Path(__file__).resolve().parent
_HAT = next(p for p in HERE.parents if (p / "site_layer").is_dir())
sys.path.insert(0, str(_HAT))
sys.path.insert(0, str(HERE))
from hatteras_paths import WORKSPACE  # noqa: E402
from site_layer.hat_topo_version import version_dir, dune_topo_root, dune_topo_variant_dir, road_setback_file  # noqa: E402

DAM = 10.0
GAIN_C, LOSS_C = "0.25", "#2166ac"  # hatching: land the new start adds (dark grey), leaves out (blue)
SEA_CELLS, LAND_CELLS = 8, 52  # section band (52: NC-12 at GIS 66-67 is ~440 m back), cells seaward / landward of the version's front dune row


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--start", type=int, choices=(1996, 2009), default=1996)
    ap.add_argument("--version", help="the first-above-berm version (default fab_<start>_pass2)")
    ap.add_argument("--label", default="hand reviewed twice (pass 2)", help="how the lower panel names the version")
    args = ap.parse_args()
    args.version = args.version or f"fab_{args.start}_pass2"
    os.environ["HAT_FAB_START"] = f"{args.start}-start"

    import numpy as np
    import HAT_first_above_berm_review_pdf as rp  # its island-page helpers and styling
    import interactive_first_above_berm as ed

    runner, plt = ed.runner, ed.runner.plt
    ed.figure_style()
    review = ed.Review(ed.DEFAULT_RUN, ed.berm_review_marks(ed.DEFAULT_RUN),
                       berm_elevation=ed.DEFAULT_BERM_ELEV_NAVD_M, road_geometry=ed.DEFAULT_ROAD,
                       selection_rule="first_above_berm", data_year=args.start)
    cmap, norm = runner.map_colors(limits=review.color_limits)  # the review PDF's colours
    berm_navd = review.settings["BERM_ELEV_NAVD_M"]
    berm = berm_navd - runner.MHW_M
    product = f"{args.start}-start"
    v3_dir, new_dir = version_dir(product, "v3"), dune_topo_variant_dir(product, args.version)
    s3 = np.loadtxt(road_setback_file(args.start), delimiter=",")
    sn = np.loadtxt(new_dir / "road_setback.csv", delimiter=",")
    road3, roadn = dict(zip(s3[0].astype(int), s3[1])), dict(zip(sn[0].astype(int), sn[1]))

    n_dom, w, cell = ed.N_DOMAINS, runner.ALONG_COLS, runner.CELL_SIZE_M
    cell_km = cell / 1000
    offsets, _ = rp.brie_offsets_m(args.start)
    off_cells = np.round(offsets / cell).astype(int)

    def grid(d, back_name):
        front = np.load(d / "dunes" / f"domain_{g}_dune.npy")
        back = np.load(d / back_name / f"domain_{g}_dune_back.npy") if back_name else front  # v3: one file, both rows
        topo = np.load(d / "topography" / f"domain_{g}_topography.npy")
        return np.vstack([np.vstack([front, back]) * DAM + berm, topo * DAM]), front * DAM

    parts3, partsn, heights, doms = [], [], [], {}
    for g in range(1, n_dom + 1):
        a3, f3 = grid(v3_dir, None)
        an, fn = grid(new_dir, "dunes_back")
        bn = np.load(new_dir / "dunes_back" / f"domain_{g}_dune_back.npy") * DAM
        doms[g] = dict(a3=a3, an=an, f3=f3, fn=fn, bn=bn, s3=len(an) - len(a3), r3=road3.get(g), rn=roadn.get(g))
        y_n = off_cells[g - 1]                 # as panel (b): the version's dune rows at the BRIE offset
        y_3 = y_n + len(an) - len(a3)          # v3 on the same landward end
        band = lambda sb: [] if sb is None else [np.array([[-.5, (a + b) / 2], [w - .5, (a + b) / 2]])
                                                 for a, b in [rp.model_road_rows(sb, cell)]]
        parts3.append((g, a3, y_3, band(road3.get(g))))
        partsn.append((g, an, y_n, band(roadn.get(g))))
        heights.append((np.median(f3), np.median(fn), (len(an) - len(a3)) * cell))

    def canvas(parts, top, bottom):
        out = np.full((bottom - top, n_dom * w), np.nan)
        for g, a, y, _ in parts:
            out[y - top:y - top + len(a), (g - 1) * w:g * w] = np.where(a > runner.WATER_M + 1e-9, a, np.nan)
        return out

    def island_page():
        top = min(p[2] for p in parts3 + partsn)
        bottom = max(p[2] + len(p[1]) for p in parts3 + partsn)  # one frame for both panels
        fig = plt.figure(figsize=(17, 10.5))
        gs = fig.add_gridspec(2, 2, width_ratios=[1, .012], left=.05, right=.95, top=.85, bottom=.17, hspace=.36,
                              wspace=.02)
        ax_a, ax_b, ax_cb = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])
        span_km = n_dom * w * cell_km
        extent = (0, span_km, bottom * cell_km, top * cell_km)
        for ax, parts, letter, title in (
                (ax_a, parts3, "a", "Original dunes (v3): the tallest cell in each domain's hand-picked window, "
                                    "both dune rows equal"),
                (ax_b, partsn, "b", f"Updated dunes: the first cell above the berm, {args.label}")):
            image = ax.imshow(canvas(parts, top, bottom), cmap=cmap, norm=norm, extent=extent, aspect="auto",
                              interpolation="nearest")
            ax.set_facecolor(rp.WATER_C)
            for g, a, y, segs in parts:
                for s in segs:
                    ax.plot(((g - 1) * w + s[:, 0]) * cell_km, (y + s[:, 1]) * cell_km, color=rp.ROAD_C, lw=1.6)
            ax.set_title(f"({letter}) {title}", loc="left", fontsize=12, fontweight="bold", color=ed.INK, pad=30)
            ax.set_xlim(0, span_km)
            ax.set_ylim(extent[3], extent[2])  # ocean at the bottom, sound at the top (as panel (b))
            ticks = [1, 10, 20, 30, 40, 50, 60, 70, 80, 90]
            ax.set_xticks([(t - .5) * w * cell_km for t in ticks], [str(t) for t in ticks])
            ax.set_ylabel("Cross-shore distance (km)\nocean ↓   sound ↑", fontsize=10)
            ax.tick_params(labelsize=9)
            from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
            ax.add_artist(AnchoredSizeBar(ax.transData, 5, "5 km", "lower left", pad=.3, borderpad=.5, sep=2,
                                          size_vertical=.04, color="black", frameon=False, fontproperties=dict(size=8)))
        ax_b.set_xlabel("Domain (500 m alongshore each): Buxton (south) → Rodanthe (north)", fontsize=10)
        fig.colorbar(image, cax=ax_cb).set_label("Elevation (m above MHW)", fontsize=10)
        places = rp.draw_places(fig, ax_a, ax_b, w * cell_km, "shade1", "box")
        fig.canvas.draw()
        bb = ax_a.get_window_extent()
        exag = abs((span_km / bb.width) / ((extent[2] - extent[3]) / bb.height))

        h = np.array(heights)
        fig.text(.05, .955, f"Hatteras Island: original and first-above-berm starting dunes for the {args.start} model "
                 f"start", fontsize=16, fontweight="bold", color=ed.INK)
        fig.text(.05, .93, f"Median front dune crest above the berm: {np.median(h[:, 0]):.1f} m (a), "
                 f"{np.median(h[:, 1]):.1f} m (b)  ·  front dune crest in (b) a median {np.median(h[:, 2]):.0f} m "
                 f"seaward of (a) (range {h[:, 2].min():.0f} to {h[:, 2].max():.0f} m)", fontsize=11, color="0.35")
        caption = (f"Each domain's starting grid as the model receives it: the front and back dune rows (bottom two rows "
                   f"of each domain), then the interior. (a) v3: the highest cell within a hand-picked cross-shore window "
                   f"on each profile, copied into both rows. (b) The first cell above the berm ({berm_navd:g} m NAVD88, "
                   f"{berm:.2f} m above MHW) on each profile as the front row, the next landward cell as the back row, "
                   f"hand reviewed in every domain ({args.version}). The two starts are aligned on each domain's landward "
                   f"end, so a front dune crest picked further seaward sits lower in (b), and both are shifted "
                   f"cross-shore by the domain's BRIE dune-line offset (shifted, not rotated). NC-12 (magenta): a straight "
                   f"{rp.ROAD_WIDTH_M:g} m band at each start's own road setback; domains without a line have no road in "
                   f"the model. {places} Vertical exaggeration {exag:.1f}×. Water is white.")
        fig.text(.05, .095, textwrap.fill(caption, 230), fontsize=9, va="top", color="0.2", linespacing=1.45)
        return fig

    from matplotlib.colors import to_rgb
    from matplotlib.patches import Patch, Rectangle
    from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
    band_n = SEA_CELLS + LAND_CELLS

    def section_page(k, lo, hi):
        ds = list(range(lo, hi + 1))
        labels = any(s <= hi and e >= lo for s, e in list(rp.VILLAGES.values()) + list(rp.HOT_SPOTS.values()))
        x0, x1 = (lo - 1) * w * cell_km, hi * w * cell_km
        xs = lambda g: ((g - 1) * w + np.arange(w)) * cell_km
        fig = plt.figure(figsize=(17, 11))
        gs = fig.add_gridspec(2, 2, width_ratios=[1, .012], left=.07, right=.94, top=.83, bottom=.2, hspace=.25,
                              wspace=.02)
        ax_a, ax_b = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0])
        ax_cb = fig.add_subplot(gs[:, 1])
        for ax, key, start_of, road_key, letter, title in (
                (ax_a, "a3", lambda d: d["s3"], "r3", "a", "Original dunes (v3): the tallest cell in each hand-picked "
                                                         "window, copied into both dune rows"),
                (ax_b, "an", lambda d: 0, "rn", "b", f"Updated dunes: the first cell above the berm, {args.label}")):
            canvas = np.full((band_n, len(ds) * w), np.nan)
            for i, g in enumerate(ds):
                d, s = doms[g], start_of(doms[g])
                a = d[key]
                rows = np.arange(len(a)) + s + SEA_CELLS
                ok = (rows >= 0) & (rows < band_n)
                canvas[rows[ok], i * w:(i + 1) * w] = np.where(a[ok] > runner.WATER_M + 1e-9, a[ok], np.nan)
                if d[road_key] is not None:
                    ra, rb = rp.model_road_rows(d[road_key], cell)
                    ax.plot([xs(g)[0] - cell_km / 2, xs(g)[-1] + cell_km / 2], [(s + (ra + rb) / 2) * cell] * 2,
                            color=rp.ROAD_C, lw=2.2, solid_capstyle="butt")
            # hatching between the two starts' front dune rows (Hannah, 2026-12-03): in (a), land in front of v3's dune
            # line that the new start brings into the grid; in (b), land the new start leaves out where v3 is seaward
            for g in ds:
                s = doms[g]["s3"]
                if (ax is ax_a and s > 0) or (ax is ax_b and s < 0):
                    ax.add_patch(Rectangle((xs(g)[0] - cell_km / 2, min(0, s) * cell - cell / 2), w * cell_km,
                                           abs(s) * cell, facecolor="none", edgecolor=GAIN_C if s > 0 else LOSS_C,
                                           hatch="////" if s > 0 else "\\\\\\\\", lw=0, zorder=3))
            image = ax.imshow(canvas, cmap=cmap, norm=norm, aspect="auto", interpolation="nearest", origin="lower",
                              extent=(x0, x1, -SEA_CELLS * cell - cell / 2, LAND_CELLS * cell - cell / 2))
            ax.set_facecolor(rp.WATER_C)
            ax.set_ylim(-SEA_CELLS * cell, LAND_CELLS * cell)
            ax.set_ylabel("Cross-shore distance (m)\nocean ↓   sound ↑", fontsize=10)
            ax.set_title(f"({letter}) {title}", loc="left", fontsize=12, fontweight="bold", pad=50 if ax is ax_a and labels else 6)
        ax_b.set_xlabel("Domain (500 m alongshore each), south → north", fontsize=10)
        for ax in (ax_a, ax_b):
            for g in ds[1:]:
                ax.axvline((g - 1) * w * cell_km, color="0.55", lw=.5, zorder=0)
            ax.set_xlim(x0, x1)
            ax.set_xticks([(g - .5) * w * cell_km for g in ds], [str(g) for g in ds])
            ax.tick_params(labelsize=9)
        for ax in (ax_a, ax_b):
            ax.add_artist(AnchoredSizeBar(ax.transData, 1, "1 km", "lower right", pad=.3, borderpad=.5, sep=2,
                                          size_vertical=2, color="black", frameon=True, fontproperties=dict(size=8)))
        fig.colorbar(image, cax=ax_cb).set_label("Elevation (m above MHW)", fontsize=9.5)
        # villages: a grey bar above (a); NC-12 hot spots: a second bar, dashed lines at their ends
        bar_c = [1 - rp.VILLAGE_TINT * (1 - c) for c in to_rgb(rp.VILLAGE_ONE_C)]
        ink = [.7 * c for c in to_rgb(rp.VILLAGE_ONE_C)]
        xt = ax_a.get_xaxis_transform()
        used = set()
        for name, (vlo, vhi) in rp.VILLAGES.items():
            a, b = max((vlo - 1) * w * cell_km, x0), min(vhi * w * cell_km, x1)
            if a < b:
                used.add("Villages")
                ax_a.add_patch(Rectangle((a, 1.012), b - a, .085, transform=xt, facecolor=bar_c, edgecolor="white",
                                         lw=1.2, clip_on=False))
                ax_a.text((a + b) / 2, 1.0545, name, transform=xt, ha="center", va="center", fontsize=8.5,
                          fontweight="bold", color=ink, clip_on=False)
        hot_bar = [1 - .18 * (1 - c) for c in to_rgb(rp.HOT_C)]
        for name, (hlo, hhi) in rp.HOT_SPOTS.items():
            ea, eb = (hlo - 1) * w * cell_km, hhi * w * cell_km
            a, b = max(ea, x0), min(eb, x1)
            if a < b:
                used.add("NC-12 hot spots")
                ax_a.add_patch(Rectangle((a, 1.107), b - a, .085, transform=xt, facecolor=hot_bar, edgecolor="white",
                                         lw=1.2, clip_on=False))
                ax_a.text((a + b) / 2, 1.1495, rp.HOT_NAMES[name], transform=xt, ha="center", va="center",
                          fontsize=8.5, fontweight="bold", color=rp.HOT_C, clip_on=False)
                for e in (ea, eb):
                    if x0 < e < x1:
                        for ax in (ax_a, ax_b):
                            ax.axvline(e, color=rp.HOT_C, lw=.9, ls=(0, (3, 2)), zorder=4)
        for y, label, colour in ((1.0545, "Villages", ink), (1.1495, "NC-12 hot spots", rp.HOT_C)):
            if label in used:
                ax_a.text(-.006, y, label, transform=ax_a.transAxes, ha="right", va="center", fontsize=8.5,
                          fontweight="bold", color=colour, clip_on=False)
        fig.canvas.draw()
        bb = ax_a.get_window_extent()
        exag = ((x1 - x0) * 1000 / bb.width) / (band_n * cell / bb.height)
        sh = np.array([doms[g]["s3"] * cell for g in ds])
        gain = sum(max(v, 0) for v in sh) * w * cell / 1e4  # ha: metres of coast-normal strip x 500 m per domain
        loss = sum(max(-v, 0) for v in sh) * w * cell / 1e4
        h3 = np.median(np.concatenate([doms[g]["f3"] for g in ds]))
        hn = np.median(np.concatenate([doms[g]["fn"] for g in ds]))
        fig.text(.06, .955, f"Section {k} of {len(rp.SECTIONS)}: domains {lo}–{hi}", fontsize=15, fontweight="bold",
                 color=ed.INK)
        fig.text(.06, .928, f"{len(ds) * w * cell / 1000:g} km of coast  ·  median front dune crest above the berm "
                 f"{h3:.1f} m (a), {hn:.1f} m (b)  ·  front dune crest in (b) a median {np.median(sh):.0f} m seaward "
                 f"of (a) (range {sh.min():.0f} to {sh.max():.0f} m)  ·  {gain:.1f} ha of beach and dune added in (b)"
                 + (f", {loss:.1f} ha left out" if loss else ""), fontsize=11, color="0.35")
        fig.legend(handles=[Patch(facecolor="white", edgecolor=GAIN_C, hatch="////", lw=0,
                                  label="Land the new start adds (a)"),
                            Patch(facecolor="white", edgecolor=LOSS_C, hatch="\\\\\\\\", lw=0,
                                  label="Land the new start leaves out (b)")],
                   loc="upper right", bbox_to_anchor=(.94, .912), ncol=2, fontsize=9.5, frameon=False, handlelength=2.6,
                   handleheight=1.4)
        cap = (f"Each domain's starting grid as the model receives it: the front dune row, the back dune row, then the "
               f"interior, ocean at the bottom. (a) v3: the highest cell within a hand-picked "
               f"cross-shore window on each profile, copied into both rows. (b) The first cell above the berm "
               f"({berm_navd:g} m NAVD88, {berm:.2f} m above MHW) as the front row and the next landward cell as the "
               f"back row, hand reviewed in every domain ({args.version}). Both are lined up on each domain's landward "
               f"end and drawn from (b)'s front dune row (0 m), so a step between (a) and (b) is how far the crest "
               f"moved; the model's dune rows are straight across each 500 m domain. NC-12 (magenta): a straight "
               f"{rp.ROAD_WIDTH_M:g} m band at each start's own road setback. Hatching: the strip between the two front dune "
               f"rows, in (a) where the new start's dunes lie seaward of v3's (land the new start adds to the model "
               f"grid; area in the header), in (b) where they lie landward (land it leaves out). In the Tri-Village it lies beyond the top of "
               f"the band. Villages: grey bar above (a). "
               f"NC-12 hot spots: red bar above (a), red dashed lines at their ends. Vertical exaggeration {exag:.0f}×. The whole island is on the last page.")
        fig.text(.06, .125, textwrap.fill(cap, 225), fontsize=9, va="top", color="0.2", linespacing=1.45)
        return fig

    from matplotlib.backends.backend_pdf import PdfPages
    folder = (WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-02-dunes-first-above-berm-start"
       / "figures" / "1-starting-dunes")
    out = folder / f"starting_dunes_v3_vs_{args.version}_{args.start}.pdf"
    folder.mkdir(parents=True, exist_ok=True)
    with PdfPages(out) as pdf:
        pdf.infodict().update(Title=f"Hatteras Island: original and first-above-berm starting dunes, {args.start}",
                              Author="Hannah A. Henry")
        for k, (lo, hi) in enumerate(rp.SECTIONS, 1):
            fig = section_page(k, lo, hi)
            pdf.savefig(fig)
            plt.close(fig)
        fig = island_page()
        pdf.savefig(fig)
        fig.savefig(out.with_name(out.stem + "_island.png"), dpi=200)
        plt.close(fig)
    h = np.array(heights)
    print(f"wrote {out} (5 sections + island) and {out.stem}_island.png")
    print(f"front crest above berm: v3 {np.median(h[:, 0]):.2f} m, {args.version} {np.median(h[:, 1]):.2f} m; "
          f"seaward shift median {np.median(h[:, 2]):.0f} m, range {h[:, 2].min():.0f} to {h[:, 2].max():.0f} m")


if __name__ == "__main__":
    main()
