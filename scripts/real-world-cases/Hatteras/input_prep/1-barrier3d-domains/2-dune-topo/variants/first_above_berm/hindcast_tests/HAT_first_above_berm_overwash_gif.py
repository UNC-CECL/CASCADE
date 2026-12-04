"""
The island over the hindcast, original dunes (v3) above, first-above-berm pass 2 below: a GIF.

    python HAT_first_above_berm_overwash_gif.py                    # GIS 60-70
    python HAT_first_above_berm_overwash_gif.py --gis 55 72

One frame per model year (Barrier3D keeps the state at the end of each year, not each storm): each domain's grid
(front and back dune rows, then the interior) as the run has it, in m above MHW on the review PDF's terrain
scale, the 1996 front dune row dashed (default, --colour terrain); or (--colour change) minus the same place in 1996,
blue lower, red higher, so overwash fans show as red behind the dunes and dune loss as blue along the front. Below,
that year's overwash volume per domain for both runs (Barrier3D QowTS). Each grid sits at its model position: the
domain's starting shoreline x_s (the same in both runs; it carries the BRIE offset) and stepped landward by the rows
Barrier3D removes as the shoreline erodes (ShorelineChangeTS), so a cell is compared with the same place in 1996.
Land in 1996 that the shoreline has since passed is grey. New land behind the 1996 back-barrier shoreline is
compared with the bay floor (BayDepth). The module-off runs of 2026-12-03: cal_step2_growth_noscrape_v3ref and
cal_step2_growth_noscrape_fab2 (HAT_dune_collision.py). Writes a GIF and its last frame as a PNG to
<workspace>/output/raw_runs/experiments/2026-12-02-dunes-first-above-berm-start/figures/
4-overwash-check/.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-03
"""
from __future__ import annotations

import argparse
import glob
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.animation import PillowWriter  # noqa: E402
from matplotlib.colors import Normalize, TwoSlopeNorm  # noqa: E402

HERE = Path(__file__).resolve().parent
_HAT = next(p for p in HERE.parents if (p / "site_layer").is_dir())
sys.path.insert(0, str(_HAT))
from hatteras_paths import WORKSPACE  # noqa: E402
from cascade_pipeline.domains import DEFAULT_DOMAINS  # noqa: E402

STUDY = WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-02-dunes-first-above-berm-start"
RUNS = STUDY / "runs"
STORMS = (WORKSPACE / "data" / "hatteras_init" / "3-env-forcings" / "3-storms" / "hindcast_storms" / "1997_2009"
          / "1997_2009_storms_v3_240_summary.csv")
OUT_DIR = STUDY / "figures" / "4-overwash-check"
CASES = (("cal_step2_growth_noscrape_v3ref", "Original dunes (v3): tallest cell in each window", "#FDAE6B"),
         ("cal_step2_growth_noscrape_fab2", "First above the berm, review pass 2 (updated 3 Dec 2026)", "#D94801"))
NAMED = {1999: "Hurricane Dennis", 2003: "Hurricane Isabel", 2006: "November nor'easter"}  # as dune_crest_comparison
CHANGE_M = 0.5        # colour scale ±, m: overwash fans are centimetres to decimetres; dune loss saturates
LOST_C = "0.72"       # 1996 land the shoreline has passed
TERRAIN_LIMITS = (-3.0, 11.37)  # m above MHW: the review PDF's editor scale (review.color_limits, 1996), terrain map
WATER_M = -3.0        # at or below: water, drawn white, as the editor
START_YEAR = 1996


def load(run):
    f = glob.glob(str(RUNS / run / "1996_2009" / "edgeBE" / "*" / "*.npz"))
    if not f:
        raise SystemExit(f"no run found for {run} under {RUNS}")
    c = np.load(f[0], allow_pickle=True)["cascade"]
    return c.item() if c.shape == () else c[0]


def columns(b, t):
    """(rows, 50) m above MHW at year t, ocean first: front dune row, back dune row, interior; and the row offset
    (cells landward of the 1996 front row) of row 0."""
    berm = b._BermEl
    dunes = (np.asarray(b.DuneDomain[t]).T + berm) * 10   # (2, 50), heights above the berm -> above MHW
    grid = np.vstack([dunes, np.asarray(b.DomainTS[t]) * 10])
    shift = int(-np.sum(np.asarray(b.ShorelineChangeTS)[1:t + 1]))  # front rows removed by shoreline erosion
    return grid, shift


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--gis", type=int, nargs=2, default=(60, 70), metavar=("FIRST", "LAST"))
    ap.add_argument("--fps", type=float, default=1.0)
    ap.add_argument("--colour", choices=("terrain", "change"), default="terrain",
                    help="terrain: elevation, the review PDF's colours (Hannah, 2026-12-03); change: since 1996, red/blue")
    args = ap.parse_args()
    lo, hi = args.gis
    doms = list(range(lo, hi + 1))
    models = [load(run) for run, *_ in CASES]
    geo = DEFAULT_DOMAINS.for_total(len(models[0].barrier3d))
    n_t = len(models[0].barrier3d[geo.gis_to_pad(lo)].DomainTS)
    years = [START_YEAR + t for t in range(n_t)]

    # where each domain sits: its starting shoreline, in 10 m cells (equal in both runs; checked)
    base = {}
    for g in doms:
        xs = [m.barrier3d[geo.gis_to_pad(g)].x_s_TS[0] for m in models]
        if abs(xs[0] - xs[1]) > 1e-6:
            raise SystemExit(f"GIS {g}: the runs start from different shorelines ({xs}); the frames would not line up")
        base[g] = int(round(xs[0]))
    ref = min(base.values())
    span = max(base[g] - ref + max(len(m.barrier3d[geo.gis_to_pad(g)].DomainTS[t]) + 2 for m in models
                                   for t in range(n_t)) for g in doms) + 3
    w = 50

    def change_map(m, t):
        """(span, cells alongshore) change since 1996 (m), NaN outside the island, and the 'lost' mask."""
        out = np.full((span, len(doms) * w), np.nan)
        lost = np.zeros_like(out, bool)
        for i, g in enumerate(doms):
            b = m.barrier3d[geo.gis_to_pad(g)]
            g0, _ = columns(b, 0)
            gt, s = columns(b, t)
            y0 = base[g] - ref
            bay = -b._BayDepth * 10
            n = max(len(g0), s + len(gt))
            e0 = np.full((n, w), bay)
            e0[:len(g0)] = g0
            et = np.full((n, w), np.nan)
            et[s:s + len(gt)] = gt
            block = et - e0
            block[:s] = np.nan
            cols = slice(i * w, (i + 1) * w)
            out[y0:y0 + n, cols] = block
            land_now = np.zeros((n, w), bool)
            land_now[s:s + len(gt)] = gt > 0
            land_then = np.zeros((n, w), bool)
            land_then[:len(g0)] = g0 > 0
            out[y0:y0 + n, cols][~(land_now | land_then)] = np.nan  # bay both times: not the island
            lost[y0:y0 + s, cols] = land_then[:s]  # 1996 land in front of today's front row
        return out, lost

    def elev_map(m, t):
        """(span, cells alongshore) elevation at year t (m above MHW), NaN off the island or water."""
        out = np.full((span, len(doms) * w), np.nan)
        for i, g in enumerate(doms):
            gt, s = columns(m.barrier3d[geo.gis_to_pad(g)], t)
            y0 = base[g] - ref + s
            out[y0:y0 + len(gt), i * w:(i + 1) * w] = np.where(gt > WATER_M + 1e-9, gt, np.nan)
        return out

    terrain = args.colour == "terrain"
    storms = pd.read_csv(STORMS)
    per_year = storms.groupby("calendar_year").size()
    qow = np.array([[[m.barrier3d[geo.gis_to_pad(g)].QowTS[t] for g in doms] for t in range(n_t)] for m in models])
    cum = qow.cumsum(axis=1)

    if terrain:
        cmap = plt.get_cmap("terrain").copy()
        cmap.set_under(cmap(0.0))
        norm = Normalize(*TERRAIN_LIMITS, clip=True)
    else:
        cmap = plt.get_cmap("RdBu_r").copy()
        norm = TwoSlopeNorm(vcenter=0, vmin=-CHANGE_M, vmax=CHANGE_M)
    cmap.set_bad("white")
    x_km = len(doms) * w * 0.01
    extent = (0, x_km, 0, span * 0.01)
    plt.rcParams.update({"font.family": "Arial", "font.size": 10})
    fig = plt.figure(figsize=(12, 11))
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, .55], width_ratios=[1, .018], left=.08, right=.92, top=.89,
                          bottom=.07, hspace=.32, wspace=.03)
    ax_maps = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0])]
    ax_q, ax_cb = fig.add_subplot(gs[2, 0]), fig.add_subplot(gs[:2, 1])
    ims, lost_ims = [], []
    grey = matplotlib.colors.ListedColormap([LOST_C])
    for ax, (run, label, colour), letter in zip(ax_maps, CASES, "ab"):
        im = ax.imshow(np.full((span, len(doms) * w), np.nan), cmap=cmap, norm=norm, origin="lower", extent=extent,
                       aspect="auto", interpolation="nearest")
        li = ax.imshow(np.full((span, len(doms) * w), np.nan), cmap=grey, origin="lower", extent=extent,
                       aspect="auto", interpolation="nearest", vmin=0, vmax=1)
        ims.append(im)
        lost_ims.append(li)
        ax.set_title(f"({letter}) {label}", loc="left", fontsize=11.5, fontweight="bold", color=colour if letter == "b"
                     else "#C8691E")
        for g in doms[1:]:
            ax.axvline((g - lo) * w * .01, color="0.6", lw=.5)
        ax.set_xticks([(g - lo + .5) * w * .01 for g in doms], [str(g) for g in doms])
        ax.set_ylabel("Cross-shore distance (km)\nocean ↓   sound ↑")
        ax.set_xlim(0, x_km)
        if terrain:  # the 1996 front dune row, so shoreline retreat shows without the change colours
            for i, g in enumerate(doms):
                y = (base[g] - ref) * .01
                ax.plot([i * w * .01, (i + 1) * w * .01], [y, y], color="black", lw=1, ls=(0, (3, 2)), zorder=5)
    cb = fig.colorbar(ims[0], cax=ax_cb, extend="neither" if terrain else "both")
    cb.set_label("Elevation (m above MHW)" if terrain else "Elevation change since 1996 (m)\nblue lower, red higher")
    xq = np.arange(len(doms))
    bars = [ax_q.bar(xq + d, np.zeros(len(doms)), width=.38, color=c, label=lab.split(":")[0].split(",")[0])
            for d, (_, lab, c) in zip((-.2, .2), CASES)]
    ax_q.set_xticks(xq, [str(g) for g in doms])
    ax_q.set_xlim(-.6, len(doms) - .4)
    ax_q.set_ylim(0, max(1.0, qow.max() * 1.15))
    ax_q.set_ylabel("Overwash that\nyear (m³/m)")
    ax_q.set_xlabel(f"Domain (500 m alongshore each), south → north")
    ax_q.legend(handles=bars, labels=["Original dunes (v3)", "Pass 2"], loc="upper left", fontsize=9, frameon=False)
    ax_q.set_title("(c) Overwash volume per domain", loc="left", fontsize=11.5, fontweight="bold")
    ax_q.grid(axis="y", alpha=.3)
    head = fig.text(.08, .955, "", fontsize=15, fontweight="bold")
    sub = fig.text(.08, .925, "", fontsize=10.5, color="0.3")
    fig.text(.08, .015, "Module-off hindcast runs (dune collision off), same code, 2026-12-03. Each grid at its model "
             "position; " + ("dashed: the 1996 front dune row; water white." if terrain else
                             f"grey: 1996 land the shoreline has since passed. Colour scale saturates at ±{CHANGE_M:g} m."),
             fontsize=8.5, color="0.35")

    def draw(t):
        for k, m in enumerate(models):
            if terrain:
                ims[k].set_data(elev_map(m, t))
            else:
                ch, lost = change_map(m, t)
                ims[k].set_data(ch)
                lost_ims[k].set_data(np.where(lost, 1.0, np.nan))
            for bar, v in zip(bars[k], qow[k, t]):
                bar.set_height(v)
        y = years[t]
        if t == 0:
            head.set_text(f"Domains {lo}–{hi}: {y}, the start")
            sub.set_text("")
            return
        name = NAMED.get(y, "")
        head.set_text(f"Domains {lo}–{hi}: end of {y}" + (f" ({name})" if name else ""))
        sub.set_text(f"{per_year.get(y, 0)} storms in {y}  ·  overwash, mean of domains {lo}–{hi}: this year "
                     f"{qow[0, t].mean():.1f} (v3) / {qow[1, t].mean():.1f} (pass 2) m³/m;  since 1996 "
                     f"{cum[0, t].mean():.1f} / {cum[1, t].mean():.1f} m³/m")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / f"overwash_{args.colour}_v3_vs_fab2_gis{lo}-{hi}_1996_2009.gif"
    writer = PillowWriter(fps=args.fps)
    with writer.saving(fig, str(out), dpi=90):
        for t in range(n_t):
            draw(t)
            reps = 3 if t == n_t - 1 else 1   # hold the last year
            for _ in range(reps):
                writer.grab_frame()
    fig.savefig(out.with_suffix(".png"), dpi=150)
    print(f"wrote {out} ({n_t} years) and {out.with_suffix('.png').name}")
    for k, (run, *_r) in enumerate(CASES):
        print(f"  {run}: overwash 1997-{years[-1]} per domain (m3/m): "
              + ", ".join(f"{g} {cum[k, -1, i]:.1f}" for i, g in enumerate(doms)))


if __name__ == "__main__":
    main()
