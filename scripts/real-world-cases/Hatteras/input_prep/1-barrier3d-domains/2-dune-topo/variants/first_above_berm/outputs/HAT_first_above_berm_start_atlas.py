"""
One page per domain: the starting island the model gets from v3 and from the first-above-berm version, side by side.

    python HAT_first_above_berm_start_atlas.py --start 1996-start --version fab_1996_pass1

Each page: the two starts as Barrier3D builds them (front dune row, back dune row, then the interior; ocean at the
bottom, as in the review PDF), in m above MHW on one colour scale, lined up on their landward ends (the islands end in the same place, so a
dune line further seaward shows lower down); NC-12 drawn where the runs put it (the road setback behind the dune
rows: v3's RoadSetback_<year>_dunestart.csv, the version's road_setback.csv). Below, the dune rows' height above the
berm along the 50 profiles for both starts. v3 has one dune file, copied into both rows. Writes
<workspace>/output/raw_runs/experiments/2026-12-02-dunes-first-above-berm-start/figures/
1-starting-dunes/starting_island_<version>_vs_v3.pdf.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-01
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

HERE = Path(__file__).resolve().parent
_HAT = next(p for p in HERE.parents if (p / "site_layer").is_dir())
sys.path.insert(0, str(_HAT))
from hatteras_paths import WORKSPACE  # noqa: E402
from site_layer.hat_topo_version import (version_dir, dune_topo_root, dune_topo_variant_dir, road_setback_file,  # noqa: E402
                                         year_for_product)

BERM_MHW_M = 1.7 - 0.36          # dune heights are stored above the berm
DAM = 10.0
VMIN, VMAX = -3.0, 10.0          # m above MHW, every page
OLD, NEW = "#FF8C00", "#D94801"  # as the position-change figures
OUT_SUFFIX = ""                  # set when the PDF is open elsewhere and cannot be replaced


def start_island(topo, front, back):
    """(rows, 50) m above MHW, ocean first: front row, back row, interior."""
    dunes = np.vstack([front, back]) * DAM + BERM_MHW_M
    return np.vstack([dunes, topo * DAM])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--start", default="1996-start", choices=("1996-start", "2009-start"))
    ap.add_argument("--version", default="fab_1996_pass1")
    args = ap.parse_args()

    year = year_for_product(args.start)
    v3 = version_dir(args.start, "v3")
    new = dune_topo_variant_dir(args.start, args.version)
    s3 = np.loadtxt(road_setback_file(year), delimiter=",")
    sn = np.loadtxt(new / "road_setback.csv", delimiter=",")
    road3 = dict(zip(s3[0].astype(int), s3[1]))
    roadn = dict(zip(sn[0].astype(int), sn[1]))
    out = ((WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-02-dunes-first-above-berm-start"
       / "figures" / "1-starting-dunes")
           / f"starting_island_{args.version}_vs_v3{OUT_SUFFIX}.pdf")
    out.parent.mkdir(parents=True, exist_ok=True)
    cmap = plt.get_cmap("terrain").copy()

    with PdfPages(out) as pdf:
        for g in range(1, 91):
            f3 = np.load(v3 / "dunes" / f"domain_{g}_dune.npy")
            a3 = start_island(np.load(v3 / "topography" / f"domain_{g}_topography.npy"), f3, f3)
            fn, bn = np.load(new / "dunes" / f"domain_{g}_dune.npy"), np.load(new / "dunes_back" / f"domain_{g}_dune_back.npy")
            an = start_island(np.load(new / "topography" / f"domain_{g}_topography.npy"), fn, bn)
            n = max(len(a3), len(an))
            fig = plt.figure(figsize=(11, 8.5), layout="constrained")
            gs = fig.add_gridspec(2, 2, height_ratios=[3, 1])
            axes = [fig.add_subplot(gs[0, 0]), None]
            axes[1] = fig.add_subplot(gs[0, 1], sharex=axes[0], sharey=axes[0])
            for ax, a, road, label, colour in ((axes[0], a3, road3, "Old dunes: tallest cell in each window (v3)", OLD),
                                               (axes[1], an, roadn, f"New dunes: first cell above the berm ({args.version})", NEW)):
                top = n - len(a)            # landward ends lined up
                im = ax.imshow(a, cmap=cmap, vmin=VMIN, vmax=VMAX, aspect="auto", interpolation="nearest",
                               extent=(-0.5, 49.5, top + len(a) - 0.5, top - 0.5))
                ax.axhline(top + 1.5, color=colour, lw=1.4)          # dune rows end, interior starts
                if g in road:
                    ax.axhline(top + 2 + road[g] / DAM, color="black", lw=1.6, ls="--")
                ax.set_title(label, fontsize=10, color=colour, fontweight="bold")
                ax.set_xlabel("alongshore profile (10 m)")
            axes[0].set_ylabel("cross-shore cell (10 m), ocean at bottom, landward ends lined up")
            axes[0].set_ylim(-0.5, n - 0.5)             # ocean at the bottom (2026-12-03), as in the review PDF
            fig.colorbar(im, ax=axes, shrink=0.8, label="m above MHW")
            hx = fig.add_subplot(gs[1, :])
            x = np.arange(50)
            hx.plot(x, f3 * DAM, color=OLD, lw=1.8, label="old: front = back row")
            hx.plot(x, fn * DAM, color=NEW, lw=1.8, label="new: front row (D1)")
            hx.plot(x, bn * DAM, color=NEW, lw=1.4, ls="--", label="new: back row (D2)")
            hx.axhline(0, color="#666666", lw=0.8, ls="-.")
            hx.set(xlim=(-0.5, 49.5), xlabel="alongshore profile (10 m)", ylabel="dune height above berm (m)")
            hx.grid(alpha=0.25)
            hx.legend(fontsize=8, ncol=3, loc="upper right")
            road_note = (f"road {road3[g]:.0f} m (old) / {roadn[g]:.0f} m (new) behind the dune rows"
                         if g in road3 else "no road")
            fig.suptitle(f"GIS {g}  |  starting island, {args.start}  |  median dune height above berm: old "
                         f"{np.median(f3) * DAM:.1f} m, new front {np.median(fn) * DAM:.1f} m / back "
                         f"{np.median(bn) * DAM:.1f} m\ncoloured line: end of the dune rows  |  dashed: NC-12, "
                         f"{road_note}", fontsize=10)
            pdf.savefig(fig)
            plt.close(fig)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
