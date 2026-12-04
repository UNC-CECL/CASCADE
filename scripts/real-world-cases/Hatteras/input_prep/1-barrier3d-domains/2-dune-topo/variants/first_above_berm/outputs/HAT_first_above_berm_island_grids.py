"""
The whole island as the model builds it, old dunes against new: brie_domains_vs_imagery.py's panel (c) for each start.

    python HAT_first_above_berm_island_grids.py                 # whole island, 1996
    python HAT_first_above_berm_island_grids.py --sections 1 2  # GIS 1-15, 16-30 at true scale (1-6; 0 = whole)

Three panels in brie_domains_vs_imagery.py's frame (northing along the island, metres landward of the offshore
datum, ocean down, the BRIE shoreline step in purple): (a) the 1 m DEM clips, nothing moved; (b) each domain's
Barrier3D grid from 2-dune-topo v3 (one dune file in both rows); (c) the same from the first-above-berm version
(front row from dunes/, back row from dunes_back/). Both grids built as Barrier3D builds them: the BRIE shoreline,
the fixed beach at berm height, the two dune rows, the interior. Writes under the workspace's
output/raw_runs/experiments/2026-12-02-dunes-first-above-berm-start/figures/1-starting-dunes/.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-01
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
_HAT = next(p for p in HERE.parents if (p / "site_layer").is_dir())
sys.path.insert(0, str(_HAT))
_spec = importlib.util.spec_from_file_location(
    "brie_domains_vs_imagery", _HAT / "figure_making" / "pipeline" / "2-brie-offset" / "brie_domains_vs_imagery.py")
B = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(B)

import matplotlib  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from hatteras_paths import WORKSPACE  # noqa: E402
from site_layer import hat_topo_version as tv  # noqa: E402
from site_layer.hat_figure_style import (C, DOMAIN_AXIS_LABEL, _title, apply_style, caption,  # noqa: E402
                                         elevation_cmap, figsize, save)

OUT = (WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-02-dunes-first-above-berm-start"
       / "figures" / "1-starting-dunes")


def fab_grids(product, version, berm_m):
    d = tv.dune_topo_variant_dir(product, version)
    return {g: np.vstack([np.load(d / "dunes" / f"domain_{g}_dune.npy") * B.DAM + berm_m,
                          np.load(d / "dunes_back" / f"domain_{g}_dune_back.npy") * B.DAM + berm_m,
                          np.load(d / "topography" / f"domain_{g}_topography.npy") * B.DAM])
            for g in range(1, 91)}


def draw_grids(ax, clips, d_brie, grids, beach_m, berm_m, cmap, norm):
    ax.set_facecolor("0.92")
    beach_col = cmap(norm(berm_m))
    for c, d, gr in zip(clips, d_brie, grids):
        b = c["b"]
        ax.fill_between([b.bottom, b.top], d, d + beach_m, color=beach_col, lw=0, zorder=0)
        y0 = d + beach_m
        ax.imshow(gr, cmap=cmap, norm=norm, origin="lower", interpolation="nearest", aspect="auto", zorder=0,
                  extent=(b.bottom, b.top, y0, y0 + len(gr) * B.CELL_M))


def figure(year, lo, hi, ctx, new, version):
    gis = np.arange(lo, hi + 1)
    clips = [ctx["clips"][g] for g in gis]
    d_brie = ctx["datum"][gis - 1]
    old_g, new_g = [ctx["grids"][g] for g in gis], [new[g] for g in gis]
    beach_m, berm_m = ctx["beach_m"], ctx["berm_m"]
    n0, n1 = clips[0]["b"].bottom, clips[-1]["b"].top
    y_lo = min(B.DATUM_X - c["b"].right for c in clips) - B.PAD_M
    y_hi = max(max(B.DATUM_X - c["b"].left for c in clips),
               max(d + beach_m + len(gr) * B.CELL_M for d, gr in zip(d_brie, old_g + new_g))) + B.PAD_M
    full = (lo, hi) == B.FULL
    clip_step = B.FULL_CLIP_STEP if full else B.CLIP_STEP
    pw = B.FIG_W_DOUBLE * 0.84
    ph = pw * (y_hi - y_lo) / (n1 - n0)
    vex = max(1.0, B.FULL_PANEL_H_IN / ph) if full else 1.0
    ph *= vex
    fig, axes = plt.subplots(3, 1, figsize=figsize("double", height=3 * ph + 1.4), sharex=True, sharey=True,
                             constrained_layout=True)
    ax_a, ax_b, ax_c = axes
    edges = np.r_[[c["b"].bottom for c in clips], clips[-1]["b"].top]
    centres = np.array([(c["b"].bottom + c["b"].top) / 2 for c in clips])
    cmap, norm, bounds = elevation_cmap()

    ax_a.set_facecolor("0.92")
    for c in clips:
        b = c["b"]
        ax_a.imshow(B.to_frame(np.ma.masked_invalid(c["z"][::clip_step, ::clip_step])), cmap=cmap, norm=norm,
                    origin="lower", interpolation="nearest", aspect="auto", zorder=0,
                    extent=(b.bottom, b.top, B.DATUM_X - b.right, B.DATUM_X - b.left))
    draw_grids(ax_b, clips, d_brie, old_g, beach_m, berm_m, cmap, norm)
    draw_grids(ax_c, clips, d_brie, new_g, beach_m, berm_m, cmap, norm)
    for ax in axes:
        for edge in edges[1:-1]:
            ax.axvline(edge, color="white", lw=0.3 if full else 0.5, ls=(0, (2, 3)), alpha=0.7, zorder=2)
        ax.stairs(d_brie, edges, baseline=None, color=C["ACCENT"], lw=1.0 if full else 1.3, zorder=4,
                  path_effects=B.HALO)
        ax.set_aspect(vex)
        ax.set_xlim(n0, n1)
        ax.set_ylim(y_lo, y_hi)
        ax.set_ylabel("Landward of datum (m)")
        B.domain_ticks(ax, centres, lo, hi)
        cb = fig.colorbar(matplotlib.cm.ScalarMappable(cmap=cmap, norm=norm), ax=ax, ticks=bounds[1:-1],
                          extend="min", fraction=0.025, pad=0.01)
        cb.set_label("Elevation (m above MHW)")
        cb.outline.set_linewidth(0.5)
    for ax in (ax_a, ax_b):
        ax.tick_params(axis="x", which="both", labelbottom=False)
    ax_c.set_xlabel(DOMAIN_AXIS_LABEL)
    _title(ax_a, 0, "1 m domain clips, before the resample, with the BRIE shoreline")
    _title(ax_b, 1, "Model grids, old dunes: tallest cell in each window")
    _title(ax_c, 2, "Model grids, new dunes: first cell above the berm")
    scope = (f"The whole island, GIS 1–90 of the {year} start, cross-shore exaggerated {vex:.0f}×" if full else
             f"GIS {lo}–{hi} of the {year} start, at true scale")
    caption(fig, (
        f"{scope}, in brie_domains_vs_imagery.py's frame: northing along the island (as GIS domain, south to "
        f"north) and metres landward of the offshore datum, ocean down; purple, the BRIE shoreline step the "
        f"run receives. (a) The {ctx['dem']} 1 m DEM clip of every domain, where it was cut, in m above MHW. "
        f"(b) Each domain's Barrier3D grid from 2-dune-topo v3 (the dune file in both rows) and (c) from "
        f"{version} (front row D1, back row D2, Roya's first cell above the 1.7 m NAVD88 berm, hand reviewed), "
        f"both built as Barrier3D builds them: the BRIE shoreline, the fixed {beach_m} m beach at berm height, "
        f"the two dune rows (height + berm), then the 10 m interior, landward up. Both grids start on the same "
        f"shoreline, so a start whose dune line was picked further seaward has a longer interior and reaches "
        f"further landward here."))
    tag = "whole_island" if full else f"GIS{lo:02d}-{hi:02d}"
    out = save(fig, OUT / f"island_grids_old_vs_new_{year}_{tag}", vector=False, close=True)
    return out[0]


def single(year, ctx, grids, title, tag, panel_h_in, y_range):
    """One version, the whole island in one tall panel (cross-shore stretched); y_range shared by both versions."""
    gis = np.arange(1, 91)
    clips = [ctx["clips"][g] for g in gis]
    d_brie = ctx["datum"][gis - 1]
    grs = [grids[g] for g in gis]
    n0, n1 = clips[0]["b"].bottom, clips[-1]["b"].top
    y_lo, y_hi = y_range
    pw = B.FIG_W_DOUBLE * 0.84
    vex = panel_h_in / (pw * (y_hi - y_lo) / (n1 - n0))
    fig, ax = plt.subplots(figsize=figsize("double", height=panel_h_in + 1.0), constrained_layout=True)
    cmap, norm, bounds = elevation_cmap()
    draw_grids(ax, clips, d_brie, grs, ctx["beach_m"], ctx["berm_m"], cmap, norm)
    edges = np.r_[[c["b"].bottom for c in clips], clips[-1]["b"].top]
    for edge in edges[1:-1]:
        ax.axvline(edge, color="white", lw=0.3, ls=(0, (2, 3)), alpha=0.7, zorder=2)
    ax.set_aspect(vex)
    ax.set_xlim(n0, n1)
    ax.set_ylim(y_lo, y_hi)
    ax.set_ylabel("Landward of datum (m)")
    ax.set_xlabel(DOMAIN_AXIS_LABEL)
    B.domain_ticks(ax, np.array([(c["b"].bottom + c["b"].top) / 2 for c in clips]), 1, 90)
    ax.set_title(title)
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(cmap=cmap, norm=norm), ax=ax, ticks=bounds[1:-1],
                      extend="min", fraction=0.025, pad=0.01)
    cb.set_label("Elevation (m above MHW)")
    caption(fig, (
        f"{title}, GIS 1–90 of the {year} start: each domain's Barrier3D grid built as Barrier3D builds it (on the "
        f"BRIE shoreline, not drawn, the fixed {ctx['beach_m']} m beach at berm height, the two dune rows, then the "
        f"10 m interior, landward up), in brie_domains_vs_imagery.py's frame, cross-shore stretched {vex:.0f}× so "
        f"each domain reads. Same axes as the other version's figure."))
    out = save(fig, OUT / f"island_grids_{tag}_{year}", vector=False, close=True)
    return out[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--year", type=int, default=1996)
    ap.add_argument("--version", default="fab_1996_pass1")
    ap.add_argument("--sections", type=int, nargs="+", default=None,
                    help="the three-panel comparison: 1-6 south to north, 0 the whole island")
    ap.add_argument("--panel-height", type=float, default=3.0,
                    help="inches; the default: one tall whole-island figure per version")
    args = ap.parse_args()
    apply_style()
    ctx = B.load_year(args.year)
    new = fab_grids(tv.product_for_year(args.year), args.version, ctx["berm_m"])
    if args.sections:
        for i in args.sections:
            lo, hi = B.FULL if i == 0 else B.SECTIONS[i - 1]
            print(f"GIS {lo}-{hi} -> {figure(args.year, lo, hi, ctx, new, args.version)}")
        return
    # one figure per version, the same y range so they flip
    d = ctx["datum"]
    ends = [d[g - 1] + ctx["beach_m"] + len(gr[g]) * B.CELL_M for gr in (ctx["grids"], new) for g in range(1, 91)]
    y_range = (float(d.min()) - B.PAD_M, max(ends) + B.PAD_M)
    for grids, title, tag in ((ctx["grids"], "Model grids, old dunes: tallest cell in each window", "old_dunes"),
                              (new, "Model grids, new dunes: first cell above the berm", "new_dunes")):
        print(single(args.year, ctx, grids, title, tag, args.panel_height, y_range))


if __name__ == "__main__":
    main()
