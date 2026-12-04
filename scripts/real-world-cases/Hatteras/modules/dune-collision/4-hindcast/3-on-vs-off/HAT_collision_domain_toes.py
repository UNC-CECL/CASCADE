"""
Domain-averaged toes on every collision design (2026-11-23, Laura's suggestion): each module design with one toe per
domain (the mean of its screened 1996 and 1997 toe cells, island median 2.89 m NAVD88) instead of the berm (1.7 m),
at Cs 5, 10, 20, 50, 100 x 1e-6 (HAT_dune_collision.py TOEDOM), against the same design on the berm toe.

    python scripts/real-world-cases/Hatteras/modules/dune-collision/4-hindcast/3-on-vs-off/HAT_collision_domain_toes.py

Writes, in the workspace's dune-collision/4-hindcast/4-cs-and-toes/domain-toes/ (D:):
- domain_toes_cs_sensitivity_1996_2009.png (+ supporting/ CSV): the six designs' scores against Cs on the domain
  toes (as HAT_collision_design_cs_sweep), each design's berm-toe run at its current Cs as a ringed point
- <erosion>_<start>_domain_toes_position_1996_2009.png: shoreline position change against CoastSat, the design on
  the berm toe (its current Cs, dashed, the design's colour) and on the domain toes at every Cs (light to dark),
  no collision on the same starting rows grey underneath
- supporting/domain_toes_scores.csv: every run's scores plus the 1998-99 crest drop at GIS 10-12 (lidar: about -2 m)
Runs not made yet are skipped.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-11-23
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve()
sys.path.insert(0, str(_HERE.parent))
import collision_designs as CD  # noqa: E402
import HAT_collision_design_cs_sweep as W  # noqa: E402  (score, draw, ramp, cs_label, reference)
import HAT_collision_row_mode_sweep as R  # noqa: E402

H = R.H
OUT = CD.OUT / "4-cs-and-toes" / "domain-toes"
DROP_GIS = (10, 11, 12)                    # the lidar's 1998-99 drop: about -1.9, -1.9, -2.0 m


def drop_1999(v):
    """Domain-median crest change over the 1999 storm year (after 1998 -> after 1999) at DROP_GIS, m."""
    sys.path.insert(0, str(_HERE.parents[4] / "input_prep" / "4-mgmt-forcings" / "road_relocation" / "dune_move_tests"))
    import HAT_road_relocation_test as T
    _, c, d = T._load(v)
    out = {}
    for g in DROP_GIS:
        z = T._crest(c.barrier3d[d.gis_to_pad(g)])
        out[f"drop_1999_gis{g}_m"] = float(np.median(z[3]) - np.median(z[2]))
    return out


def tables():
    rows = []
    for d in CD.DESIGNS:
        if d.erosion == "nocollision":
            continue
        k = W.key(d)
        berm_cs = H.VARIANTS[d.run][1]
        if R._done(d.run):
            rows.append(dict(design=d.name.rsplit(", Cs", 1)[0], tag=d.tag, toe="berm", current=True, run=d.run,
                             **W.score(d.run, berm_cs), **drop_1999(d.run)))
        for c in H.TOEDOM_CS:
            v = H.TOEDOM[(k, c)]
            if R._done(v):
                rows.append(dict(design=d.name.rsplit(", Cs", 1)[0], tag=d.tag, toe="domain", current=False, run=v,
                                 **W.score(v, c * 1e-6), **drop_1999(v)))
    return pd.DataFrame(rows)


def positions(reloc=False):
    """reloc: the same with the 1999 road relocation on in every run (TOEDOM_RELOC, <run>_reloc), into road-relocated/"""
    import HAT_collision_on_off_position as P
    rl = (lambda v: H.TOEDOM_RELOC.get(v, v)) if reloc else (lambda v: v)
    out_dir = OUT / "road-relocated" if reloc else OUT
    out_dir.mkdir(parents=True, exist_ok=True)
    for d in CD.DESIGNS:
        if d.erosion == "nocollision":
            continue
        k = W.key(d)
        ref = W.reference(d)
        name = d.name.rsplit(", Cs", 1)[0]
        runs = [(rl(ref.run), ref.name + " (reference)", "#7F7F7F", 1.4, ref.linestyle),
                (rl(d.run), f"Berm toe, Cs {W.cs_label(round(H.VARIANTS[d.run][1] * 1e6))} (current)", d.colour, 2.6,
                 (0, (4, 2)))]
        for c, colour in zip(H.TOEDOM_CS, W.ramp(d.erosion, len(H.TOEDOM_CS))):
            v = rl(H.TOEDOM[(k, c)])
            if R._done(v):
                runs.append((v, f"Domain toes, Cs {W.cs_label(c)}", colour, 1.5))
        if len(runs) < 3:
            print(f"  skipping {name}: no domain-toe runs yet")
            continue
        out, gis, ch = P.figure(
            1996, 2009, "HAT_dune_collision", tuple(runs),
            f"Shoreline position change, {name}, berm toe vs domain toes"
            + (", road relocated 1999" if reloc else "") + ", 1996–2009",
            str(out_dir / f"{k}_domain_toes_position_1996_2009.png"),
            f"the design {name} on the berm toe (1.7 m NAVD88 everywhere; dashed, its current Cs) and on one toe per "
            f"domain, the mean of its screened 1996 and 1997 toe cells (island median 2.89 m), at Cs "
            f"{W.cs_label(H.TOEDOM_CS[0])} to {W.cs_label(H.TOEDOM_CS[-1])} (light to dark), against {ref.name} "
            f"(grey, underneath; runs toedom_{k}_cs<N>_vdefault and {d.run}"
            + ("; every run with NC-12 moved 20-80 m landward at GIS 9-14 in 1999 and the dunes left as they are, "
               "<run>_reloc" if reloc else "") + "). " + P.DESIGN_CAPTION,
            post=P._design_zone_shade, legend_rows=5)
        print(f"wrote {out}")


def _cs_tex(c):
    """Cs in 1e-6 as a typeset label, e.g. 2 -> 2 x 10^-6, 10 -> 1 x 10^-5."""
    v = c * 1e-6
    e = int(np.floor(np.log10(v)))
    m = v / 10 ** e
    m = f"{m:.0f}" if abs(m - round(m)) < 1e-9 else f"{m:g}"
    return rf"{m}$\times$10$^{{{e}}}$"


def summary_positions(reloc=False, berm=False):
    """The summary figure (2026-11-23, Hannah: one readable, publication-style figure): rows = how the collision
    module erodes the dune, columns = the starting dunes; panel letters (a)-(f), shared axis labels, each design in
    its own colours (domain toes light to dark with Cs, the berm toe at its current Cs dashed), No collision grey,
    CoastSat; one legend. reloc: the road-relocated runs. Writes domain_toes_position_summary_1996_2009.png (and
    .pdf) in OUT (or OUT/road-relocated). berm (2026-11-24, Hannah: the same figure on the berm toe): the berm-toe Cs
    sweep (DESIGN_SWEEP, Cs 1-30 x 1e-6, toe 1.7 m NAVD88) in place of the domain toes, into
    4-cs-and-toes/berm-toe/ (no road-relocated sweep exists)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    import HAT_wave_climate_sensitivity as WC
    from site_layer import hat_figure_style as S
    S.apply_style()
    rl = (lambda v: H.TOEDOM_RELOC.get(v, v)) if reloc else (lambda v: v)
    out_dir = OUT.parent / "berm-toe" if berm else (OUT / "road-relocated" if reloc else OUT)
    cs_list = H.DESIGN_SWEEP_CS if berm else H.TOEDOM_CS
    gis = np.arange(1, 91)
    gx, gy, tx, ty, _ = WC.coastsat()
    erosions = (("lowerboth", "Lower both rows"), ("lowerfront", "Lower front row"), ("faceretreat", "Face retreat"))
    starts = (("equal", "Equal dune rows"), ("lowback", "Low back dune row"))
    by = {(d.erosion, d.start): d for d in CD.DESIGNS}
    ink, muted, grid = "#222222", "#6E6E6E", "#E6E6E6"
    fig, axs = plt.subplots(3, 2, figsize=(S.FIG_W_DOUBLE * 1.42, 8.2), sharex=True, sharey=True,
                            layout="constrained")
    for r, (ek, en) in enumerate(erosions):
        for c, (sk, sn) in enumerate(starts):
            ax = axs[r, c]
            d = by[(ek, sk)]
            k = W.key(d)
            ref = W.reference(d)
            ax.grid(axis="y", color=grid, lw=0.6, zorder=0)
            ax.grid(axis="x", visible=False)
            if reloc:
                ax.axvspan(8.5, 14.5, color="#AE017E", alpha=0.08, lw=0, zorder=0)
            ax.axhline(0, color=muted, lw=0.6, zorder=1)
            ax.scatter(tx, ty, color="#9ECAE1", s=3.5, lw=0, zorder=2)
            ax.plot(gx, gy, color="#08306B", lw=1.5, zorder=5)
            y = WC.change(H.NOCOLL_RERUN.get(rl(ref.run), rl(ref.run)))   # No collision on today's code
            if y is not None:
                ax.plot(gis, y, color="#A6A6A6", lw=1.0, zorder=4)
            for cs_, col in zip(cs_list, W.ramp(d.erosion, len(cs_list))):
                y = WC.change(H.DESIGN_SWEEP[(k, cs_)] if berm else rl(H.TOEDOM[(k, cs_)]))
                if y is not None:
                    ax.plot(gis, y, color=col, lw=1.2, zorder=6)
            letter = "abcdef"[r * 2 + c]
            ax.text(0.012, 0.965, f"({letter})", transform=ax.transAxes, ha="left", va="top", fontsize=9,
                    fontweight="bold", color=ink)
            ax.set_xlim(0.5, 90.5)
            ax.set_ylim(-60, 40)
            ax.set_xticks(range(10, 91, 10))
            ax.set_yticks(range(-60, 41, 20))
            ax.tick_params(labelsize=8, direction="out", length=3)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            if r == 0:
                ax.set_title(sn, fontsize=9.5, color=ink, pad=6)
            if r == 2:
                ax.set_xlabel("Alongshore position (GIS domain, south to north)", fontsize=9.5, color=ink)
            if c == 1:
                ax.yaxis.set_label_position("right")
                ax.set_ylabel(en, fontsize=9.5, color=ink, rotation=270, labelpad=14)
    fig.supylabel("Shoreline position change, 1996–2009 (m)", fontsize=9.5, color=ink)
    handles = [Line2D([], [], color="#08306B", lw=1.5, label="Observed (CoastSat, 7-domain LOWESS)"),
               Line2D([], [], color="#9ECAE1", marker="o", ls="none", ms=3, label="Observed transects (GIS 1–10)"),
               Line2D([], [], color="#A6A6A6", lw=1.0, label="No collision module"),
               Line2D([], [], color="#C0602A", lw=1.2,
                      label=("Berm toe (1.7 m NAVD88)" if berm else "Domain-averaged toes") + r", $C_s$ = "
                            + _cs_tex(cs_list[0]) + " to " + _cs_tex(cs_list[-1]) + " (light to dark)")]
    if reloc:
        handles.append(Patch(color="#AE017E", alpha=0.18, lw=0, label="NC-12 relocated, 1999 (GIS 9–14)"))
    fig.legend(handles=handles, loc="outside lower center", ncol=3, frameon=False, fontsize=8,
               handlelength=2.6, columnspacing=1.6)
    fig.suptitle("Shoreline response to " + ("the berm as the dune toe" if berm else "domain-averaged dune toes")
                 + (" with NC-12 relocated" if reloc else ""),
                 fontsize=11, fontweight="bold", color=ink, x=0.5)
    out = out_dir / (("berm_toe" if berm else "domain_toes") + "_position_summary_1996_2009.png")
    S.save(fig, out, close=True)
    if berm:
        S.record_caption(out, (
            "Shoreline position change, 1996-2009, modelled with the dune-collision module and observed by CoastSat. "
            "Rows: how the module erodes the dune (lower both dune rows; lower the front row only; retreat the dune "
            "face). Columns: the starting dunes (both rows at the window maximum; a lower back row at the window "
            "median). In each panel, the design with the berm (1.7 m NAVD88) as the dune toe everywhere at Cs "
            f"{', '.join(W.cs_label(c) for c in cs_list)} (the design's colour, light to dark; runs "
            "grid_<design>_cs<N>_vdefault, 2026-11-13); the model without the collision module on the same starting "
            "dunes (grey); and CoastSat net change smoothed over 7 domains (dark blue), with its transects south of "
            "GIS 11. All runs: village dune migration, 20 m road rebuild trigger, Buxton groin, storms at beach slope "
            "0.06. Companion to the domain-toe summary (testing log sections 22 and 24)."))
        print(f"wrote {out}")
        return
    S.record_caption(out, (
        "Shoreline position change, 1996-2009, modelled with the dune-collision module and observed by CoastSat. Rows: "
        "how the module erodes the dune (lower both dune rows; lower the front row only; retreat the dune face). "
        "Columns: the starting dunes (both rows at the window maximum; a lower back row at the window median). In each "
        "panel, the design with one dune toe per domain (the mean of its screened 1996 and 1997 toe cells, island "
        f"median 2.89 m NAVD88) at Cs {', '.join(W.cs_label(c) for c in H.TOEDOM_CS)} (the design's colour, light to "
        "dark); the model without the collision module on the same starting dunes (grey); and CoastSat net "
        "change smoothed over 7 domains (dark blue), with its transects south of GIS 11. All runs: village dune "
        "migration, 20 m road rebuild trigger, Buxton groin, storms at beach slope 0.06"
        + ("; NC-12 moved 20-80 m landward at GIS 9-14 in 1999 (shaded), the dunes left as they were."
           if reloc else ".") + " Testing log section 24."))
    print(f"wrote {out}")


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from site_layer import hat_figure_style as S
    S.apply_style()
    (OUT / "supporting").mkdir(parents=True, exist_ok=True)
    t = tables()
    t.round(4).assign(cs=t.cs).to_csv(OUT / "supporting" / "domain_toes_scores.csv", index=False)
    designs = [d for d in CD.DESIGNS if d.erosion != "nocollision"]
    # draw(): one curve per design over Cs (the domain-toe runs), the ringed "current" point its berm-toe run
    tabs = {d.tag: t[t.tag == d.tag] for d in designs}
    W.draw(S, plt, designs, tabs, OUT / "domain_toes_cs_sensitivity_1996_2009.png",
           "Domain-averaged toes on the six collision designs: each design's scores against Cs with one toe per "
           "domain (the mean of its screened 1996 and 1997 toe cells, island median 2.89 m NAVD88; runs "
           "toedom_<design>_cs<N>_vdefault), and ringed, the same design on the berm toe (1.7 m NAVD88) at its "
           "current Cs.", current_apart=True)
    cols = ["design", "toe", "cs", "crest_rmse_m", "crest_rmse_gis9_15_m", "bias_2009_m", "within_0p5_pct",
            "overwash_false_alarm_pct", "shoreline_rmse_m_yr", *[f"drop_1999_gis{g}_m" for g in DROP_GIS]]
    pd.set_option("display.width", 250)
    print(t[[c for c in cols if c in t.columns]].round(3).to_string(index=False))


if __name__ == "__main__":
    if sys.argv[1:] == ["berm"]:
        summary_positions(berm=True)
    elif sys.argv[1:] == ["summary"]:
        summary_positions()
        summary_positions(reloc=True)
    elif sys.argv[1:] == ["reloc"]:                   # the road-relocated set: per design, then the summary
        positions(reloc=True)
        summary_positions(reloc=True)
    elif sys.argv[1:] == ["positions"]:
        positions()
    else:
        main()
        positions()
