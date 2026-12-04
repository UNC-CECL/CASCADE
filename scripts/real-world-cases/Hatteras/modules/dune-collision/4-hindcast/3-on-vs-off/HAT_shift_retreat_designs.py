"""
The 1999 dune shift recorded as shoreline retreat, on every collision design (2026-11-24).

    python scripts/real-world-cases/Hatteras/modules/dune-collision/4-hindcast/3-on-vs-off/HAT_shift_retreat_designs.py

Rows: how the collision module erodes the dune; columns: the starting dunes. In each panel the design with the GIS 9-14
dune line moved landward by the road's 1999 displacement and the move recorded as shoreline retreat (solid, the
design's colour; HAT_dune_collision.py RETREAT_DESIGNS), the same design with the road moved and the dunes left in
place (dashed, the design's colour; TOEDOM_RELOC), the shift recorded as retreat without the collision module (grey)
and CoastSat. Slope 0.06 storms, groin on. Fit on GIS 9-84 printed and saved.

Writes (D:, dune-collision/4-hindcast/meetings/2026-11-24-laura-questions/): 2d_shift_as_retreat_designs.png,
2d_shift_as_retreat_designs_buxton.png (GIS 5-20), supporting/shift_retreat_designs_fit.csv.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd
import collision_designs as CD
import HAT_collision_design_cs_sweep as W
import HAT_wave_climate_sensitivity as WC

H = WC.H
OUT = Path(H.PROJECT_ROOT) / "output" / "modules" / "dune-collision" / "4-hindcast" / "meetings" / "2026-11-24-laura-questions"
NOCOLL_RETREAT = "cal_step2_growth_noscrape_vdefault_reloc_shift14_retreat"


def _cs_tex(c):
    v = c * 1e-6
    e = int(np.floor(np.log10(v)))
    m = v / 10 ** e
    return rf"{m:.0f}$\times$10$^{{{e}}}$"


def draw(zoom):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    import matplotlib.colors as mcolors
    from site_layer import hat_figure_style as S
    S.apply_style()
    gis = np.arange(1, 91)
    gx, gy, tx, ty, _ = WC.coastsat()
    target = np.interp(gis, gx, gy)
    fit = (gis >= 9) & (gis <= 84)
    bux = (gis >= 9) & (gis <= 14)
    by = {(d.erosion, d.start): d for d in CD.DESIGNS}
    erosions = (("lowerboth", "Lower both rows"), ("lowerfront", "Lower front row"), ("faceretreat", "Face retreat"))
    starts = (("equal", "Equal dune rows"), ("lowback", "Low back dune row"))
    nocoll = WC.change(NOCOLL_RETREAT)
    lo, hi = (4.5, 20.5) if zoom else (0.5, 90.5)
    fig, axs = plt.subplots(3, 2, figsize=(S.FIG_W_DOUBLE * 1.42, 8.2), sharex=True, sharey=True,
                            layout="constrained")
    rows = []
    for r, (ek, en) in enumerate(erosions):
        for c, (sk, sn) in enumerate(starts):
            ax = axs[r, c]
            d = by[(ek, sk)]
            k = W.key(d)
            ax.grid(axis="y", color="#E6E6E6", lw=0.6, zorder=0)
            ax.axvspan(8.5, 14.5, color="#AE017E", alpha=0.08, lw=0, zorder=0)
            ax.axhline(0, color="#6E6E6E", lw=0.6, zorder=1)
            sel = (tx >= lo) & (tx <= hi)
            ax.scatter(tx[sel], ty[sel], color="#9ECAE1", s=4, lw=0, zorder=2)
            ax.plot(gx, gy, color="#08306B", lw=1.5, zorder=5)
            ax.plot(gis, nocoll, color="#A6A6A6", lw=1.0, zorder=4)
            y_reloc = WC.change(H.TOEDOM_RELOC[d.run])
            if y_reloc is not None:
                ax.plot(gis, y_reloc, color=d.colour, lw=1.1, ls=(0, (4, 2)), zorder=6)
            now = round(H.VARIANTS[d.run][1] * 1e6)
            runs = {now: H.RETREAT_DESIGNS[k]}
            runs.update({n: v for (kk, n), v in H.RETREAT_SWEEP.items() if kk == k})
            order = sorted(runs)
            for i, n in enumerate(order):
                y_ret = WC.change(runs[n])
                if y_ret is None:
                    continue
                cal = n == now
                shade = 0.25 + 0.75 * i / max(len(order) - 1, 1)
                col = tuple(1 - shade * (1 - x) for x in mcolors.to_rgb(d.colour))
                ax.plot(gis, y_ret, color=d.colour if cal else col, lw=2.2 if cal else 1.0, zorder=8 if cal else 7,
                        label=("$C_s$ = " + _cs_tex(n) + (" (calibrated)" if cal else "")))
                e = y_ret[fit] - target[fit]
                eb = y_ret[bux] - target[bux]
                rows.append(dict(design=f"{en}, {sn.lower()}", cs=f"{n * 1e-6:.0e}", calibrated=cal,
                                 rmse_gis9_84_m=float(np.sqrt(np.mean(e ** 2))), mean_gis9_84_m=float(e.mean()),
                                 buxton_gis9_14_mean_m=float(eb.mean()),
                                 **{f"GIS{g}_m": float(y_ret[g - 1]) for g in range(9, 15)}))
            ax.legend(loc="lower right", fontsize=6.5, frameon=False, handlelength=1.6)
            ax.text(0.012, 0.965, f"({'abcdef'[r * 2 + c]})", transform=ax.transAxes, ha="left", va="top",
                    fontsize=9, fontweight="bold")
            ax.set_xlim(lo, hi)
            ax.set_ylim(-60, 40)
            ax.set_xticks(range(6, 21, 2) if zoom else range(10, 91, 10))
            ax.tick_params(labelsize=8)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            if r == 0:
                ax.set_title(sn, fontsize=9.5, pad=6)
            if c == 1:
                ax.yaxis.set_label_position("right")
                ax.set_ylabel(en, fontsize=9.5, rotation=270, labelpad=14)
            if r == 2:
                ax.set_xlabel("Model domain (GIS number, south to north)", fontsize=9.5)
    fig.supylabel("Shoreline position change, 1996–2009 (m)", fontsize=9.5)
    handles = [Line2D([], [], color="#08306B", lw=1.5, label="Observed (CoastSat, 7-domain LOWESS)"),
               Line2D([], [], color="#555555", lw=2.2, label="Dune shift as retreat, calibrated $C_s$"),
               Line2D([], [], color="#B0B0B0", lw=1.0, label="Dune shift as retreat, other $C_s$ (lighter = lower)"),
               Line2D([], [], color="#555555", lw=1.1, ls=(0, (4, 2)), label="Design, road moved, dunes left in place"),
               Line2D([], [], color="#A6A6A6", lw=1.0, label="No collision module, dune shift as retreat"),
               Patch(color="#AE017E", alpha=0.18, lw=0, label="NC-12 relocated, 1999 (GIS 9–14)")]
    fig.legend(handles=handles, loc="outside lower center", ncol=3, frameon=False, fontsize=8)
    fig.suptitle("Sensitivity to $C_s$: collision designs with the 1999 dune shift recorded as shoreline retreat"
                 + (", north of Buxton" if zoom else ""), fontsize=11, fontweight="bold")
    out = OUT / ("2d_shift_as_retreat_designs_buxton.png" if zoom else "2d_shift_as_retreat_designs.png")
    S.save(fig, out, close=True)
    S.record_caption(out, (
        "Shoreline position change 1996-2009" + (" north of Buxton (GIS 5-20)" if zoom else "") + ". Rows: how the "
        "collision module erodes the dune; columns: the starting dunes; each design at Cs 1e-6, 5e-6, 3e-5 and its calibrated Cs (bold), lighter for lower Cs. "
        "Solid, the design's colour: the GIS 9-14 dune line moved landward by NC-12's 1999 displacement (20-80 m) after "
        "the 1999 storms and recorded as shoreline retreat (the shoreline and shoreface moved with it). Dashed: at the calibrated Cs, the "
        "same design with NC-12 moved and the dunes left in place. Grey: the dune shift as retreat without the "
        "collision module. Dark blue: CoastSat net change, 7-domain LOWESS, with its transects south of GIS 11. Slope "
        "0.06 storms, groin on, village migration, 20 m road trigger."))
    print(f"wrote {out}")
    return pd.DataFrame(rows)


def main():
    t = draw(zoom=False)
    draw(zoom=True)
    (OUT / "supporting").mkdir(parents=True, exist_ok=True)
    t.round(2).to_csv(OUT / "supporting" / "shift_retreat_designs_fit.csv", index=False)
    pd.set_option("display.width", 220)
    print(t.round(1).to_string(index=False))


if __name__ == "__main__":
    main()
