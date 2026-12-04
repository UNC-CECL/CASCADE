"""
Do the best wave combinations hold up with the collision module on? (2026-11-23)

    python scripts/real-world-cases/Hatteras/modules/dune-collision/4-hindcast/3-on-vs-off/HAT_wave_collision_check.py

On the storms at beach slope 0.085, groin off, NC-12 relocated 1999 with the 2001 ridge: the two leading collision
designs (Lower both rows, Cs 2e-6; Face retreat, Cs 1e-5; equal rows) at the current waves and at three wave
combinations from the search, against the same waves without the module and CoastSat. Runs:
HAT_dune_collision.py WAVE_SEARCH_DESIGNS. Scored on GIS 9-84 (GIS 6-8 next to the groin, off here, left out).

Writes (D:, data/wave-climate/slope-0p085/4-search/collision-check/): wave_collision_check_position.png,
supporting/wave_collision_check_fit.csv (caption in CAPTIONS.md).

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd
import HAT_wave_climate_sensitivity as WC

H = WC.H
COMBOS = (None, (4.0, 0.6, 0.5), (4.5, 0.6, 0.5), (4.5, 0.7, 0.6))
DESIGNS = (("lowerboth_equal", "Lower both rows, $C_s$ = 2×10$^{-6}$"),
           ("faceretreat_equal", "Face retreat, $C_s$ = 1×10$^{-5}$"))
COLS = ("#6A3D9A", "#D7301F", "#FC8D59", "#1A9850")


def label(c):
    return ("Current waves (Hs 3.0, asym 0.6, high 0.5)" if c is None
            else f"Hs {c[0]:g}, asym {c[1]:g}, high {c[2]:g}")


def nocoll(c):
    return H.WAVE_SENS_BASE[0.085] if c is None else H.WAVE_SEARCH[c]


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from site_layer import hat_figure_style as S
    S.apply_style()
    out_dir = WC.OUT.parent / "4-search" / "collision-check"
    (out_dir / "supporting").mkdir(parents=True, exist_ok=True)
    gis = np.arange(1, 91)
    gx, gy, tx, ty, _ = WC.coastsat()
    target = np.interp(gis, gx, gy)
    m = (gis >= 9) & (gis <= 84)
    bux = (gis >= 9) & (gis <= 14)

    def fit(y):
        e = y[m] - target[m]
        return float(np.sqrt(np.mean(e ** 2))), float(np.mean(e)), float(np.mean(y[bux] - target[bux]))

    rows = []
    fig, axs = plt.subplots(2, 1, figsize=(S.FIG_W_DOUBLE * 1.35, 7.2), sharex=True, sharey=True,
                            layout="constrained")
    for ax, (key, name) in zip(axs, DESIGNS):
        for a, b in ((0.5, 8.5), (84.5, 90.5)):
            ax.axvspan(a, b, color="0.9", lw=0, zorder=0)
        ax.axhline(0, color="#999999", lw=0.6)
        ax.scatter(tx, ty, color="#9ECAE1", s=4, lw=0, zorder=2)
        ax.plot(gx, gy, color="#08306B", lw=1.6, zorder=5)
        for c, col in zip(COMBOS, COLS):
            y_on = WC.change(H.WAVE_SEARCH_DESIGNS[(key, c)])
            y_off = WC.change(nocoll(c))
            ax.plot(gis, y_off, color=col, lw=0.9, ls=(0, (3, 2)), alpha=0.8, zorder=6)
            ax.plot(gis, y_on, color=col, lw=1.8, zorder=7)
            on, off = fit(y_on), fit(y_off)
            rows.append(dict(design=key, waves=label(c), rmse_on_m=on[0], rmse_off_m=off[0], mean_on_m=on[1],
                             mean_off_m=off[1], buxton_on_m=on[2], buxton_off_m=off[2]))
        ax.set_title(name, loc="left", fontsize=10)
        ax.set_ylabel("Shoreline position change,\n1996–2009 (m)")
        ax.set_xlim(0.5, 90.5)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axs[-1].set_xlabel("Alongshore position (GIS domain, south to north)")
    t = pd.DataFrame(rows).round(2)
    t.to_csv(out_dir / "supporting" / "wave_collision_check_fit.csv", index=False)
    print(t.to_string(index=False))
    handles = [Line2D([], [], color="#08306B", lw=1.6, label="Observed (CoastSat, 7-domain LOWESS)")]
    handles += [Line2D([], [], color=col, lw=1.8, label=label(c)) for c, col in zip(COMBOS, COLS)]
    handles += [Line2D([], [], color="#555555", lw=1.8, label="Collision module on (solid)"),
                Line2D([], [], color="#555555", lw=0.9, ls=(0, (3, 2)), label="Same waves, module off (dashed)")]
    fig.legend(handles=handles, loc="outside lower center", ncol=2, frameon=False, fontsize=8)
    fig.suptitle("Wave combinations with the collision module on, storms at beach slope 0.085", x=0.01, ha="left",
                 fontsize=11, fontweight="bold")
    out = out_dir / "wave_collision_check_position.png"
    S.save(fig, out, close=True)
    S.record_caption(out, (
        "Shoreline position change 1996-2009 with the collision module on (solid) and off (dashed) for the current "
        "waves and three wave combinations from the search, for (a) Lower both rows, Cs 2e-6, and (b) Face retreat, "
        "Cs 1e-5 (equal rows), against CoastSat (dark blue, transects south of GIS 11). Storms at beach slope 0.085, "
        "groin off, NC-12 relocated 1999 with the 2001 ridge. Grey bands: GIS 1-8 (next to the groin, off) and 85-90 "
        "(next to the unsolved end domain); scores in supporting/ are on GIS 9-84."))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
