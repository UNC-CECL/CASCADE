"""
Three ways to represent the 1999 dune move with the NC-12 relocation (2026-11-24, for Laura).

    python scripts/real-world-cases/Hatteras/input_prep/4-mgmt-forcings/road_relocation/dune_move_tests/HAT_dune_move_tests.py

(1) road relocated only, dunes left in place; (2) the GIS 9-14 dune line shifted landward by the road's displacement
after the 1999 storms and recorded as shoreline retreat; (3) the old GIS 10-12 dunes lowered to their post-Dennis 1999
lidar height after the 1999 storms and a 20 m ridge built in front of the road at the start of 2001. No collision
module, slope 0.06 storms, groin on. Two figures: north of Buxton (GIS 6-17) and island-wide.

Writes (D:, dune-collision/4-hindcast/meetings/2026-11-24-laura-questions/): 2e_three_tests_position_buxton.png,
2f_three_tests_position_island.png (captions in CAPTIONS.md).

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
"""
import sys
from pathlib import Path

_HAT_DIR = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT_DIR / "modules" / "dune-collision" / "4-hindcast" / "3-on-vs-off"))  # collision helpers

import numpy as np
import HAT_wave_climate_sensitivity as WC
import HAT_collision_on_off_position as P

H = WC.H
OUT = Path(H.PROJECT_ROOT) / "output" / "modules" / "dune-collision" / "4-hindcast" / "meetings" / "2026-11-24-laura-questions"
TESTS = (("cal_step2_growth_noscrape_vdefault_reloc", "(1) Road relocated, dunes left in place", "#D7301F", 2.0, "-"),
         ("cal_step2_growth_noscrape_vdefault_reloc_shift14_retreat",
          "(2) Dunes shifted, shoreline moved back with them", "#F28E2B", 2.4, "-"),
         ("cal_step2_growth_noscrape_vdefault_reloc_flat_ridge",
          "(3) Old dune lowered to post-Dennis height, new ridge built behind it", "#1A9850", 2.4, "-"))
CAPTION = ("No collision module, slope 0.06 storms, groin on; NC-12 moved 20-80 m landward at GIS 9-14 in 1999 in all "
           "three. (1) Dunes left in place (red). (2) The GIS 9-14 dune line moved landward by the road's "
           "displacement after the 1999 storms, rebuilt at the 2004 lidar crest, and the move recorded as shoreline "
           "retreat: the shoreline and shoreface moved landward with it, the back-barrier left in place (orange; "
           "run cal_step2_growth_noscrape_vdefault_reloc_shift14_retreat). (3) No shift: the GIS 10-12 dunes lowered to "
           "their post-Dennis 1999 lidar crest after the 1999 storms and a 20 m ridge raised just seaward of the road at "
           "the start of 2001 to the 2004 lidar crest; the shoreline retreats only through the model's own response "
           "(green; run cal_step2_growth_noscrape_vdefault_reloc_flat_ridge).")


def buxton():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from site_layer import hat_figure_style as S
    S.apply_style()
    lo, hi = 5.5, 17.5
    gis = np.arange(1, 91)
    m = (gis >= lo) & (gis <= hi)
    gx, gy, tx, ty, _ = WC.coastsat()
    fig, ax = plt.subplots(figsize=(S.FIG_W_DOUBLE, 4.4), layout="constrained")
    ax.axvspan(8.5, 14.5, color="#AE017E", alpha=0.07, lw=0, zorder=0)
    ax.text(11.5, 4, "NC-12 relocated 1999", ha="center", va="bottom", fontsize=8, color="#AE017E")
    ax.axhline(0, color="#999999", lw=0.6, zorder=1)
    sel = (tx >= lo) & (tx <= hi)
    ax.scatter(tx[sel], ty[sel], color="#9ECAE1", s=8, lw=0, zorder=2, label="CoastSat transects")
    gm = (gx >= lo) & (gx <= hi)
    ax.plot(gx[gm], gy[gm], color="#08306B", lw=2.0, zorder=5, label="Observed (CoastSat, 7-domain LOWESS)")
    for z, (run, label, col, lw, ls) in enumerate(TESTS):
        y = WC.change(run)
        ax.plot(gis[m], y[m], color=col, lw=lw, ls=ls, zorder=6 + z, label=label)
    ax.set_xlim(lo, hi)
    ax.set_xticks(range(6, 18))
    ax.set_ylim(-60, 15)
    ax.set_xlabel("Model domain (GIS number, south to north)")
    ax.set_ylabel("Shoreline position change, 1996–2009 (m)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.set_title("Three ways to represent the 1999 dune move, north of Buxton", loc="left", fontsize=10,
                 fontweight="bold")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside lower center", ncol=2, frameon=False, fontsize=7.5)
    out = OUT / "2e_three_tests_position_buxton.png"
    S.save(fig, out, close=True)
    S.record_caption(out, "Shoreline position change 1996-2009 north of Buxton (GIS 6-17). " + CAPTION
                     + " Dark blue: CoastSat net change, 7-domain LOWESS, with its transects.")
    print(f"wrote {out}")


def island():
    o, *_ = P.figure(1996, 2009, "HAT_dune_collision", TESTS,
                     "Shoreline position change island-wide, three ways to represent the 1999 dune move, 1996–2009",
                     str(OUT / "2f_three_tests_position_island.png"), CAPTION)
    print(f"wrote {o}")


if __name__ == "__main__":
    buxton()
    island()
