"""
Position change if the 1999 dune shift were recorded as shoreline retreat (2026-11-24, for Laura's questions).

    python scripts/real-world-cases/Hatteras/input_prep/4-mgmt-forcings/road_relocation/dune_move_tests/HAT_shift_as_retreat_position.py

The run cal_step2_growth_noscrape_vdefault_reloc_shift14 moved the dune line at GIS 9-14 landward by the road's 1999
displacement and kept the shoreline in place (the moved width became beach). Recording the shift as shoreline retreat
instead moves the shoreline by that displacement in 2000; drawn here as that run's 1996-2009 change minus the
displacement (computed, not a model run). Against the road moved with the dunes left in place, the shift run itself
and CoastSat.

Writes (D:, dune-collision/4-hindcast/meetings/2026-11-24-laura-questions/): 2b_shift_as_retreat_position.png
(caption in CAPTIONS.md).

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

H = WC.H
OUT = (Path(H.PROJECT_ROOT) / "output" / "modules" / "dune-collision" / "4-hindcast" / "meetings" / "2026-11-24-laura-questions")
SHIFT_RUN = "cal_step2_growth_noscrape_vdefault_reloc_shift14"
RELOC_RUN = "cal_step2_growth_noscrape_vdefault_reloc"
RETREAT_RUN = "cal_step2_growth_noscrape_vdefault_reloc_shift14_retreat"   # the shift recorded as retreat, a model run
LO, HI = 5.5, 17.5


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from site_layer import hat_figure_style as S
    from site_layer.hatteras_site_config import HATTERAS_ROAD_EVENTS
    S.apply_style()
    disp = next(e for e in HATTERAS_ROAD_EVENTS if getattr(e, "year", None) == 1999).displacement_m
    gis = np.arange(1, 91)
    gx, gy, tx, ty, _ = WC.coastsat()
    shift = WC.change(SHIFT_RUN)
    reloc = WC.change(RELOC_RUN)
    step = np.array([disp.get(g, 0.0) for g in gis])
    as_retreat = shift - step
    retreat = WC.change(RETREAT_RUN)
    m = (gis >= LO) & (gis <= HI)

    fig, ax = plt.subplots(figsize=(S.FIG_W_DOUBLE, 4.2), layout="constrained")
    ax.axvspan(8.5, 14.5, color="#AE017E", alpha=0.07, lw=0, zorder=0)
    ax.text(11.5, 4, "NC-12 relocated 1999", ha="center", va="bottom", fontsize=8, color="#AE017E")
    ax.axhline(0, color="#999999", lw=0.6, zorder=1)
    sel = (tx >= LO) & (tx <= HI)
    ax.scatter(tx[sel], ty[sel], color="#9ECAE1", s=8, lw=0, zorder=2, label="CoastSat transects")
    gm = (gx >= LO) & (gx <= HI)
    ax.plot(gx[gm], gy[gm], color="#08306B", lw=2.0, zorder=5, label="Observed (CoastSat, 7-domain LOWESS)")
    ax.plot(gis[m], reloc[m], color="#F28E2B", lw=1.6, ls=(0, (4, 2)), zorder=6,
            label="Model: road moved, dunes left in place")
    ax.plot(gis[m], retreat[m], color="#F28E2B", lw=2.4, zorder=8,
            label="Model: dune shift recorded as shoreline retreat")
    ax.set_xlim(LO, HI)
    ax.set_xticks(range(6, 18))
    ax.set_ylim(-100, 15)
    ax.set_xlabel("Model domain (GIS number, south to north)")
    ax.set_ylabel("Shoreline position change, 1996–2009 (m)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.set_title("Recording the dune shift as shoreline retreat overshoots the observed change",
                 loc="left", fontsize=10, fontweight="bold")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside lower center", ncol=2, frameon=False, fontsize=7.5)
    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / "2b_shift_as_retreat_position.png"
    S.save(fig, out, close=True)
    S.record_caption(out, (
        "Shoreline position change 1996-2009 north of Buxton (GIS 6-17). Orange dashed: model run with NC-12 moved "
        "landward in 1999 at GIS 9-14 and the dunes left in place. Orange solid: model run with the dune line also moved "
        "landward by the road's displacement after the 1999 storms and the move recorded as shoreline retreat: the "
        "shoreline and shoreface moved landward with it (20, 50, 80, 70, 50, 20 m at GIS 9-14), the back-barrier left "
        "in place (run cal_step2_growth_noscrape_vdefault_reloc_shift14_retreat). Dark blue: CoastSat net change, "
        "7-domain LOWESS, with its "
        "transects. No collision module, slope 0.06 storms, groin on."))
    print(f"wrote {out}")
    for g in range(9, 15):
        i = g - 1
        print(g, f"shift {shift[i]:.1f}  estimate {as_retreat[i]:.1f}  model run {retreat[i]:.1f}  "
                 f"CoastSat LOWESS {np.interp(g, gx, gy):.1f}")


if __name__ == "__main__":
    main()
