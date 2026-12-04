"""
Why the 1999 dune shift cannot be booked as shoreline retreat (2026-11-24, for Laura's questions).

    python scripts/real-world-cases/Hatteras/input_prep/4-mgmt-forcings/road_relocation/dune_move_tests/HAT_shift_vs_observed.py

Per relocated domain (GIS 9-14): the landward move of NC-12 in 1999 (HATTERAS_ROAD_EVENTS), which is the step the
shoreline would take if the dune shift were recorded as shoreline retreat, against CoastSat's observed shoreline
change over the whole 1996-2009 period (median of the domain's transects, with their range).

Writes (D:, dune-collision/4-hindcast/meetings/2026-11-24-laura-questions/): 2_shift_vs_observed.png (caption in
CAPTIONS.md).

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
"""
import sys
from pathlib import Path

_HAT_DIR = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT_DIR))

import numpy as np
import pandas as pd
from hatteras_paths import WORKSPACE

OUT = WORKSPACE / "output" / "modules" / "dune-collision" / "4-hindcast" / "meetings" / "2026-11-24-laura-questions"


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from site_layer import hat_figure_style as S
    from site_layer.hat_observed_rates import net_change_dir
    from site_layer.hatteras_site_config import HATTERAS_ROAD_EVENTS
    S.apply_style()
    shift = next(e for e in HATTERAS_ROAD_EVENTS if getattr(e, "year", None) == 1999).displacement_m
    tn = pd.read_csv(net_change_dir(1996, 2009) / "transect_net_change_1996_2009.csv")
    obs = tn.groupby("domain_number").net_change_m.agg(["median", "min", "max"])
    gis = sorted(shift)
    x = np.arange(len(gis))
    fig, ax = plt.subplots(figsize=(S.FIG_W_DOUBLE, 4.0),
                           layout="constrained")
    w = 0.38
    ax.bar(x - w / 2, [-shift[g] for g in gis], w, color="#AE017E", alpha=0.85,
           label="Dune shift recorded as shoreline retreat\n(= NC-12 move in 1999)")
    med = np.array([obs.loc[g, "median"] for g in gis])
    lo = med - np.array([obs.loc[g, "min"] for g in gis])
    hi = np.array([obs.loc[g, "max"] for g in gis]) - med
    ax.bar(x + w / 2, med, w, color="#2166AC", label="Observed shoreline change, 1996–2009\n(CoastSat, domain median)")
    ax.errorbar(x + w / 2, med, yerr=[lo, hi], fmt="none", ecolor="#08306B", capsize=3, lw=1,
                label="Range of transects")
    for xi, g in zip(x, gis):
        ax.text(xi - w / 2, -shift[g] - 2, f"{shift[g]:.0f}", ha="center", va="top", fontsize=8, color="#AE017E")
    ax.axhline(0, color="#444444", lw=0.8)
    ax.set_xticks(x, [f"{g}" for g in gis])
    ax.set_xlabel("Model domain (GIS number, south to north)")
    ax.set_ylabel("Shoreline change (m)")
    ax.set_ylim(-95, 5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.legend(*ax.get_legend_handles_labels(), loc="outside lower center", ncol=3, frameon=False, fontsize=7.5)
    ax.set_title("A one-time shoreline step the size of the road move exceeds what was observed",
                 loc="left", fontsize=9.5, fontweight="bold")
    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / "2_shift_vs_observed.png"
    S.save(fig, out, close=True)
    S.record_caption(out, (
        "For each relocated model domain (GIS 9-14), the distance NC-12 was moved landward in 1999 (purple; the step "
        "the shoreline would take in 2000 if the dune shift were booked as shoreline retreat) against the shoreline "
        "change CoastSat observed over the whole of 1996-2009 (blue: median of the domain's transects; whiskers: their "
        "range). In GIS 10-13 the shift alone exceeds the observed change, before any storm erosion; CoastSat also "
        "shows no step around 2000."))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
