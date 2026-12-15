"""
Shoreline position change 1996-2009 with and without the 1999 NC-12 relocation, in the standard run figure's style.

    python HAT_road_relocation_position.py

The run figure (net_change_comparison.plot_net_change_comparison, unsmoothed) for the base run (no relocation,
orange), with the road-relocation run added (dark orange), CoastSat as each domain's median of its transects
(blue), no transect dots (Hannah, 2026-12-07). Runs from study experiments/2026-12-07-road-buxton-dune-move
(fab_manual 1996 dunes, collision off, groin on, edgeBE). Writes the study's
figures/3-position/position_change_road_relocation_on_off.png.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-07
"""
from __future__ import annotations

import dataclasses
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
_HAT = next(p for p in HERE.parents if (p / "site_layer").is_dir())
sys.path.insert(0, str(_HAT))
from cascade_pipeline.coastsat_lowess import CoastSatDataset, build_coastsat_series  # noqa: E402
from cascade_pipeline.plotting import net_change_comparison as N  # noqa: E402
from cascade_pipeline.plotting.comparison_style import restyle  # noqa: E402
from cascade_pipeline.plotting.rate_comparison import (DEFAULT_RATE_COMPARISON,  # noqa: E402
                                                       plot_annotated_rate_comparison)
from cascade_pipeline.run_layout import resolve  # noqa: E402
from cascade_pipeline.shoreline import compute_change_rate  # noqa: E402
from site_layer.hat_observed_rates import net_change_dir  # noqa: E402
from site_layer.hatteras_site_config import HATTERAS_ANNOTATIONS, HATTERAS_DOMAINS  # noqa: E402
from hatteras_paths import WORKSPACE  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
STUDY = WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-07-road-buxton-dune-move"
BASE, ROAD = "base", "road_only"
ROAD_C = "#C2410C"                                     # dark orange (the base run keeps the house orange)
HOTSPOT_C = "#e66101"                                  # hot spots: the study-area map's orange (magenta is the road)
HOTSPOT_LS = (0, (4, 2))                               # dashed, as the study-area map (and unlike the model lines)
OUT = STUDY / "figures" / "3-position" / "position_change_road_relocation_on_off.png"
# -----------------------------------------------------------------------------


class _Run:
    """The bits of RunInfo the figure reads."""

    def __init__(self, rd):
        self.run_name, self.start_year, self.end_year = rd.name, 1996, 2009


def run_dir(variant, study=STUDY):
    return sorted((study / "runs" / variant).rglob("*_run_metadata.json"))[0].parent


def position(rd):
    return np.asarray(compute_change_rate(np.load(resolve(rd, "matrix", rd.name)), span_years=1, flip_sign=True),
                      float)


def main(base=None, road=None, out=OUT, labels=("CASCADE, NC-12 left in place (unsmoothed)",
                                                  "CASCADE, NC-12 relocated 1999 (unsmoothed)"),
         title="Modelled and observed shoreline position change, 1996–2009, with and without the 1999 NC-12 "
               "relocation",
         subtitle="Calibration period · full management + groin · source/sink at the end domains only (GIS 1 and "
                  "90) · fab_manual 1996 dunes, collision off", extras=(), base_color=None, road_color=ROAD_C, hotspots=()):
    """Two runs on the standard figure: base in the house orange, road in dark orange. Defaults: this study.
    extras: more runs, (run_dir, label, colour), drawn after the road run; base_color / road_color override the
    two runs' colours; hotspots: (first GIS, last GIS) spans drawn as brackets along the top; road=False draws
    the base run alone (2026-12-08)."""
    base, road = base or run_dir(BASE), (None if road is False else road or run_dir(ROAD))
    run = _Run(base)
    cs_series = build_coastsat_series(
        [CoastSatDataset(label="CoastSat net change (1996–2009)", period_start=1996, rate_col="net_change_m",
                         csv_path=str(net_change_dir(1996, 2009) / "transect_net_change_1996_2009.csv"))],
        active_period_start=1996, lowess_config=N.LOWESS_CONFIG, domains=HATTERAS_DOMAINS)
    obs = None
    for cs in cs_series:
        if cs["active"]:
            obs = N._domain_median(cs)
        for win in cs["windows"]:
            win["smoothed"] = np.full(np.size(win["smoothed"]), np.nan)
    pb = position(base)
    domains = HATTERAS_DOMAINS.for_total(pb.size)
    config = dataclasses.replace(
        DEFAULT_RATE_COMPARISON, quantity="position", publication_text=True, show_features=True,
        plot_domain_means=False, raw_lrr_southern_only=False, plot_raw_lrr=False, smoothing_marker=False,
        observed_label="CoastSat (domain median, unsmoothed)",
        model_label=labels[0], title=title, ylim=(-N.Y_HALF, N.Y_HALF), subtitle=subtitle)
    fig, ax = plot_annotated_rate_comparison(
        pb, cs_series, run, estimator=None, domains=domains,
        annotations=(dataclasses.replace(HATTERAS_ANNOTATIONS, model_color=base_color) if base_color
                     else HATTERAS_ANNOTATIONS),
        lowess_config=N.LOWESS_CONFIG, config=config, save_path=None, show=False, change_rate_raw=None)
    gis = np.arange(domains.first_gis_id, domains.first_gis_id + domains.num_real_domains)
    if road is not None:
        ax.plot(gis, position(road)[domains.start_real_index:domains.end_real_index], color=road_color, lw=1.8,
                zorder=7)
    for rd, _lab, col in extras:
        ax.plot(gis, position(rd)[domains.start_real_index:domains.end_real_index], color=col, lw=1.8, zorder=8)
    blue = config.window_colors.get(max(N.LOWESS_CONFIG.window_domains), config.window_color_default)
    mx, my = obs
    ax.fill_between(mx, my, 0, where=(my < 0), alpha=0.14, color=blue, interpolate=True, lw=0)
    ax.fill_between(mx, my, 0, where=(my >= 0), alpha=0.10, color=blue, interpolate=True, lw=0)
    ax.plot(mx, my, color=blue, lw=config.window_styles[0][0], zorder=5)
    for lo, hi in hotspots:  # NCDOT erosion hot spots (NCDOT 2021 hot-spot maps; 4-mgmt-forcing/ncdot_hotspots):
        y0 = N.Y_HALF * 0.96  # a bracket along the top of the axes, ends down
        ax.plot([lo - .5, lo - .5, hi + .5, hi + .5], [y0 - 5, y0, y0, y0 - 5], color=HOTSPOT_C, lw=2.4,
                ls=HOTSPOT_LS, zorder=9, dash_capstyle="butt")
    # the road run into the legend, after the base run
    old = fig.legends.pop()
    entries = list(zip(old.legend_handles, (t.get_text() for t in old.get_texts())))
    if hotspots:
        entries.append((Line2D([0], [0], color=HOTSPOT_C, lw=2.4, ls=HOTSPOT_LS), "NCDOT erosion hot spot"))
    if road is not None:
        entries.insert(1, (Line2D([0], [0], color=road_color, lw=1.8), labels[1]))
    for i, (_rd, lab, col) in enumerate(extras):
        entries.insert(1 + (road is not None) + i, (Line2D([0], [0], color=col, lw=1.8), lab))
    fig.legend(*zip(*entries), loc="outside lower center", frameon=False)
    restyle(fig, ax, config.subtitle)
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close("all")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
