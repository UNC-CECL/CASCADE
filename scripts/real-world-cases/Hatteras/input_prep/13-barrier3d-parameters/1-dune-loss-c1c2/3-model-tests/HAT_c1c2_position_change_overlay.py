"""
The run's standard position-change figure (shoreline_position_change_unsmoothed.png) for C, with the default C1/C2 run
drawn on top: both periods.

    python scripts/real-world-cases/Hatteras/input_prep/13-barrier3d-parameters/1-dune-loss-c1c2/3-model-tests/HAT_c1c2_position_change_overlay.py

Hannah, 2026-12-10: "I wanted them plotted on top of each other in the standard position change style after a run".
Draws C with plot_net_change_comparison(unsmoothed=True) exactly as the runner does, then adds the default run's
per-domain change on the same x positions before the figure is saved. Runs as HAT_c1c2_A_vs_C_figure.RUNS.
Writes c1c2-validation/figures/position_change_C_vs_default_<period>.png.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-10
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import HAT_c1c2_A_vs_C_figure as F  # noqa: E402

_HAT = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT / "figure_making" / "model_output"))
import rerender_run_figures as R  # noqa: E402

V = F.V
GIS_X = None
# -----------------------------------------------------------------------------


def run_dir(folder):
    return sorted(Path(folder).rglob("*_run_metadata.json"))[0].parent


def draw(start):
    c_dir, d_dir = run_dir(F.RUNS[start]["C"][0]), run_dir(F.RUNS[start]["default"][0])
    c_name, c_meta, c_shore, _ = R.load_run(c_dir)
    _, _, d_shore, _ = R.load_run(d_dir)
    run = R.run_info_from(c_meta, c_name, c_dir)
    c_pos = np.asarray(R.compute_change_rate(c_shore, span_years=1, flip_sign=R.FLIP_SIGN_MODEL), float)
    d_pos = np.asarray(R.compute_change_rate(d_shore, span_years=1, flip_sign=R.FLIP_SIGN_MODEL), float)
    global GIS_X
    dom = R.HATTERAS_DOMAINS.for_total(len(c_pos))
    GIS_X = np.arange(len(c_pos)) - dom.start_real_index + 1.0     # pad index -> GIS number
    out = V.ST / "figures" / f"position_change_C_vs_default_{start}.png"
    real_save = Figure.savefig

    def save_with_default(fig, path, *a, **k):
        if Path(str(path)) == out:
            ax = fig.axes[0]
            model = None
            for ln in ax.get_lines():       # the model line: its values are C's per-domain change (any subset)
                y = np.asarray(ln.get_ydata(), float)
                x = np.asarray(ln.get_xdata(), float)
                if len(y) < 40 or not np.isfinite(y).any():
                    continue
                idx = np.searchsorted(GIS_X, x)
                if (idx < len(c_pos)).all() and np.allclose(y, c_pos[idx], equal_nan=True, atol=1e-6):
                    model = ln
                    break
            if model is None:               # the first of the two saves, before the model line: leave it
                return real_save(fig, path, *a, **k)
            d_on = d_pos[np.searchsorted(GIS_X, np.asarray(model.get_xdata(), float))]
            if not getattr(ax, "_default_added", False):
                ax._default_added = True
                ax.plot(model.get_xdata(), d_on, ls=(0, (2, 1.5)), color="0.2", lw=1.8,
                        zorder=model.get_zorder() - .1)
                obs = V.coastsat(start)
                rm = lambda p: np.sqrt(np.nanmean([(p[int(np.searchsorted(GIS_X, g))] - obs[g]) ** 2  # noqa: E731
                                                   for g in range(1, 91) if g in obs]))
                ax.text(.54, .97, f"RMSE vs CoastSat (domain medians): rule C {rm(c_pos):.1f} m, "
                        f"default {rm(d_pos):.1f} m", transform=ax.transAxes, ha="center", va="top", fontsize=9,
                        bbox=dict(fc="white", ec="0.7", alpha=.9), zorder=30)
                for leg in fig.legends:          # the figure's own "Data" legend: rename the model, add the default
                    labs = [t.get_text() for t in leg.get_texts()]
                    if not any(l.startswith("CASCADE") for l in labs):
                        continue
                    hs = list(leg.legend_handles)
                    labs = ["CASCADE, rule C (23.1, 1.25)" if l.startswith("CASCADE") else l for l in labs]
                    hs.insert(1, Line2D([], [], ls=(0, (2, 1.5)), color="0.2", lw=1.8))
                    labs.insert(1, "CASCADE, Barrier3D default (8.8, 4.6)")
                    bb = leg.get_bbox_to_anchor().transformed(fig.transFigure.inverted()).bounds
                    kw = dict(loc=leg._loc, bbox_to_anchor=bb, bbox_transform=fig.transFigure, ncol=getattr(leg, "_ncols", 1),
                              frameon=leg.get_frame_on(), fontsize=leg.get_texts()[0].get_fontsize())
                    title = leg.get_title().get_text()
                    leg.remove()
                    nl = fig.legend(hs, labs, title=title or None, **kw)
                    if title:
                        nl.get_title().set_fontweight("bold")
                    break
        return real_save(fig, path, *a, **k)

    Figure.savefig = save_with_default
    try:
        R.plot_net_change_comparison(c_shore, run, out, wave_climate=run.wave_climate, flip_sign=R.FLIP_SIGN_MODEL,
                                     unsmoothed=True)
    finally:
        Figure.savefig = real_save
    print(out)
    return out


def main():
    (V.ST / "figures").mkdir(parents=True, exist_ok=True)
    for s in (1996, 2009):
        draw(s)


if __name__ == "__main__":
    main()
