"""
The standard position-change figure (shoreline_position_change_unsmoothed.png) for the new base on the climb-rule
C1/C2, with the old C1/C2 run drawn on top, 1996-2009.

    python scripts/real-world-cases/Hatteras/input_prep/13-barrier3d-parameters/1-dune-loss-c1c2/3-model-tests/HAT_c1c2_climb_position_overlay.py

Hannah, 2026-12-11: "use the new values and rerun the base, and then show me the position change plot comparing the
old and new values". New: 2026-12-11-crest-band-sensitivity/runs/base_climb (C1 25.1, C2 3.97). Old:
2026-12-10-growth-on-C/runs/r0.03-0.05 (C1 23.1, C2 1.25), the same settings and growth (0.03-0.05) otherwise.
Same method as HAT_c1c2_position_change_overlay.py. Writes 2026-12-11-crest-band-sensitivity/figures/
position_change_climb_vs_old_C_1996.png.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-11
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import numpy as np  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import HAT_c1c2_validation_scores as V  # noqa: E402

_HAT = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT / "figure_making" / "model_output"))
import rerender_run_figures as R  # noqa: E402

EXP = V.ST.parent
NEW = EXP / "2026-12-11-crest-band-sensitivity" / "runs" / "base_climb"
OLD = EXP / "2026-12-10-growth-on-C" / "runs" / "r0.03-0.05"
OUT = EXP / "2026-12-11-crest-band-sensitivity" / "figures" / "position_change_climb_vs_old_C_1996.png"
NEW_LAB, OLD_LAB = "CASCADE, new C1 25.1, C2 3.97 (climb crests)", "CASCADE, old C1 23.1, C2 1.25"
# -----------------------------------------------------------------------------


def run_dir(folder):
    return sorted(Path(folder).rglob("*_run_metadata.json"))[0].parent


def draw(new, old, out, new_lab, old_lab, start=1996, words=("new", "old")):
    """The run `new`'s standard position-change figure with the run `old` drawn on top, written to `out`."""
    n_dir, o_dir = run_dir(new), run_dir(old)
    n_name, n_meta, n_shore, _ = R.load_run(n_dir)
    _, _, o_shore, _ = R.load_run(o_dir)
    run = R.run_info_from(n_meta, n_name, n_dir)
    n_pos = np.asarray(R.compute_change_rate(n_shore, span_years=1, flip_sign=R.FLIP_SIGN_MODEL), float)
    o_pos = np.asarray(R.compute_change_rate(o_shore, span_years=1, flip_sign=R.FLIP_SIGN_MODEL), float)
    dom = R.HATTERAS_DOMAINS.for_total(len(n_pos))
    gis_x = np.arange(len(n_pos)) - dom.start_real_index + 1.0
    obs = V.coastsat(start)
    island = (gis_x >= 1) & (gis_x <= 90)

    def rmse(p):
        return np.sqrt(np.nanmean([(p[int(np.searchsorted(gis_x, g))] - obs[g]) ** 2 for g in range(1, 91) if g in obs]))

    real_save = Figure.savefig

    def save_with_old(fig, path, *a, **k):
        if Path(str(path)) == out:
            ax = fig.axes[0]
            model = None
            for ln in ax.get_lines():
                y, x = np.asarray(ln.get_ydata(), float), np.asarray(ln.get_xdata(), float)
                if len(y) < 40 or not np.isfinite(y).any():
                    continue
                idx = np.searchsorted(gis_x, x)
                if (idx < len(n_pos)).all() and np.allclose(y, n_pos[idx], equal_nan=True, atol=1e-6):
                    model = ln
                    break
            if model is not None and not getattr(ax, "_old_added", False):
                ax._old_added = True
                o_on = o_pos[np.searchsorted(gis_x, np.asarray(model.get_xdata(), float))]
                ax.plot(model.get_xdata(), o_on, ls=(0, (2, 1.5)), color="0.2", lw=1.8, zorder=model.get_zorder() - .1)
                ax.text(.54, .97, f"RMSE vs CoastSat (domain medians): {words[0]} {rmse(n_pos):.1f} m, {words[1]} {rmse(o_pos):.1f} m;"
                        f" largest difference {np.nanmax(np.abs(n_pos - o_pos)[island]):.1f} m (D1-90)", transform=ax.transAxes,
                        ha="center", va="top", fontsize=9, bbox=dict(fc="white", ec="0.7", alpha=.9), zorder=30)
                for leg in fig.legends:
                    labs = [t.get_text() for t in leg.get_texts()]
                    if not any(lb.startswith("CASCADE") for lb in labs):
                        continue
                    hs = list(leg.legend_handles)
                    labs = [new_lab if lb.startswith("CASCADE") else lb for lb in labs]
                    hs.insert(1, Line2D([], [], ls=(0, (2, 1.5)), color="0.2", lw=1.8))
                    labs.insert(1, old_lab)
                    bb = leg.get_bbox_to_anchor().transformed(fig.transFigure.inverted()).bounds
                    kw = dict(loc=leg._loc, bbox_to_anchor=bb, bbox_transform=fig.transFigure,
                              ncol=getattr(leg, "_ncols", 1), frameon=leg.get_frame_on(),
                              fontsize=leg.get_texts()[0].get_fontsize())
                    title = leg.get_title().get_text()
                    leg.remove()
                    nl = fig.legend(hs, labs, title=title or None, **kw)
                    if title:
                        nl.get_title().set_fontweight("bold")
                    break
        return real_save(fig, path, *a, **k)

    out.parent.mkdir(parents=True, exist_ok=True)
    Figure.savefig = save_with_old
    try:
        R.plot_net_change_comparison(n_shore, run, out, wave_climate=run.wave_climate, flip_sign=R.FLIP_SIGN_MODEL,
                                     unsmoothed=True)
    finally:
        Figure.savefig = real_save
    d = np.where(island, n_pos - o_pos, np.nan)
    ok = np.isfinite(d)
    top = np.argsort(-np.abs(np.where(ok, d, 0)))[:5]
    print(f"RMSE vs CoastSat: {words[0]} {rmse(n_pos):.2f} m, {words[1]} {rmse(o_pos):.2f} m")
    print(f"{words[0]} - {words[1]}: mean {np.nanmean(d):+.2f} m, mean |d| {np.nanmean(np.abs(d)):.2f} m; largest at GIS "
          + ", ".join(f"{gis_x[i]:.0f} ({d[i]:+.1f})" for i in top))
    print(out)


def main():
    draw(NEW, OLD, OUT, NEW_LAB, OLD_LAB)


if __name__ == "__main__":
    main()
