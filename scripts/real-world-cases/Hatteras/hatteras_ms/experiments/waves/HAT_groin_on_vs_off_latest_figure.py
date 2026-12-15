"""
Whole-island position change, groin off against the two groin layouts still in play at strength 0.75, 1996-2009.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/waves/HAT_groin_on_vs_off_latest_figure.py

Hannah, 2026-12-15: "latest position change plot with and without the groin across the whole island". Saved runs only:
groin off, plain 0.75, and fillet 1/2 1/3 1/6 + loss 0 1/2 1/2 at 0.75 (the two layouts of HAT_groin_2009_test.py).
Hs 3.0, high-angle 0.49, asymmetry 0.55. Unsmoothed: model per domain, CoastSat domain medians.
Writes figures/groin_on_vs_off_latest_0p75.png in the 2026-12-10-wave-grid-on-C experiment.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-15
"""
from __future__ import annotations

import sys
from pathlib import Path

_HAT = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT))
sys.path.insert(0, str(_HAT / "figure_making" / "model_output"))
import numpy as np  # noqa: E402
from matplotlib.collections import PathCollection  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import cascade_pipeline.plotting.net_change_comparison as ncc  # noqa: E402
from cascade_pipeline.shoreline import compute_change_rate  # noqa: E402
from hatteras_paths import WORKSPACE  # noqa: E402
from rerender_run_figures import FLIP_SIGN_MODEL, load_run, run_info_from  # noqa: E402

EXP = WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-10-wave-grid-on-C"
CELL = "Hs3_asym0p55_ahf0p49"
OFF = (EXP / "runs" / "nogroin" / CELL, "#fdc38d", "Groin off")
PLAIN = (EXP / "runs" / "groinspread" / f"{CELL}_g0p75_w1-0-0", "#7b3294", "Groin on, plain (no spread)")
SPREAD = (EXP / "runs" / "groinspread96" / "f0p5-0p333-0p167_l0-0p5-0p5", "#d94801", "Groin on, fillet spread")


def run_dir(d):
    hits = sorted(d.rglob("*_run_metadata.json"))
    assert len(hits) == 1, (d, hits)
    return hits[0].parent


def change(m):
    return np.asarray(compute_change_rate(m, span_years=1, flip_sign=FLIP_SIGN_MODEL), float)


def main():
    off, plain = (change(load_run(run_dir(d))[2]) for d, _, _ in (OFF, PLAIN))
    name, meta, m, _ = load_run(run_dir(SPREAD[0]))
    spread = change(m)
    base = ncc.restyle

    def restyle(fig, ax, subtitle, legend_rows=None):
        model = next(ln for ln in ax.get_lines() if ln.get_color() in ("#ff7f00", "darkorange")
                     or ln.get_label().startswith("CASCADE"))
        x, y = np.asarray(model.get_xdata(), float), np.asarray(model.get_ydata(), float)
        k = next(k for k in range(spread.size - y.size + 1) if np.allclose(spread[k:k + y.size], y, equal_nan=True))
        ax.plot(x, plain[k:k + y.size], color=PLAIN[1], lw=2.2, zorder=model.get_zorder() + 1)
        ax.plot(x, off[k:k + y.size], color=OFF[1], lw=2.4, zorder=model.get_zorder() + 2)
        for c in list(ax.collections):   # the CoastSat transect dots
            if isinstance(c, PathCollection):
                c.remove()
        model.set_color(SPREAD[1])
        old = fig.legends.pop()
        keep = [(h, t.get_text()) for h, t in zip(old.legend_handles, old.get_texts())
                if t.get_text() != "Individual transects" and not t.get_text().startswith("CASCADE")]
        fig.legend(*zip(*keep))
        base(fig, ax, subtitle, legend_rows)
        ax.set_ylim(-130, 100)
        ax.legend(handles=[Line2D([], [], color=c, lw=3, label=lab) for _, c, lab in (OFF, PLAIN, SPREAD)],
                  title="CASCADE, strength 0.75", loc="upper center", bbox_to_anchor=(0.535, 0.995), fontsize=8,
                  title_fontsize=8, framealpha=.95)
        for lab, p in (("off", off), ("plain", plain), ("spread", spread)):
            print(lab, "GIS 1-20:", np.round(p[k:k + 20], 1), "| max diff from off, GIS 21-90:",
                  round(float(np.abs(p[k + 20:k + 90] - off[k + 20:k + 90]).max()), 2))

    ncc.restyle = restyle
    out = EXP / "figures" / "groin_on_vs_off_latest_0p75.png"
    ncc.plot_net_change_comparison(m, run_info_from(meta, name, run_dir(SPREAD[0])), out,
                                   flip_sign=FLIP_SIGN_MODEL, unsmoothed=True)
    print(out)


if __name__ == "__main__":
    main()
