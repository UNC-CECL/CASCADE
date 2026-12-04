"""
Why the observed target is smoothed the way it is: LOWESS on transects, 7-domain window.

    python scripts/figure_making/pipeline/6-scr-smooth/smoothing_choice_figures.py

Draws two of input_prep/6-scr-smooth/lowess_method_comparison.py's figures, on the two
hindcast windows (1996-2009, 2009-2025), with its own functions: the window comparison
(5, 7, 10 domains) and transect-based against domain-averaged LOWESS. Writes to
output/figures/3-model-inputs/6-scr-smooth/; the full set stays in
data/hatteras_init/6-scr-smooth/method_comparison/. Details: scripts/figure_making/pipeline/README.md.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-04
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

# --- CONFIG ------------------------------------------------------------------
# Hatteras/ holds the scripts; data/ and output/ live in the workspace on D: (hatteras_paths)
_HAT_DIR = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
for _p in (_HAT_DIR, _HAT_DIR / "input_prep" / "6-scr-smooth"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
import lowess_method_comparison as L  # noqa: E402
from site_layer.hat_figure_style import figure_dir  # noqa: E402

OUT = figure_dir("inputs", "6-scr-smooth")
# -----------------------------------------------------------------------------


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t1 = L.smooth_transect_df(L.load_transect_csv(L.TRANSECT_CSV_P1, L.LABEL_1))
    t2 = L.smooth_transect_df(L.load_transect_csv(L.TRANSECT_CSV_P2, L.LABEL_2))
    da1 = L.smooth_domain_df(L.load_domain_csv(L.DOMAIN_CSV_P1, L.LABEL_1))
    da2 = L.smooth_domain_df(L.load_domain_csv(L.DOMAIN_CSV_P2, L.LABEL_2))
    L.plot_transect_windows_domain_space(t1, t2, str(OUT / "smoothing_window_comparison.png"))
    L.plot_method_comparison(t1, t2, da1, da2, str(OUT / "smoothing_transect_vs_domain.png"))


if __name__ == "__main__":
    main()
