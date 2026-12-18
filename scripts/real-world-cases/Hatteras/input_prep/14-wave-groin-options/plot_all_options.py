"""1996-2009 position change of every wave climate with a groin fitted to it, against CoastSat."""
import sys, dataclasses
from pathlib import Path
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())))
from hatteras_paths import WORKSPACE
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, pandas as pd, numpy as np
from cascade_pipeline.annotations import add_geographic_annotations
from site_layer.hat_figure_style import apply_style
from site_layer.hatteras_site_config import HATTERAS_ANNOTATIONS
ST = WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-15-new-base"   # the study's runs and tables
b = pd.read_csv(ST / "tables/position_by_domain.csv").set_index("gis")
r = pd.read_csv(ST.parent / "2026-12-16-groin-refit-0p60-0p49/tables/final_position_by_domain.csv").set_index("gis")
assert np.allclose(b.coastsat, r["1996-2009 obs"], atol=.01) and np.allclose(b.base_new, r["1996-2009 Current default (0.55 / 0.49, groin 0.80)"], atol=.1)  # two runs of the same settings, <0.1 m apart near the groin
obs = b.coastsat
runs = [  # series, colour, line style, label
    (b.base_climb, "#4a90d9", "-", "A (long-running base): asymmetry 0.60, high-angle 0.50, groin 0.16"),
    (r["1996-2009 0.60 / 0.49, refit groin 0.20"], "#5e4fb0", "-", "B: asymmetry 0.60, high-angle 0.49, groin 0.20"),
    (b.base_new, "#3b0a57", "-", "C (current default): asymmetry 0.55, high-angle 0.49, groin 0.80"),
]
rm = lambda s, lo=1, hi=90: np.sqrt(((s - obs).loc[lo:hi] ** 2).mean())
apply_style()
fig, ax = plt.subplots(figsize=(13, 6.6), layout="constrained")
add_geographic_annotations(ax, dataclasses.replace(HATTERAS_ANNOTATIONS, groin_label_y=.03, groin_label_side="left"))
ax.axhline(0, color=".5", lw=.8, ls="--")
ax.plot(obs.index, obs, color=".55", lw=1.6, marker="o", ms=2.5, label="CoastSat (observed)")
for s, c, ls, lab in runs:
    ax.plot(s.index, s, color=c, lw=2.1, ls=ls, label=lab)
    print(lab, round(rm(s), 1), round(rm(s, 1, 8), 1), round(s.loc[27:30].mean()), round(s.loc[34:37].mean()))
Y = 100  # same symmetric limit in both periods (plot_all_options_2009.py); only 2009-2025 GIS 1 goes past it
assert max(obs.abs().max(), *(s.abs().max() for s, *_ in runs)) < Y
ax.set(xlim=(.5, 90.5), ylim=(-Y, Y), yticks=range(-Y, Y + 1, 25), xlabel="Domain (south to north)", ylabel="Shoreline position change (m)\n+ seaward, − landward")
ax.set_title("1996–2009 (calibration)", loc="left", fontsize=13, fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
h, l = ax.get_legend_handles_labels(); k = list(range(1, len(h))) + [0]   # A, B, C, then CoastSat
fig.legend([h[i] for i in k], [l[i] for i in k], loc="outside lower center", ncol=2, frameon=False, fontsize=10.5,
           title="Darker = more diffusive (A to C)", title_fontsize=10.5)
fig.savefig((WORKSPACE / "data" / "hatteras_init" / "14-wave-groin-options" / "position_change_ABC_1996_2009_calibration.png"), dpi=200, facecolor="white")
