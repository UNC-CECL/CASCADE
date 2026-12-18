"""2009-2025 with each option's weaker 2009 groin left on through 2025 (runs/weak_groin_on_2025), beside the same strength
off from 2017 (runs/groin_2009_fit). Same style as the labelled plots."""
import sys, dataclasses, json
from pathlib import Path
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())))
from hatteras_paths import WORKSPACE
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, pandas as pd, numpy as np
from cascade_pipeline.annotations import add_geographic_annotations
from site_layer.hat_figure_style import apply_style
from site_layer.hatteras_site_config import HATTERAS_ANNOTATIONS, HATTERAS_DOMAINS
ST = WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-15-new-base"   # the study's runs and tables
E = ST.parent
d = pd.read_csv(E / "2026-12-15-waves-0p60-0p495/tables/position_change_by_domain.csv", index_col=0)
OBS = {y: d[f"2009-{y} CoastSat"] for y in (2016, 2025)}


def load(p, asym, ahf, g, end):
    f = next(p.rglob("*_run_metadata.json")); m = json.loads(f.read_text(encoding="utf-8"))
    w, gr = m["wave climate"], m["groin"]
    assert (w["wave_asymmetry"], w["wave_angle_high_frac"]) == (asym, ahf) and gr["strength_history"] == [[1969, g], [end, 0.0]], (p, w, gr)
    x = np.load(next(f.parent.glob("*_shoreline_matrix.npy"))); dm = HATTERAS_DOMAINS.for_total(x.shape[1])
    return {y: pd.Series(-(x[y - 2009] - x[0])[dm.start_real_index:dm.end_real_index], index=range(1, 91)) for y in (2016, 2025)}


OPT = [  # folder name, asym, ahf, strength, colour, label
    ("old_waves", .6, .5, .04, "#4a90d9", "A (long-running base): asymmetry 0.60, high-angle 0.50"),
    ("A_0p49", .6, .49, .10, "#5e4fb0", "B: asymmetry 0.60, high-angle 0.49"),
    ("current_default", .55, .49, .40, "#3b0a57", "C (current default): asymmetry 0.55, high-angle 0.49"),
]
on, off = {}, {}
for n, asym, ahf, g, c, lab in OPT:
    tag = f"{n}_g{g:g}".replace(".", "p")
    on[n] = load(ST / f"runs/weak_groin_on_2025/{tag}", asym, ahf, g, 2026)
    off[n] = load(ST / f"runs/groin_2009_fit/{tag}", asym, ahf, g, 2017)
obs = OBS[2025]; rm = lambda s, lo=1, hi=90: float(np.sqrt(((s - obs).loc[lo:hi] ** 2).mean()))
rows = []
for n, *_, g, c, lab in OPT:
    for k, r in (("off from 2017", off[n]), ("on to 2025", on[n])):
        s = r[2025]
        rows.append(dict(option=lab[0], strength=g, groin=k, island=rm(s), gis1_8=rm(s, 1, 8), gis4_9=rm(s, 4, 9), gis2_9=rm(s, 2, 9),
                         **{f"g{i}": s[i] for i in range(4, 11)}))
t = pd.DataFrame(rows); t.to_csv(ST / "tables/weak_groin_on_2025.csv", index=False, float_format="%.2f")
pd.set_option("display.width", 250); print(t.round(1).to_string(index=False)); print("CoastSat 2025 GIS 4-10", obs.loc[4:10].round(0).tolist())
apply_style()
fig, ax = plt.subplots(figsize=(13, 6.6), layout="constrained")
add_geographic_annotations(ax, dataclasses.replace(HATTERAS_ANNOTATIONS, groin_label_y=.03, groin_label_side="left"))
ax.axhline(0, color=".5", lw=.8, ls="--")
ax.plot(obs.index, obs, color=".55", lw=1.6, marker="o", ms=2.5, label="CoastSat (observed)")
for n, *_, g, c, lab in OPT:
    ax.plot(on[n][2025].index, on[n][2025], color=c, lw=2.1, label=f"{lab}, groin {g:.2f}")
Y = 100
assert max(obs.loc[2:].abs().max(), *(on[n][2025].loc[2:].abs().max() for n in on)) < Y
ax.set(xlim=(.5, 90.5), ylim=(-Y, Y), yticks=range(-Y, Y + 1, 25), xlabel="Domain (south to north)", ylabel="Shoreline position change (m)\n+ seaward, − landward")
ax.set_title("2009–2025 (test)", loc="left", fontsize=13, fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
h, l = ax.get_legend_handles_labels(); k = list(range(1, len(h))) + [0]   # A, B, C, then CoastSat
fig.legend([h[i] for i in k], [l[i] for i in k], loc="outside lower center", ncol=2, frameon=False, fontsize=10.5,
           title="Darker = more diffusive (A to C).  Groin weaker than 1996–2009 and kept on through 2025", title_fontsize=10.5)
fig.savefig((WORKSPACE / "data" / "hatteras_init" / "14-wave-groin-options" / "position_change_ABC_2009_2025_test.png"), dpi=200, facecolor="white")
