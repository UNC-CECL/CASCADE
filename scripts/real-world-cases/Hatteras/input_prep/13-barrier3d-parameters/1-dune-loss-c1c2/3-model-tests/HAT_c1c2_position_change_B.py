"""Position change with Barrier3D's default C1/C2 against the Hatteras fit, both periods, under wave option B (the runner
default since 2026-12-17), in the style of the 14-wave-groin-options figures.

Hannah, 2026-12-17: "Can you make it in the same style as the wave climate testing but perhaps use dark yellows".
Runs (2026-12-15-new-base study, collision off, otherwise runner defaults): runs/default_B_check (fit, 25.1 / 3.97) and
runs/c1c2_default_B (default, 8.8 / 4.6, via HAT_run_b3d_params.py). Each pair differs only in C1/C2 (checked below).
Writes data/hatteras_init/13-barrier3d-parameters/1-dune-loss-c1c2/3-model-tests/position_change_c1c2_<period>.png.
"""
import sys, dataclasses, json
from pathlib import Path
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())))
from hatteras_paths import WORKSPACE
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, pandas as pd, numpy as np
from cascade_pipeline.annotations import add_geographic_annotations
from site_layer.hat_figure_style import apply_style
from site_layer.hatteras_site_config import HATTERAS_ANNOTATIONS, HATTERAS_DOMAINS
E = WORKSPACE / "output" / "raw_runs" / "experiments"
ST = E / "2026-12-15-new-base"
OUT = WORKSPACE / "data" / "hatteras_init" / "13-barrier3d-parameters" / "1-dune-loss-c1c2" / "3-model-tests"
OBS = {1996: pd.read_csv(ST / "tables/position_by_domain.csv").set_index("gis").coastsat,
       2009: pd.read_csv(E / "2026-12-15-waves-0p60-0p495/tables/position_change_by_domain.csv", index_col=0)["2009-2025 CoastSat"]}
END = {1996: 2009, 2009: 2025}
RUNS = [  # folder, C1, C2, colour, label
    ("c1c2_default_B", 8.8, 4.6, "#e6b800", "Barrier3D default: C1 8.8, C2 4.6"),
    ("default_B_check", 25.1, 3.97, "#9e7f00", "Hatteras fit (in use): C1 25.1, C2 3.97"),
]


def load(p, start):
    f = next(p.rglob("*_run_metadata.json")); m = json.loads(f.read_text(encoding="utf-8"))
    x = np.load(next(f.parent.glob("*_shoreline_matrix.npy"))); dm = HATTERAS_DOMAINS.for_total(x.shape[1])
    return m, pd.Series(-(x[END[start] - start] - x[0])[dm.start_real_index:dm.end_real_index], index=range(1, 91))


def c1c2(p):
    j = next(p.rglob("*-b3d_params.json"), None)
    return json.loads(j.read_text(encoding="utf-8")) if j else None


apply_style()
for start, sub, title in ((1996, "1996_2009", "1996–2009 (calibration)"), (2009, "2009_2025", "2009–2025 (test)")):
    obs = OBS[start]; rm = lambda s, lo=1, hi=90: float(np.sqrt(((s - obs).loc[lo:hi] ** 2).mean()))
    got = [(load(ST / "runs" / n / sub, start), c1, c2, c, lab, c1c2(ST / "runs" / n / sub)) for n, c1, c2, c, lab in RUNS]
    (m0, _), (m1, _) = got[0][0], got[1][0]
    for k in ("wave climate", "groin", "source/sink", "scenario", "dunes and roadway"):
        diff = {kk: (m0[k].get(kk), m1[k].get(kk)) for kk in m0[k] if m0[k].get(kk) != m1[k].get(kk) and "mean_" not in kk}
        assert not diff, (k, diff)   # settings only; mean_* are run outputs
    assert got[0][5] and abs(got[0][5]["C1"] - 8.8) < 1e-9 and abs(got[0][5]["C2"] - 4.6) < 1e-9, got[0][5]
    fig, ax = plt.subplots(figsize=(13, 6.6), layout="constrained")
    add_geographic_annotations(ax, dataclasses.replace(HATTERAS_ANNOTATIONS, groin_label_y=.03, groin_label_side="left"))
    ax.axhline(0, color=".5", lw=.8, ls="--")
    ax.plot(obs.index, obs, color=".55", lw=1.6, marker="o", ms=2.5, label="CoastSat (observed)")
    for (m, s), c1, c2, c, lab, _ in got:
        ax.plot(s.index, s, color=c, lw=2.1, label=f"{lab}  (error {rm(s):.1f} m)")
        print(title, lab, "island", round(rm(s), 1), "D1-8", round(rm(s, 1, 8), 1))
    d = got[1][0][1] - got[0][0][1]; print(" largest fit - default", round(float(d.abs().max()), 1), "m at D", int(d.abs().idxmax()))
    Y = 100
    assert max(obs.loc[2:].abs().max(), *(g[0][1].loc[2:].abs().max() for g in got)) < Y
    ax.set(xlim=(.5, 90.5), ylim=(-Y, Y), yticks=range(-Y, Y + 1, 25), xlabel="Domain (south to north)", ylabel="Shoreline position change (m)\n+ seaward, − landward")
    ax.set_title(title, loc="left", fontsize=13, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    h, l = ax.get_legend_handles_labels(); k = list(range(1, len(h))) + [0]   # default, fit, then CoastSat
    fig.legend([h[i] for i in k], [l[i] for i in k], loc="outside lower center", ncol=2, frameon=False, fontsize=10.5,
               title="Dune lowering C1/C2, wave option B (asymmetry 0.60, high-angle 0.49), collision off", title_fontsize=10.5)
    fig.savefig(OUT / f"position_change_c1c2_{sub}_{'calibration' if start == 1996 else 'test'}.png", dpi=200, facecolor="white")
