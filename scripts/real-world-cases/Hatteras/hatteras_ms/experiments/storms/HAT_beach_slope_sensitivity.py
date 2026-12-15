"""
Step 3 of the committee plan: what the storm series' beach slope does to the shoreline, overwash and dunes.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/storms/HAT_beach_slope_sensitivity.py

The runs (experiments/2026-12-08-base-committee-questions/ (0-base/run, 1-slope-sensitivity/runs/)): base (slope 0.06, the model's storm series) and
slope0.04 / 0.08 / 0.10 / 0.12, the same base with the storm series rebuilt at that slope (NOTE.md, step 2). Per run:
    shoreline   1996-2009 position change against CoastSat (domain medians, unsmoothed): RMSE island and per hot spot,
                mean change at the hot spots; the run's LRR rate RMSE (run metadata)
    overwash    volume (Barrier3D QowTS, m3/m) island and hot spots, and in 1999 (Dennis, Floyd) and 2003 (Isabel);
                years with overwash per domain; occurrence against the imagery record (hit rate, false alarm, skill,
                as the runner prints them); reach: sound-side build-out (back-barrier shoreline, m) and the sand cleared
                off NC-12 (road_management.csv)
    dunes       model minus lidar crest, island median per survey, and its RMSE over the surveys
Writes tables/beach_slope_sensitivity.csv and tables/beach_slope_sensitivity_by_domain.csv, and two figures in
figures/3-slope-sensitivity/: slope_position_change.png (position change along the island per slope, with CoastSat)
and slope_metrics.png (each measure against the slope). Slopes coloured as the slope maps (YlGnBu, 0.04-0.12).

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
"""
import dataclasses
import json
import re
import sys
from pathlib import Path

_HAT_DIR = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT_DIR))
sys.path.insert(0, str(_HAT_DIR / "input_prep" / "4-mgmt-forcings" / "road_relocation"))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import HAT_road_relocation_position as RP  # noqa: E402
from cascade_pipeline.saved_runs import load_saved_cascade  # noqa: E402
from hatteras_paths import WORKSPACE  # noqa: E402
from site_layer.hat_figure_style import apply_style  # noqa: E402
from cascade_pipeline.annotations import add_geographic_annotations, annotation_legend_handles  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402
from site_layer.hatteras_site_config import (HATTERAS_ANNOTATIONS, HATTERAS_DOMAINS,  # noqa: E402
                                             HATTERAS_NCDOT_HOTSPOTS)

# --- CONFIG ------------------------------------------------------------------
STUDY = WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-08-base-committee-questions"
STEP = STUDY / "1-slope-sensitivity"          # storms/, runs/, logs/, tables/, figures/ (reorganized 2026-12-08)


def run_folder(name):
    """A run's folder: the base (slope 0.06) sits in 0-base/run, the slope runs in 1-slope-sensitivity/runs/."""
    return STUDY / "0-base" / "run" if name == "base" else STEP / "runs" / name


def log_file(name):
    return STUDY / "0-base" / "logs" / "base.log" if name == "base" else STEP / "logs" / f"{name}.log"
RUNS = {0.04: "slope0.04", 0.05: "slope0.05", 0.06: "base", 0.07: "slope0.07", 0.08: "slope0.08", 0.10: "slope0.10"}   # 0.12 run kept, not reported (Hannah, 2026-12-08)
START = 1996
STORM_YEARS = {"1999 (Dennis, Floyd)": 1999, "2003 (Isabel)": 2003}
HOTSPOTS = {name.split()[0]: (lo, hi) for _, (name, lo, hi) in HATTERAS_NCDOT_HOTSPOTS.items()}
FIG_DIR = STEP / "figures"
HOTSPOT_C, HOTSPOT_LS = "#e66101", (0, (4, 2))   # the study-area map's hot spots
OBS_C = "0.15"             # CoastSat, dark grey (the slopes take the blues)
OW_YEAR_M3 = 1.0           # a domain overwashes in a year if QowTS above this (m3/m)
# -----------------------------------------------------------------------------


def coastsat():
    """{gis: CoastSat 1996-2009 position change, m}, the domain medians of the position figures."""
    cs = RP.build_coastsat_series([RP.CoastSatDataset(label="x", period_start=1996, rate_col="net_change_m",
                                   csv_path=str(RP.net_change_dir(1996, 2009) / "transect_net_change_1996_2009.csv"))],
                                  active_period_start=1996, lowess_config=RP.N.LOWESS_CONFIG,
                                  domains=RP.HATTERAS_DOMAINS)
    mx, my = RP.N._domain_median([c for c in cs if c["active"]][0])
    return {int(round(x)): float(y) for x, y in zip(mx, my) if np.isfinite(y)}


def run_dir(name):
    return sorted(run_folder(name).rglob("*_run_metadata.json"))[0].parent


def log_scores(name):
    """hit, false alarm, skill as the runner printed them."""
    log = log_file(name).read_text(encoding="utf-8", errors="replace")
    m = re.findall(r"overwash vs observed\s+hit ([\d.]+)\s+false alarm ([\d.]+)\s+skill ([-\d.]+)", log)
    return tuple(float(x) for x in m[-1]) if m else (np.nan,) * 3


def one_run(slope, name, obs):
    rd = run_dir(name)
    meta = json.loads((rd / f"{rd.name}_run_metadata.json").read_text(encoding="utf-8"))
    mat = np.load(rd / f"{rd.name}_shoreline_matrix.npy")
    dom = HATTERAS_DOMAINS.for_total(mat.shape[1])
    s0 = dom.start_real_index
    pos = {g: float(-(mat[-1, s0 + g - 1] - mat[0, s0 + g - 1])) for g in range(1, 91)}
    c = load_saved_cascade(rd / f"{rd.name}.npz")
    real = range(dom.start_real_index, dom.end_real_index)
    ow = np.array([np.asarray(c.barrier3d[i].QowTS, float) for i in real])          # (90, years) m3/m
    sound = np.array([(np.asarray(c.barrier3d[i].x_b_TS, float)[0] - np.asarray(c.barrier3d[i].x_b_TS, float)[-1])
                      * -10 for i in real])                                          # m, + = sound-side build-out
    road = pd.read_csv(rd / "tables" / "road_management.csv")
    crest = pd.read_csv(rd / "tables" / "dune_crest_vs_lidar.csv")
    crest_err = crest.groupby("survey").model_minus_survey_m.median()
    hit, fa, skill = log_scores(name)
    gs = [g for g in obs if g in pos]
    row = dict(slope=slope, run=name,
               pos_rmse_island=np.sqrt(np.mean([(pos[g] - obs[g]) ** 2 for g in gs])),
               lrr_rmse_m_yr=float(meta.get("skill", {}).get("rmse_m_yr", np.nan)),
               ow_total_island_m3_m=ow.sum(), ow_mean_per_domain_year=ow[:, 1:].mean(),
               ow_domain_years=int((ow[:, 1:] > OW_YEAR_M3).sum()),
               hit_rate=hit, false_alarm=fa, skill=skill,
               sound_buildout_total_m=sound.sum(), sound_domains_gt10m=int((sound > 10).sum()),
               road_overwash_removed_m3=road.overwash_removed_m3.sum(),
               crest_err_2009_m=crest_err.get(2009, np.nan), crest_rmse_surveys_m=np.sqrt((crest_err ** 2).mean()))
    for label, y in STORM_YEARS.items():
        row[f"ow_{y}_island_m3_m"] = ow[:, y - START].sum()
    for hs, (lo, hi) in HOTSPOTS.items():
        g = [k for k in range(lo, hi + 1) if k in obs]
        row[f"pos_rmse_{hs}"] = np.sqrt(np.mean([(pos[k] - obs[k]) ** 2 for k in g]))
        row[f"pos_mean_{hs}"] = np.mean([pos[k] for k in range(lo, hi + 1)])
        row[f"ow_total_{hs}_m3_m"] = ow[lo - 1:hi].sum()
    dom_rows = [dict(slope=slope, gis=g, position_change_m=pos[g], coastsat_m=obs.get(g, np.nan),
                     ow_total_m3_m=ow[g - 1].sum(), ow_years=int((ow[g - 1, 1:] > OW_YEAR_M3).sum()),
                     sound_buildout_m=sound[g - 1]) for g in range(1, 91)]
    return row, dom_rows


def slope_colors():
    cmap = plt.get_cmap("YlGnBu")
    return {b: cmap(0.3 + 0.7 * (b - 0.04) / 0.06) for b in RUNS}


def position_figure(dom, obs):
    """Every slope's 1996-2009 position change per domain against CoastSat, on the island's map features (the
    communities, villages, piers, groin and shoal zones of the per-slope figures) with the NCDOT hot spots
    bracketed above the plot. Hannah, 2026-12-09: "make this figure better, like showing the community positions
    shoals hotspots etc"; domains labelled D, as Laura asked."""
    col = slope_colors()
    fig, ax = plt.subplots(figsize=(14, 6.4))
    add_geographic_annotations(ax, dataclasses.replace(HATTERAS_ANNOTATIONS, groin_label_y=0.03,
                                                       groin_label_side="left"))
    ax.axhline(0, color="0.45", lw=.9, ls="--", zorder=1)
    for b in RUNS:
        d = dom[dom.slope == b]
        ax.plot(d.gis, d.position_change_m, color=col[b], lw=2.8 if b == 0.06 else 1.5,
                label=f"slope {b:.2f}" + (" (base)" if b == 0.06 else ""), zorder=4 if b == 0.06 else 3)
    g = sorted(obs)
    ax.plot(g, [obs[k] for k in g], color=OBS_C, lw=2, marker="o", ms=2.5, label="CoastSat (domain median)",
            zorder=5)
    ax.set_xlim(.5, 90.5)
    ax.set_ylim(-85, 70)
    tr = blended_transform_factory(ax.transData, ax.transAxes)
    for hs, (lo, hi) in HOTSPOTS.items():
        ax.plot([lo - .5, lo - .5, hi + .5, hi + .5], [1.015, 1.045, 1.045, 1.015], color=HOTSPOT_C, lw=2,
                ls=HOTSPOT_LS, transform=tr, clip_on=False)
        ax.text((lo + hi) / 2, 1.055, f"{hs} hot spot (D{lo}-{hi})", color=HOTSPOT_C, ha="center", va="bottom",
                fontsize=8.5, fontweight="bold", transform=tr)
    ax.text(1.005, .82, "accretion →", rotation=90, transform=ax.transAxes, ha="left", va="center",
            fontsize=8.5, color="0.4")
    ax.text(1.005, .25, "← erosion", rotation=90, transform=ax.transAxes, ha="left", va="center",
            fontsize=8.5, color="0.4")
    ax.set_xticks([1] + list(range(10, 91, 10)))
    ax.set_xticklabels([f"D{k}" for k in [1] + list(range(10, 91, 10))])
    ax.set_xlabel("Model domain (D1-D90, south to north; 500 m each)")
    ax.set_ylabel("Shoreline position change 1996–2009 (m)\n+ seaward, − landward")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    h, lab = ax.get_legend_handles_labels()
    leg1 = ax.legend(h, lab, title="Model (storm-series beach slope) and observations", frameon=False, fontsize=9,
                     title_fontsize=9, ncol=4, loc="upper left", bbox_to_anchor=(0, -.13))
    ax.add_artist(leg1)
    feat = annotation_legend_handles(HATTERAS_ANNOTATIONS) + [
        Line2D([0], [0], color=HOTSPOT_C, lw=2, ls=HOTSPOT_LS, label="NCDOT hot spot")]
    ax.legend(handles=feat, title="Map features", frameon=False, fontsize=9, title_fontsize=9, ncol=2,
              loc="upper right", bbox_to_anchor=(1, -.13))
    fig.suptitle("Shoreline position change for each storm-series beach slope, against CoastSat (1996–2009)",
                 x=.06, ha="left", fontsize=13, fontweight="bold")
    fig.text(.01, .008, "Earlier model setup (runs of 2026-12-08): 1996 dunes from the fab_manual picks, Barrier3D's "
             "default dune-loss parameters (C1 8.8, C2 4.6), dune collision off. The dune parameters are being "
             "revisited.", fontsize=8, color="0.35")
    fig.subplots_adjust(left=.07, right=.975, top=.84, bottom=.27)
    return fig


def metrics_figure(t):
    col = slope_colors()
    x = t.slope.to_numpy()
    panels = [
        ("(a) Shoreline position error vs CoastSat (RMSE, m)",
         [("Island", "pos_rmse_island", "0.25", "-")] +
         [(f"{hs} hot spot (D{HOTSPOTS[hs][0]}–{HOTSPOTS[hs][1]})", f"pos_rmse_{hs}", c, ls) for hs, c, ls in (("Buxton", "#D73027", "--"), ("Avon", "#1A9850", "-."),
                                                           ("Rodanthe", "#6A51A3", ":"))]),
        ("(b) Overwash volume, island total (thousand m³/m)",
         [("1996–2009", "ow_total_island_m3_m", "0.25", "-"), ("2003 (Isabel)", "ow_2003_island_m3_m", "#D73027", "--"),
          ("1999 (Dennis, Floyd)", "ow_1999_island_m3_m", "#2171B5", "-.")]),
        ("(c) Overwash against the imagery record",
         [("Hit rate", "hit_rate", "#1A9850", "-"), ("False alarm", "false_alarm", "#D73027", "--"),
          ("Skill", "skill", "0.25", "-.")]),
        ("(d) Sand cleared off NC-12 (thousand m³)", [("NC-12", "road_overwash_removed_m3", "0.25", "-")]),
        ("(e) Dune crest, model minus lidar (m; a difference, both in m NAVD88)",
         [("2009, island median", "crest_err_2009_m", "0.25", "-"), ("RMSE over the surveys", "crest_rmse_surveys_m",
                                                                      "#2171B5", "--")]),
        ("(f) Sound-side build-out, island total (km)", [("Build-out", "sound_buildout_total_m", "0.25", "-")]),
    ]
    scale = {"ow_total_island_m3_m": 1e3, "ow_2003_island_m3_m": 1e3, "ow_1999_island_m3_m": 1e3,
             "road_overwash_removed_m3": 1e3, "sound_buildout_total_m": 1e3}
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.6))
    for ax, (title, series) in zip(axes.flat, panels):
        for lab, c_, cc, ls in series:
            y = t[c_].to_numpy() / scale.get(c_, 1)
            ax.plot(x, y, color=cc, ls=ls, lw=1.8, label=lab, zorder=2)
            ax.scatter(x, y, c=[col[b] for b in x], s=60, edgecolor=cc, lw=1.2, zorder=3)
        ax.axvline(0.06, color="0.7", lw=1, zorder=0)
        ax.set_title(title, loc="left", fontsize=10.5)
        ax.set_xticks(x)
        ax.set_xlabel("Storm-series beach slope")
        if len(series) > 1:
            ax.legend(frameon=False, fontsize=8.5)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[1, 1].axhline(0, color="0.6", lw=.8)
    axes[0, 0].text(.065, axes[0, 0].get_ylim()[1], "base", color="0.5", fontsize=8.5, va="top")
    fig.suptitle("What the storm-series beach slope does to the 1996–2009 hindcast (markers coloured by slope, "
                 "as the slope maps; grey line: the base, 0.06)", x=.03, ha="left", fontsize=12.5, fontweight="bold")
    fig.text(.01, .008, "Island = D1–D90. Earlier model setup (runs of 2026-12-08): 1996 dunes from the fab_manual "
             "picks, Barrier3D's default dune-loss parameters (C1 8.8, C2 4.6), dune collision off. The dune "
             "parameters are being revisited.", fontsize=8, color="0.35")
    fig.subplots_adjust(left=.05, right=.99, top=.9, bottom=.1, wspace=.22, hspace=.42)
    return fig


def main():
    obs = coastsat()
    rows, dom_rows = [], []
    for slope, name in RUNS.items():
        r, d = one_run(slope, name, obs)
        rows.append(r)
        dom_rows += d
        print(f"slope {slope}: done", flush=True)
    t = pd.DataFrame(rows)
    (STEP / "tables").mkdir(exist_ok=True)
    t.to_csv(STEP / "tables" / "beach_slope_sensitivity.csv", index=False, float_format="%.3f")
    pd.DataFrame(dom_rows).to_csv(STEP / "tables" / "beach_slope_sensitivity_by_domain.csv", index=False,
                                  float_format="%.3f")
    pd.set_option("display.width", 220)
    print(t.set_index("slope").T.round(2).to_string())
    apply_style()
    plt.rcParams.update({"font.family": "Arial", "axes.titleweight": "bold"})
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for name, fig in (("slope_position_change.png", position_figure(pd.DataFrame(dom_rows), obs)),
                      ("slope_metrics.png", metrics_figure(t))):
        fig.savefig(FIG_DIR / name, dpi=140, facecolor="white")
        plt.close(fig)
        print(f"wrote {FIG_DIR / name}")
    print("CoastSat at the hot spots (mean m):",
          {hs: round(np.mean([obs[k] for k in range(lo, hi + 1) if k in obs]), 1) for hs, (lo, hi) in HOTSPOTS.items()})


if __name__ == "__main__":
    main()
