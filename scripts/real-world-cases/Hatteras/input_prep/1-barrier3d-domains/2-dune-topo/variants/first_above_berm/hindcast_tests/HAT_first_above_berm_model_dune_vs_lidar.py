"""
The model's dunes against the lidar, read where the model has its dunes each survey year (fab_manual start).

    python HAT_first_above_berm_model_dune_vs_lidar.py                       # default_hindcast_fab_manual
    python HAT_first_above_berm_model_dune_vs_lidar.py --run fab2 --gis 9 13 # another study run, some pages

Asks: is there really a dune of the modelled height where the model has its dune? (Hannah, 2026-12-04, in place
of the on-hold crest heat map, whose fixed windows could measure the wrong feature once the dunes moved.)

Where the model dune is. The run starts with its two dune rows at the 1996 picks (export 20261203_172054_pass2_update,
dune_source_rows.csv, in the picks' frame: ocean first, profiles not straightened). Barrier3D moves a domain's whole
dune line in whole 10 m cells, landward when the shoreline erodes past a cell, seaward when it progrades, never while
management holds it; every move goes through migrate_dunes and is recorded in ShorelineChangeTS (cells, + seaward).
So at model state s the rows sit at pick row - cumsum(ShorelineChangeTS)[s], profile by profile.

What is compared, per profile and survey (the survey's model state from survey_dune_crests.csv, as the old figure):
    model   the higher of the two DuneDomain rows, m above MHW
    lidar   the highest survey cell from one cell seaward of the model's front row to its back row (3 cells, 30 m),
            on the survey arrays of HAT_first_above_berm_picks_on_surveys.py (its cache)
The picks sit at the toe, where one 10 m cell can change a single reading by a metre or more. Not landward of the
back row: the ground rises there (the dune face), and reading one more cell landward put the start itself 0.3 m
"model low" by construction; this window reads the start exactly (0.00 m). The 1996-2005 grids (3-9 m) smear the
face onto the toe cells, so against them the model reads about 0.4 m low even at the start (the 1996 survey row,
printed and in the caption); the 2009 1 m survey has no such bias. A model
dune in the wrong place still shows: the lidar there reads beach or interior, so the map says "model higher" or
"lower"; the PDF shows which it is.

Writes, in the study's figures/5-model-dune-vs-lidar/<run>/:
    model_dune_vs_lidar_overview.png   model - lidar, domain median, every domain and survey (the old map's style)
    model_dune_vs_lidar_pages.pdf      per domain: the start and the nine surveys with the 1996 picks (fixed, small)
                                       and the model's dune rows at that survey (moving, open), panel median offset
    supporting/model_dune_vs_lidar_profiles.csv, ..._domains.csv, CAPTION.md

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-04
"""
from __future__ import annotations

import argparse
import glob
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
_HAT = next(p for p in HERE.parents if (p / "site_layer").is_dir())
sys.path.insert(0, str(_HAT))
sys.path.insert(0, str(HERE.parent / "outputs"))
import HAT_first_above_berm_picks_on_surveys as P  # noqa: E402
from cascade_pipeline.plotting import dune_crest_comparison as DC  # noqa: E402
from cascade_pipeline.saved_runs import load_saved_cascade  # noqa: E402
from hatteras_paths import WORKSPACE  # noqa: E402
from site_layer import hat_topo_version as tv  # noqa: E402
from site_layer.hat_figure_style import apply_style  # noqa: E402
from site_layer.hatteras_site_config import HATTERAS_DOMAINS  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
STUDY = WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-02-dunes-first-above-berm-start"
RUN = "default_hindcast_fab_manual"
OUT_ROOT = STUDY / "figures" / "5-model-dune-vs-lidar"
SEAWARD_PAD, LANDWARD_PAD = 1, 0   # lidar window, cells beyond the model's rows (landward reads the dune face)
MIN_PROFILES = 10            # a domain median needs at least this many profiles with lidar
MODEL_C = "#1f78b4"          # the model's dune rows (open markers)
# -----------------------------------------------------------------------------


def run_dir(name):
    hits = glob.glob(str(STUDY / "runs" / name / "1996_2009" / "edgeBE" / "HAT_*"))
    if len(hits) != 1:
        raise SystemExit(f"expected one run folder for {name}, found {hits}")
    return Path(hits[0])


def survey_states(first_model_year):
    """{survey year: (model state index, flown, when)} from the 1996 start's survey table, as the old figure."""
    t = pd.read_csv(tv.product_dir(P.START) / "3-survey-crests" / "survey_dune_crests.csv",
                    usecols=["survey", "flown", "model_state"]).drop_duplicates("survey")
    span = t.flown.str.split(" to ")
    first, last = pd.to_datetime(span.str[0]), pd.to_datetime(span.str[-1])
    when = (first.dt.year + first.dt.month / 12 + last.dt.year + last.dt.month / 12) / 2 - 1 / 24
    return {int(s): (pd.Timestamp(m).year - first_model_year, f, w)
            for s, m, f, w in zip(t.survey, t.model_state, t.flown, when)}


def compare(cascade, arrays, picks, states):
    dom = HATTERAS_DOMAINS.for_total(len(cascade.barrier3d))
    rows, start_check = [], []
    for g, d in picks.groupby("domain"):
        b = cascade.barrier3d[dom.gis_to_pad(int(g))]
        dd = np.asarray(b.DuneDomain, float)                              # (states, 50, 2), dam above the berm
        model_m = (dd.max(axis=2) + b._BermEl) * 10                       # m above MHW
        shift = np.cumsum(np.asarray(b.ShorelineChangeTS, float)).astype(int)   # cells, + seaward
        d1 = d[d.dune_row == 1].set_index("alongshore_profile").full_source_row_zero_based
        d2 = d[d.dune_row == 2].set_index("alongshore_profile").full_source_row_zero_based
        # Check: the model's starting rows are the picks' heights above the berm (the export's height_above_berm_m:
        # the picked cell's elevation, raised to the 0.1 m minimum where the cell is below the berm)
        for k in (1, 2):
            e = d[d.dune_row == k].set_index("alongshore_profile").height_above_berm_m
            start_check.append(np.nanmax(np.abs(dd[0, e.index, k - 1] * 10 - e.values)))
        for sv, (s, flown, _) in states.items():
            key = f"{sv}_{g}"
            if key not in arrays or not 0 <= s < len(shift):
                continue
            a = arrays[key]
            for j in d1.index:
                r1, r2 = int(d1[j]) - shift[s], int(d2.get(j, d1[j] + 1)) - shift[s]
                lo, hi = max(0, min(r1, r2) - SEAWARD_PAD), min(a.shape[1], max(r1, r2) + LANDWARD_PAD + 1)
                win = a[j, lo:hi]
                obs = float(np.nanmax(win)) if np.isfinite(win).any() else np.nan
                rows.append(dict(gis=int(g), survey=sv, flown=flown, model_state=s, profile=int(j),
                                 dune_shift_cells=int(shift[s]), model_d1_row=r1, model_d2_row=r2,
                                 model_m_mhw=float(model_m[s, j]), lidar_m_mhw=obs,
                                 model_minus_lidar_m=float(model_m[s, j]) - obs))
    return pd.DataFrame(rows), float(np.max(start_check))


def domain_table(prof):
    def agg(x):
        ok = x.model_minus_lidar_m.dropna()
        return pd.Series(dict(profiles=len(ok), dune_shift_cells=int(x.dune_shift_cells.iloc[0]),
                              model_median_m=x.model_m_mhw.median(), lidar_median_m=x.lidar_m_mhw.median(),
                              model_minus_survey_m=ok.median() if len(ok) >= MIN_PROFILES else np.nan,
                              flown=x.flown.iloc[0]))
    return prof.groupby(["gis", "survey"]).apply(agg, include_groups=False).reset_index()


def pages(arrays, picks, prof, dom_tab, states, run_name, out, lo, hi):
    surveys = [sv for sv in states if f"{sv}_1" in arrays]
    panels = [("start", None)] + [(str(sv), sv) for sv in surveys]
    cmap = plt.get_cmap("terrain").copy()
    cmap.set_bad("0.75")
    with PdfPages(out) as pdf:
        for g in range(lo, hi + 1):
            d = picks[picks.domain == g]
            d1, d2 = d[d.dune_row == 1], d[d.dune_row == 2]
            pg = prof[prof.gis == g]
            n_cross = arrays[f"start_{g}"].shape[1]
            all_rows = np.r_[d1.full_source_row_zero_based, d2.full_source_row_zero_based,
                             pg.model_d1_row, pg.model_d2_row]
            r0 = max(0, int(all_rows.min()) - P.SEAWARD)
            r1 = min(n_cross, int(all_rows.max()) + P.LANDWARD + 1)
            fig, axes = plt.subplots(2, 5, figsize=(17, 9.2), sharex=True, sharey=True,
                                     gridspec_kw=dict(hspace=.3, wspace=.06))
            for ax, (key, sv) in zip(axes.flat, panels):
                im = ax.imshow(arrays[f"{key}_{g}"][:, r0:r1].T, cmap=cmap, vmin=P.VMIN, vmax=P.VMAX, origin="lower",
                               aspect="auto", interpolation="nearest", extent=(-0.5, 49.5, r0 - 0.5, r1 - 0.5))
                ax.scatter(d1.alongshore_profile, d1.full_source_row_zero_based, s=4, color=P.D1_C, lw=0, zorder=3)
                if sv is None:
                    ax.set_title("1996 start, model state 0\nthe arrays the picks were made on", fontsize=8,
                                 loc="left")
                else:
                    p = pg[pg.survey == sv]
                    for col in ("model_d1_row", "model_d2_row"):
                        ax.scatter(p.profile, p[col], s=14, facecolor="none", edgecolor=MODEL_C, lw=.8, zorder=4)
                    row = dom_tab[(dom_tab.gis == g) & (dom_tab.survey == sv)]
                    off = row.model_minus_survey_m.iloc[0] if len(row) else np.nan
                    shift = int(p.dune_shift_cells.iloc[0]) if len(p) else 0
                    move = ("in place" if shift == 0 else
                            f"{abs(shift) * 10} m {'seaward' if shift > 0 else 'landward'}")
                    ax.set_title(f"{sv} ({DC._months(states[sv][1])}), model state {states[sv][0]}\n"
                                 + (f"model − lidar {off:+.1f} m, dune {move}" if np.isfinite(off) else
                                    f"too few profiles with lidar, dune {move}"), fontsize=8, loc="left")
                ax.set_xlim(-0.5, 49.5)
                ax.set_ylim(r0 - 0.5, r1 - 0.5)
            for ax in axes[1]:
                ax.set_xlabel("alongshore profile (10 m)", fontsize=9)
            for ax in axes[:, 0]:
                ax.set_ylabel("cross-shore cell (10 m), ocean at the bottom", fontsize=9)
            cb = fig.colorbar(im, ax=axes, shrink=.85, pad=.02)
            cb.set_label("m above MHW (grey: no data)", fontsize=9)
            fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=3, color=P.D1_C, label="1996 front row pick (fixed)"),
                                Line2D([], [], ls="", marker="o", ms=5, mfc="none", mec=MODEL_C,
                                       label="model dune rows at that survey")],
                       loc="upper right", ncol=2, fontsize=9, frameon=False, bbox_to_anchor=(.9, .975))
            fig.suptitle(f"GIS {g}: the model's dunes on every survey, 1996–2009", x=.125, ha="left", y=.975,
                         fontsize=13, fontweight="bold")
            fig.text(.125, .935, f"Model − lidar: the higher model dune row minus the highest lidar cell from one "
                     f"cell seaward of the model's front row to its back row, median over the profiles. Run {run_name}.",
                     fontsize=8.5, color="0.35")
            pdf.savefig(fig)
            plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--run", default=RUN, help="a run under the study's runs/")
    ap.add_argument("--gis", type=int, nargs=2, default=(1, 90), metavar=("FIRST", "LAST"))
    args = ap.parse_args()
    rd = run_dir(args.run)
    meta = json.loads((rd / f"{rd.name}_run_metadata.json").read_text(encoding="utf-8"))
    period = meta["period"]
    first_model_year, window = int(period["first_model_year"]), (int(period["start_year"]), int(period["end_year"]))
    if not str(meta.get("identity", {}).get("topo_dune_version", "fab")).startswith("fab") and "fab" not in args.run:
        print("note: this run may not start from the first-above-berm picks")
    cascade = load_saved_cascade(rd / f"{rd.name}.npz")
    arrays = dict(np.load(P.CACHE))
    picks = pd.read_csv(P.EXPORT / "dune_source_rows.csv")
    states = survey_states(first_model_year)

    prof, start_err = compare(cascade, arrays, picks, states)
    print(f"start check: model front row vs the picks' elevation, largest difference {start_err:.3f} m")
    if start_err > 0.05:
        raise SystemExit("the run's starting dunes are not the picks: wrong run or wrong export")
    dom_tab = domain_table(prof)

    out = OUT_ROOT / args.run
    (out / "supporting").mkdir(parents=True, exist_ok=True)
    prof.to_csv(out / "supporting" / "model_dune_vs_lidar_profiles.csv", index=False)
    dom_tab.to_csv(out / "supporting" / "model_dune_vs_lidar_domains.csv", index=False)

    base = dom_tab[dom_tab.survey == window[0]].model_minus_survey_m
    later = dom_tab[dom_tab.survey > window[0]]
    print(f"1996 survey vs the model start (resolution baseline): median {base.median():+.2f} m "
          f"(IQR {base.quantile(.25):+.2f} to {base.quantile(.75):+.2f})")
    for sv, grp in later.groupby("survey"):
        v = grp.model_minus_survey_m.dropna()
        print(f"  {sv}: median {v.median():+.2f} m over {len(v)} domains; within ±0.5 m {np.mean(np.abs(v) <= .5):.0%}")

    apply_style()
    surveys = pd.DataFrame([dict(survey=s, when=w) for s, (_, _, w) in states.items()])
    storms = DC.big_storms(WORKSPACE / "data" / "hatteras_init" / meta["identity"]["storm_file"])
    DC._overview_figure(dom_tab, surveys, storms, rd.name, window, out / "model_dune_vs_lidar_overview.png",
                        title="Modelled minus observed dune elevation where the model has its dunes, "
                              "by domain and lidar survey",
                        bar_label="← model lower     Model − lidar, median over profiles (m)     model higher →",
                        map_label="Dune map")
    pdf = out / ("model_dune_vs_lidar_pages.pdf" if tuple(args.gis) == (1, 90)
                 else f"model_dune_vs_lidar_pages_gis{args.gis[0]}-{args.gis[1]}.pdf")
    plt.rcParams.update({"font.family": "Arial"})
    pages(arrays, picks, prof, dom_tab, states, rd.name, pdf, *args.gis)
    (out / "supporting" / "CAPTION.md").write_text(
        f"# Model dune vs lidar ({args.run})\n\n"
        "**Overview.** Modelled minus observed dune elevation, read where the model has its dunes in each survey "
        "year. Model: the higher of the two dune rows. Lidar: the highest cell from one cell seaward of the model's "
        "front row to its back row (30 m). Each cell is the median over the domain's 50 profiles (blank under "
        f"{MIN_PROFILES} with lidar). The model's dune rows start at the hand-picked 1996 toe cells and move with "
        "the model's dune migration (whole 10 m cells, from ShorelineChangeTS). The 1996 survey row is left off "
        f"the map; against the model start it reads median {base.median():+.2f} m: the 1996-2005 grids (3-9 m) smear "
        "the dune face onto the toe cells, so read those rows against that baseline; the 2009 survey is a 1 m DEM "
        "with no such bias. 2001 is unclassified lidar.\n\n"
        "**Pages.** For each domain, the start and the nine surveys with the fixed 1996 front-row picks (small "
        "black) and the model's dune rows at that survey (open blue); the panel title gives how far the model "
        "moved the dune and the domain's median model − lidar.\n", encoding="utf-8")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
