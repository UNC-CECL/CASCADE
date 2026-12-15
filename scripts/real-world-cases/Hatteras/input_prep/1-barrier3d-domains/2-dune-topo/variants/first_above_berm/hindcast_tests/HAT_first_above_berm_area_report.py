"""
One PDF per problem area of the model-vs-lidar dune map: the model's dunes against the observed island.

    python HAT_first_above_berm_area_report.py                                   # Buxton, GIS 9-13
    python HAT_first_above_berm_area_report.py --gis 51 55 --name avon_tri_village
    python HAT_first_above_berm_area_report.py --gis 84 90 --name rodanthe

Laid out with Hannah, 2026-12-07 (revised the same day: no summary page, no traced crest, no model - lidar values
in titles, median cross-sections in place of the single transect, her aerial washover record and the year's storms
on the overwash pages, formal figure styling; a time stack and a crest-to-crest height page were tried and dropped):

    Section 1  Dune position. Per domain, the 1996 start and the nine lidar surveys, with the 1996 front-row picks and
               the model's dune rows in that survey's model year.
    Section 2  Dune elevation through time. Per domain, one panel per survey: the median of the domain's 50
               cross-shore profiles (aligned on each profile's 1996 pick), lidar against the model's ground.
    Section 3  Overwash. Per model year, the model's elevation change over the year beside the next georeferenced
               aerial photograph, with Hannah's washover designations (8-overwash-analysis/1-observations,
               overwash_observations.csv): marked above each domain of the change map for the record image whose
               interval covers the year (the photograph shows only the domain outlines); beside them the year's
               largest storms from the model's storm series.

Writes <study>/figures/5-model-dune-vs-lidar/<run>/areas/<name>_gis<a>-<b>.pdf

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-07
"""
from __future__ import annotations

import argparse
import textwrap
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

HERE = Path(__file__).resolve().parent
_HAT = next(p for p in HERE.parents if (p / "site_layer").is_dir())
for p in (_HAT, HERE, HERE.parent / "outputs", HERE.parent / "editor", _HAT / "input_prep" / "8-overwash-analysis" / "3-vs-model"):
    sys.path.insert(0, str(p))
import HAT_first_above_berm_model_dune_vs_lidar as M  # noqa: E402
import HAT_first_above_berm_overwash_aerials as A  # noqa: E402
import HAT_first_above_berm_picks_on_surveys as P  # noqa: E402
import overwash_vs_model as OV  # noqa: E402
from cascade_pipeline.plotting import dune_crest_comparison as DC  # noqa: E402
from cascade_pipeline.saved_runs import load_saved_cascade  # noqa: E402
from hatteras_paths import WORKSPACE  # noqa: E402
from site_layer import hat_overwash as ow  # noqa: E402
from site_layer.hat_figure_style import apply_style  # noqa: E402
from site_layer.hat_gis_root import GIS_ROOT  # noqa: E402
from site_layer.hatteras_site_config import HATTERAS_DOMAINS, HATTERAS_ROAD_EVENTS  # noqa: E402
from site_layer.hat_topo_version import ROAD_LINE_ROOT, ROAD_RASTER_ROOT  # noqa: E402
from hat_road_masks import RoadLine  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
C_PICK, C_MODEL = "black", "#1f78b4"
C_WASH, C_NOWASH, C_OUTLINE = "#d7301f", "white", "#ffd60a"
CHANGE_LIM = 1.0                  # m, colour limit of the yearly change maps
MAP_ROWS = (-5, 45)               # cells from each profile's 1996 front-row pick on the change maps
STACK_X = (-100, 300)             # m from the 1996 pick on the time stacks
DIFF_LIM = 4.0
PAGE = (16, 9.5)
STORM_TYPES = Path("3-env-forcings/3-storms/figures/1997_2009_2010_2025/supporting/storm_types_1997_2009_2010_2025.csv")
STORMS_LISTED = 8                 # the year's largest storms listed beside the overwash maps
TITLE_KW = dict(x=.045, ha="left", y=.975, fontsize=14, fontweight="bold")
ROAD_C = "#AE017E"                # NC-12, the magenta of the lidar figures (hat_lidar_strips.ROAD_C)
ROAD_OLD_LS = (0, (4, 2.5))       # dashed: the alignment before a relocation
HINDCAST_FROM = 1996              # relocations before this (Pea Island 1989) show only the road of the time
RELOCATIONS = {g: e.year for e in HATTERAS_ROAD_EVENTS if hasattr(e, "displacement_m") and e.year > HINDCAST_FROM
               for g in e.displacement_m}
# -----------------------------------------------------------------------------


def caption(fig, text, y=.025):
    fig.text(.045, y, text, fontsize=9, color="0.2", va="bottom", wrap=True)


def section_page(pdf, number, title, body):
    """A section's opening page: number, title, a rule, then short paragraphs in a readable column."""
    import textwrap
    paras = [body] if isinstance(body, str) else body
    fig = plt.figure(figsize=PAGE)
    x0 = .14
    fig.text(x0, .78, f"SECTION {number}", fontsize=12, color=C_MODEL, fontweight="bold", va="bottom")
    fig.text(x0, .765, title, fontsize=26, fontweight="bold", va="top")
    fig.add_artist(Line2D([x0, .86], [.68, .68], color="0.25", lw=1, transform=fig.transFigure))
    y = .63
    for para in paras:
        txt = textwrap.fill(para, 125)
        fig.text(x0, y, txt, fontsize=12, va="top", linespacing=1.55, color="0.15")
        y -= .031 * len(txt.splitlines()) + .03
    pdf.savefig(fig)
    plt.close(fig)

def storm_name(r):
    if isinstance(r.tc_name, str) and r.tc_name != "Unnamed" and (r.type == "tropical" or r.tc_km <= 600):
        return f"{'Hurricane ' if r.tc_status == 'HU' and r.type == 'tropical' else ''}{r.tc_name}" + (
            "" if r.type == "tropical" else f" remnants")
    return "tropical (unnamed)" if r.type == "tropical" else "non-tropical"


def storm_box(ax, cat, year, photo_date):
    """(c): the year's largest storms by peak runup, as a ruled table, and the storms up to the photograph."""
    ax.axis("off")
    yr = cat[cat.calendar_year == year].sort_values("rhigh_m", ascending=False)
    cols = (0, .25, .43, .58)
    tr = ax.transAxes
    rule = lambda y, lw=.6: ax.add_artist(Line2D([0, 1], [y, y], color="0.25", lw=lw, transform=tr))
    rule(1, .9)
    y = .975
    for x, h in zip(cols, ("Peak", "Runup", "Hours", "Storm")):
        ax.text(x, y, h, fontsize=9, fontweight="bold", va="top", transform=tr)
    rule(.93)
    y = .905
    for r in yr.head(STORMS_LISTED).itertuples():
        big = r.rhigh_m >= 3 or r.type == "tropical"
        name = textwrap.fill(storm_name(r), 17)
        kw = dict(fontsize=9, va="top", transform=tr, fontweight="bold" if big else "normal")
        for x, v in zip(cols, (f"{r.peak:%d %b}", f"{r.rhigh_m:.1f}", f"{r.raw_hours}", name)):
            ax.text(x, y, v, **kw)
        y -= .052 * (name.count("\n") + 1)
    rule(y + .012, .9)
    notes = [f"{len(yr)} storms in {year}; the {min(len(yr), STORMS_LISTED)} largest shown."]
    if photo_date is not None and photo_date > pd.Timestamp(f"{year + 1}-01-01"):
        later = cat[(cat.peak >= pd.Timestamp(f"{year + 1}-01-01")) & (cat.peak < photo_date)]
        if len(later):
            big = later.loc[later.rhigh_m.idxmax()]
            notes.append(f"{len(later)} more before the photograph; the largest {storm_name(big)}, "
                         f"{big.peak:%b %Y}, {big.rhigh_m:.1f} m.")
        else:
            notes.append("None more before the photograph.")
    notes.append("Runup: peak runup, m above MHW (berm 1.34 m). Bold: tropical, or runup of 3 m or more.")
    ax.text(0, y - .02, "\n".join(textwrap.fill(n, 44) for n in notes), fontsize=8.5, color="0.3", va="top",
            linespacing=1.45, transform=tr)


def road_mask(g, vintage):
    """NC-12 cells of one road line on domain g, in the survey arrays' frame (50 profiles, ocean first)."""
    f = ROAD_RASTER_ROOT / f"{vintage}/masks/domain_{g}_road_{vintage}.npy"
    m = np.squeeze(np.load(f))
    m = (np.isfinite(m) & (m > 0)).astype(float)
    return P.S.X.orient_ocean_right(m, P.S.X.OCEAN_LOC)[:, ::-1] > 0


def road_line(g, vintage):
    """The road's centre on each profile (a RoadLine: .crossings {profile: [rows]}, .segments [(k, 2) profile, row])."""
    m = road_mask(g, vintage)
    cross = {}
    for j in range(m.shape[0]):
        rows = np.flatnonzero(m[j])
        if rows.size:
            cross[j] = [float(r.mean()) for r in np.split(rows, np.flatnonzero(np.diff(rows) > 1) + 1)]
    return RoadLine(cross, m.shape[0])


def roads_for(g, year):
    """[(vintage, is_current)]: the 2008 line, or the 1978 line before a relocation of this domain (and after it,
    the 1978 line again as the earlier alignment)."""
    e = RELOCATIONS.get(g)
    if e is None:
        return [(2008, True)]
    return [(1978, True)] if year < e else [(2008, True), (1978, False)]


def road_kw(current, lw=1.5):
    return dict(color=ROAD_C, lw=lw if current else lw * .8, ls="-" if current else ROAD_OLD_LS, zorder=5)


def road_handles(gis_list):
    h = [Line2D([], [], **road_kw(True), label="NC-12")]
    ev = sorted({RELOCATIONS[g] for g in gis_list if g in RELOCATIONS})
    if ev:
        h.append(Line2D([], [], **road_kw(False), label=f"NC-12 before the {'/'.join(map(str, ev))} relocation"))
    return h


def model_on_raw(b, s, first_rows, d1_rows, d2_rows):
    """The model's ground at state s on each profile's lidar rows: {profile: (rows, m MHW)}."""
    shift = int(np.cumsum(np.asarray(b.ShorelineChangeTS, float))[s])
    dune = (np.asarray(b.DuneDomain, float)[s] + b._BermEl) * 10
    interior = np.asarray(b.DomainTS[s], float) * 10
    out = {}
    for j in d1_rows.index:
        rows = np.r_[[d1_rows[j] - shift, d2_rows[j] - shift], first_rows[j] - shift + np.arange(interior.shape[0])]
        out[j] = (rows.astype(int), np.r_[dune[j], interior[:, j]])
    return out


def median_profile(per_profile, d1, n_off):
    """Alongshore median elevation at each offset from the profile's 1996 pick (cells), offsets from STACK_X."""
    o0 = STACK_X[0] // 10
    stack = np.full((len(per_profile), n_off), np.nan)
    for k, (j, (rows, z)) in enumerate(per_profile.items()):
        idx = rows - d1[j] - o0
        ok = (idx >= 0) & (idx < n_off)
        stack[k, idx[ok]] = z[ok]
    return np.nanmedian(stack, axis=0)


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--gis", type=int, nargs=2, default=(9, 13), metavar=("FIRST", "LAST"))
    ap.add_argument("--name", default="buxton")
    ap.add_argument("--run", default=M.RUN)
    args = ap.parse_args()
    lo, hi = args.gis
    gis_list = list(range(lo, hi + 1))
    area = f"GIS {lo}–{hi}"

    rd = M.run_dir(args.run)
    meta = json.loads((rd / f"{rd.name}_run_metadata.json").read_text(encoding="utf-8"))
    first_model_year = int(meta["period"]["first_model_year"])
    window = (int(meta["period"]["start_year"]), int(meta["period"]["end_year"]))
    cascade = load_saved_cascade(rd / f"{rd.name}.npz")
    dom = HATTERAS_DOMAINS.for_total(len(cascade.barrier3d))
    arrays = dict(np.load(P.CACHE))
    picks = pd.read_csv(P.EXPORT / "dune_source_rows.csv")
    states = M.survey_states(first_model_year)
    surveys = [s for s in states if f"{s}_{lo}" in arrays]
    tab = pd.read_csv(M.OUT_ROOT / args.run / "supporting" / "model_dune_vs_lidar_domains.csv")
    prof = pd.read_csv(M.OUT_ROOT / args.run / "supporting" / "model_dune_vs_lidar_profiles.csv")
    storm_file = WORKSPACE / "data" / "hatteras_init" / meta["identity"]["storm_file"]
    storms = DC.big_storms(storm_file)
    obs = pd.read_csv(ow.OBSERVATIONS / "overwash_observations.csv", parse_dates=["Imagery_Date"])
    record = OV.images_in(window, obs.assign(Imagery_Date=obs.Imagery_Date.dt.strftime("%Y-%m-%d")))
    cat = pd.read_csv(WORKSPACE / "data" / "hatteras_init" / STORM_TYPES, parse_dates=["peak"])
    cat = cat[cat.calendar_year.between(first_model_year, window[1])]
    every_storm = OV.storm_dates(window, Path(str(storm_file).replace(".npy", "_summary.csv")))[1]

    def rows_of(g, k, col="full_source_row_zero_based"):
        return picks[(picks.domain == g) & (picks.dune_row == k)].set_index("alongshore_profile")[col]

    def designated(obs_id):
        o = obs[(obs.Obs_ID == obs_id) & obs.domain.between(lo, hi)].set_index("domain").overwash
        return {g: (None if g not in o.index or not np.isfinite(o[g]) else bool(o[g])) for g in gis_list}

    out = M.OUT_ROOT / args.run / "areas" / f"{args.name}_gis{lo}-{hi}.pdf"
    out.parent.mkdir(parents=True, exist_ok=True)
    apply_style()
    plt.rcParams.update({"font.family": "Arial", "axes.titleweight": "bold"})
    cmap_t = plt.get_cmap("terrain").copy()
    cmap_t.set_bad("0.8")
    fig_no = {1: 0, 2: 0, 3: 0}
    with PdfPages(out) as pdf:
        # ---------------- Section 1: position ----------------
        section_page(pdf, 1, "Dune position", [
            "What the figures show: for each domain, a map of the 1996 starting ground and of each of the nine lidar "
            "surveys, ocean at the bottom. Every panel covers the same ground, so the real dune can be followed from "
            "survey to survey.",
            "Black points: the 1996 dune picks, fixed in every panel. Open blue circles: where the model's two dune "
            "rows were in that survey's year; they move only when the model migrates its dune. Magenta line: NC-12; "
            "dashed, where the road ran before a relocation during the hindcast (1999 south of Buxton, GIS 9-14).",
            "If the real dune (the bright ridge) moves away from the blue circles, the model's dune is in the wrong "
            "place."])
        for g in gis_list:
            fig_no[1] += 1
            d1 = rows_of(g, 1)
            pg = prof[prof.gis == g]
            n_cross = arrays[f"start_{g}"].shape[1]
            lines = {v: road_line(g, v) for v in (1978, 2008)}
            road_rows = [r for v, _ in roads_for(g, 9999) + roads_for(g, 0) for rr in lines[v].crossings.values()
                         for r in rr]
            allr = np.r_[d1.values, pg.model_d1_row]
            top = max(int(allr.max()) + 18, int(max(road_rows, default=0)) + 4)
            r0, r1 = max(0, int(allr.min()) - 8), min(n_cross, top)
            fig, axes = plt.subplots(2, 5, figsize=PAGE, sharex=True, sharey=True,
                                     gridspec_kw=dict(hspace=.22, wspace=.05))
            for n, (ax, key) in enumerate(zip(axes.flat, ["start"] + surveys)):
                im = ax.imshow(arrays[f"{key}_{g}"][:, r0:r1].T * 1.0, cmap=cmap_t, vmin=P.VMIN, vmax=P.VMAX,
                               origin="lower", aspect="auto", interpolation="nearest",
                               extent=(-.5, 49.5, r0 - .5, r1 - .5))
                ax.scatter(d1.index, d1.values, s=5, color=C_PICK, lw=0, zorder=3)
                for v, cur in roads_for(g, 1996 if key == "start" else key):
                    for seg in lines[v].segments:
                        ax.plot(seg[:, 0], seg[:, 1], **road_kw(cur, 1.3))
                ax.set_ylim(r0 - .5, r1 - .5)
                letter = "abcdefghij"[n]
                if key == "start":
                    ax.set_title(f"({letter}) 1996 model start", fontsize=9.5, loc="left")
                else:
                    p = pg[pg.survey == key]
                    for col in ("model_d1_row", "model_d2_row"):
                        ax.scatter(p.profile, p[col], s=15, facecolor="none", edgecolor=C_MODEL, lw=.8, zorder=4)
                    ax.set_title(f"({letter}) {DC._months(states[key][1])} {key}", fontsize=9.5, loc="left")
                ax.tick_params(labelsize=8.5)
            for ax in axes[1]:
                ax.set_xlabel("Alongshore profile (10 m)", fontsize=9.5)
            for ax in axes[:, 0]:
                ax.set_ylabel("Cross-shore cell (10 m)", fontsize=9.5)
            fig.subplots_adjust(left=.06, right=.9, top=.89, bottom=.12)
            cb = fig.colorbar(im, cax=fig.add_axes((.915, .2, .011, .6)))
            cb.set_label("Elevation (m above MHW); grey, no data", fontsize=9.5)
            fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=3, color=C_PICK, label="1996 dune pick (front row)"),
                                Line2D([], [], ls="", marker="o", ms=6, mfc="none", mec=C_MODEL,
                                       label="Model dune rows")] + road_handles([g]),
                       loc="upper right", ncol=4, frameon=False, fontsize=9.5, bbox_to_anchor=(.9, .985))
            fig.suptitle(f"Figure 1.{fig_no[1]}. Dune position, GIS {g}", **TITLE_KW)
            caption(fig, f"Lidar surveys and the 1996 start for GIS {g}, ocean at the bottom. Run {rd.name}.")
            pdf.savefig(fig)
            plt.close(fig)

        # ---------------- Section 2: cross-sections ----------------
        section_page(pdf, 2, "Dune elevation through time", [
            "What the figures show: for each domain, a cross-section through the island in every lidar survey, as if "
            "cut from the ocean (left) to the sound (right). Each panel compares the real ground with the model's "
            "ground in the same year.",
            "Grey fill: the real ground (lidar). Blue line: the model's ground. Blue band: the model's two dune "
            "rows, the only cells in the model that grow as dune. Dashed grey line: the real ground in 1996, for "
            "reference, so change since the start shows as the gap between it and the grey fill. Magenta line: NC-12 "
            "(the median of its position on the 50 profiles); dashed, its alignment before a relocation during the hindcast.",
            "To make one cross-section stand for the whole domain, each is the median of the domain's 50 profiles, "
            "lined up on each profile's 1996 dune pick (0 m)."])
        n_off = (STACK_X[1] - STACK_X[0]) // 10
        xs = STACK_X[0] + 10 * np.arange(n_off)
        for g in gis_list:
            fig_no[2] += 1
            b = cascade.barrier3d[dom.gis_to_pad(g)]
            berm = b._BermEl * 10
            d1, d2, first = rows_of(g, 1), rows_of(g, 2), rows_of(g, 1, "interior_first_source_row")
            a0 = arrays[f"start_{g}"]
            z96 = median_profile({j: (np.arange(a0.shape[1]), a0[j]) for j in d1.index}, d1, n_off)
            lines = {v: road_line(g, v) for v in (1978, 2008)}
            road_x = {v: np.median([(c[0] - d1[j]) * 10 for j, c in lines[v].crossings.items()
                                    if len(c) == 1 and j in d1.index] or [np.nan]) for v in lines}
            fig, axes = plt.subplots(3, 3, figsize=PAGE, sharex=True, sharey=True,
                                     gridspec_kw=dict(hspace=.3, wspace=.05))
            for n, (ax, sv) in enumerate(zip(axes.flat, surveys)):
                a = arrays[f"{sv}_{g}"]
                zl = median_profile({j: (np.arange(a.shape[1]), a[j]) for j in d1.index}, d1, n_off)
                mm = model_on_raw(b, states[sv][0], first, d1, d2)
                zm = median_profile(mm, d1, n_off)
                ax.fill_between(xs, -3, zl, step="mid", color="0.78", lw=0)
                ax.step(xs, zl, where="mid", color="0.25", lw=.9)
                ax.step(xs, z96, where="mid", color="0.45", lw=.8, ls=(0, (3, 2)))
                ax.step(xs, zm, where="mid", color=C_MODEL, lw=1.6)
                dx = np.median([(mm[j][0][:2] - d1[j]) for j in d1.index], axis=0) * 10
                ax.axvspan(dx.min() - 5, dx.max() + 5, color=C_MODEL, alpha=.18, lw=0)
                ax.axhline(0, color="#4a90c2", lw=.7)
                ax.axhline(berm, color="0.4", lw=.6, ls=":")
                for v, cur in roads_for(g, sv):
                    if np.isfinite(road_x[v]):
                        ax.axvline(road_x[v], **road_kw(cur, 1.2))
                ax.set_title(f"({'abcdefghi'[n]}) {DC._months(states[sv][1])} {sv}", loc="left", fontsize=10)
                ax.set_xlim(*STACK_X)
                ax.set_ylim(-2, 9)
                ax.tick_params(labelsize=8.5)
            for ax in axes[-1]:
                ax.set_xlabel("Distance from the 1996 dune pick (m);  ocean ←   → sound", fontsize=9.5)
            for ax in axes[:, 0]:
                ax.set_ylabel("Elevation (m above MHW)", fontsize=9.5)
            fig.legend(handles=[Patch(fc="0.78", ec="0.25", label="Real ground (lidar)"),
                                Line2D([], [], color=C_MODEL, lw=1.6, label="Model ground"),
                                Patch(fc=C_MODEL, alpha=.18, label="Model dune rows"),
                                Line2D([], [], color="0.45", lw=.8, ls=(0, (3, 2)), label="Real ground, 1996"),
                                Line2D([], [], color="#4a90c2", lw=.7, label="MHW"),
                                Line2D([], [], color="0.4", lw=.6, ls=":", label="Berm")] + road_handles([g]),
                       loc="upper right", ncol=8, frameon=False, fontsize=9.5, bbox_to_anchor=(.99, .945))
            fig.suptitle(f"Figure 2.{fig_no[2]}. Cross-sections through time, GIS {g}", **TITLE_KW)
            fig.subplots_adjust(left=.06, right=.99, top=.87, bottom=.1)
            caption(fig, f"Median of the domain's 50 cross-shore profiles, aligned on each profile's 1996 dune pick. "
                    f"Run {rd.name}.", y=.015)
            pdf.savefig(fig)
            plt.close(fig)

        # ---------------- Section 3: overwash ----------------
        section_page(pdf, 3, "Overwash", [
            "What the figures show: one page per model year. (a) The model's elevation change over that year across "
            "the area, its domains side by side, ocean at the bottom: blue where the ground was raised (as by "
            "overwash deposition), red where it was lowered (erosion); the black outline is the model's dune rows. The "
            "model's overwash for each domain is printed under the map.",
            "(b) The next aerial photograph after that year's storms, turned to the same orientation (north to the "
            "right, ocean at the bottom), with the model domains outlined. NC-12 in magenta on both (a) and (b); "
            "dashed, its alignment before a relocation during the hindcast.",
            "Washover designations from the aerial overwash record (8-overwash-analysis): the squares above (a) give "
            "the record image whose interval holds that year's storms (red, washover; white, none; grey, not "
            "assessed)."])
        import geopandas as gpd
        dgeo = gpd.read_file(GIS_ROOT / "domains.geojson")
        dgeo = dgeo[dgeo.domain_id.between(lo, hi)].sort_values("domain_id")
        polys = list(dgeo.geometry)
        tA, W, H, to_uv, win = A.frame(polys, dgeo.crs)
        photos = {}
        road_lines = {g: {v: road_line(g, v) for v in (1978, 2008)} for g in gis_list}
        road_geo = {v: gpd.read_file(ROAD_LINE_ROOT / str(v) / f"nc12_{v}.geojson").to_crs(dgeo.crs).union_all()
                    for v in (1978, 2008)}

        def draw_road_on_photo(ax, year):
            for g, poly in zip(dgeo.domain_id, polys):
                for v, cur in roads_for(int(g), year):
                    part = road_geo[v].intersection(poly)
                    for ln in getattr(part, "geoms", [part]):
                        if ln.is_empty or not hasattr(ln, "coords"):
                            continue
                        uv = to_uv(np.array(ln.coords)[:, :2]) / 1000
                        ax.plot(uv[:, 0], uv[:, 1], **road_kw(cur, 1.4))
        nt = len(cascade.barrier3d[dom.gis_to_pad(lo)].QowTS)
        n_rows = MAP_ROWS[1] - MAP_ROWS[0]
        # Page grid: three panels of one height, aligned top and bottom; the photograph sets the height
        LEFT, GAP, RIGHT = .045, .035, .985
        w_map, w_tab = .34, .18
        w_ph = RIGHT - LEFT - w_map - w_tab - 2 * GAP
        h = min(w_ph * PAGE[0] * H / W / PAGE[1], .56)
        w_ph = h * PAGE[1] * W / H / PAGE[0]
        x_ph = LEFT + w_map + GAP + (RIGHT - LEFT - w_map - w_tab - 2 * GAP - w_ph) / 2
        BOT = .25 + (.56 - h) / 2           # a shorter row (a wide photograph) sits centred
        TOP = BOT + h
        rects = {"a": (LEFT, BOT, w_map, h), "b": (x_ph, BOT, w_ph, h), "c": (RIGHT - w_tab, BOT, w_tab, h)}
        km = (W * A.RES_M / 1000, H * A.RES_M / 1000)
        for s in range(1, nt):
            year = first_model_year - 1 + s
            fig_no[3] += 1
            fig = plt.figure(figsize=PAGE)
            axm, axp, axt = (fig.add_axes(rects[k]) for k in "abc")
            canvas = np.full((n_rows, 50 * len(gis_list)), np.nan)
            dune_mask = np.zeros_like(canvas, bool)
            q = []
            for k, g in enumerate(gis_list):
                b = cascade.barrier3d[dom.gis_to_pad(g)]
                d1, d2, first = rows_of(g, 1), rows_of(g, 2), rows_of(g, 1, "interior_first_source_row")
                now, before = model_on_raw(b, s, first, d1, d2), model_on_raw(b, s - 1, first, d1, d2)
                for j in d1.index:
                    za, zb = dict(zip(*now[j])), dict(zip(*before[j]))
                    base = d1[j] + MAP_ROWS[0]
                    for i in range(n_rows):
                        if base + i in za and base + i in zb:
                            canvas[i, k * 50 + j] = za[base + i] - zb[base + i]
                    for rr in now[j][0][:2]:
                        if 0 <= rr - base < n_rows:
                            dune_mask[rr - base, k * 50 + j] = True
                q.append(float(b.QowTS[s]))
            # Washover designations: the record image whose interval holds most of this year's storms
            rec = record[(record["from"].dt.year <= year) & (record.date.dt.year >= year)]
            if len(rec) > 1:
                sd = [pd.Timestamp(x) for x in every_storm.get(s, [])]
                n_in = [sum(r["from"] < x <= r.date for x in sd) for _, r in rec.iterrows()]
                rec = rec.iloc[[int(np.argmax(n_in))]]
            des = designated(rec.iloc[0].Obs_ID) if len(rec) else {g: None for g in gis_list}
            rec_txt = (f"record image of {rec.iloc[0].date:%d %b %Y} (covers {rec.iloc[0]['from']:%b %Y} – "
                       f"{rec.iloc[0].date:%b %Y})" if len(rec) else "no record image covers this year")

            # (a) Model elevation change
            ext = (0, len(gis_list), MAP_ROWS[0] * 10, MAP_ROWS[1] * 10)
            imm = axm.imshow(canvas, cmap="RdBu", norm=TwoSlopeNorm(0, -CHANGE_LIM, CHANGE_LIM), origin="lower",
                             aspect="auto", interpolation="nearest", extent=ext)
            axm.contour(np.linspace(ext[0], ext[1], canvas.shape[1]), np.linspace(ext[2], ext[3], n_rows),
                        dune_mask.astype(float), levels=[.5], colors="k", linewidths=.6)
            axm.set_facecolor("0.93")
            for k in range(1, len(gis_list)):
                axm.axvline(k, color="0.35", lw=.6)
            for k, g in enumerate(gis_list):
                d1 = rows_of(g, 1)
                for v, cur in roads_for(g, year):
                    for seg in road_lines[g][v].segments:
                        ok = np.isin(seg[:, 0].astype(int), d1.index)
                        if ok.any():
                            sg = seg[ok]
                            axm.plot(k + (sg[:, 0] + .5) / 50, (sg[:, 1] - d1[sg[:, 0].astype(int)].values + .5) * 10,
                                     **road_kw(cur, 1.3))
            axm.set_ylim(ext[2], ext[3])
            axm.set_xlim(ext[0], ext[1])
            axm.set_xticks(np.arange(len(gis_list)) + .5,
                           [f"GIS {g}\n{q[k]:.0f} m³/m" for k, g in enumerate(gis_list)], fontsize=9.5)
            axm.tick_params(axis="x", length=0, pad=4)
            axm.set_ylabel("Distance from the 1996 dune pick (m)", fontsize=9.5)
            axm.tick_params(axis="y", labelsize=8.5)
            # Designation squares in a strip just above the map, overwash values in a row below the labels
            for k, g in enumerate(gis_list):
                v = des[g]
                axm.plot(k + .5, 1.035, marker="s", ms=10, transform=axm.get_xaxis_transform(), clip_on=False,
                         mfc="0.7" if v is None else (C_WASH if v else C_NOWASH), mec="0.2", mew=.8)
            cax = fig.add_axes((LEFT, BOT - .125, w_map, .016))
            cb = fig.colorbar(imm, cax=cax, orientation="horizontal")
            cb.set_label("← erosion      Elevation change over the year (m)      deposition →", fontsize=9)
            cb.ax.tick_params(labelsize=8)

            # (b) The next georeferenced photograph after this year's storms
            nxt = next(((y, dt, src) for y, dt, src in A.YEARS if y > year or (y == year and A.MONTH[y] >= 10)), None)
            photo_date = None
            if nxt:
                y_p, dt, src = nxt
                photo_date = pd.Timestamp(dt.split("–")[-1])      # "26–27 Mar 2008" -> its last day
                if y_p not in photos:
                    photos[y_p] = A.read(A.files_for(y_p), tA, W, H, dgeo.crs, win)[0]
                axp.imshow(photos[y_p], extent=(0, km[0], 0, km[1]), interpolation="bilinear", aspect="auto")
                axp.set_facecolor("0.88")
                for g, poly in zip(dgeo.domain_id, polys):      # domain outlines only; washover is on the squares
                    uv = to_uv(np.array(poly.exterior.coords)) / 1000
                    axp.plot(uv[:, 0], uv[:, 1], color=C_OUTLINE, lw=1)
                    cc = to_uv(np.array(poly.centroid.coords))[0] / 1000
                    axp.text(cc[0], uv[:, 1].max() + .02, str(g), color=C_OUTLINE, ha="center",
                             va="bottom", fontsize=9.5, fontweight="bold")
                draw_road_on_photo(axp, y_p)
                axp.set_xlim(0, km[0])
                axp.set_ylim(0, km[1])
                photo_title = f"(b) Aerial photograph, {dt}"
                photo_sub = src
            else:
                axp.set_facecolor("0.93")
                axp.text(.5, .5, "No georeferenced photograph\nafter this year", ha="center", va="center",
                         transform=axp.transAxes, color="0.35")
                photo_title, photo_sub = "(b) Aerial photograph", "none available"
            axp.set_xticks([])
            axp.set_yticks([])

            # (c) Storms
            storm_box(axt, cat, year, photo_date)

            # Panel titles on one line, subtitles on the next, all at the same heights
            named = [DC.STORM_NAMES.get(lab, lab) for t_, lab in storms if int(t_) == year]
            for (x0, _, _, _), ttl, sub_ in (
                    (rects["a"], f"(a) Model elevation change, {year}",
                     "Squares: observed washover. Under each domain: model overwash" + (f"; {', '.join(named)}" if named else "")),
                    (rects["b"], photo_title, photo_sub),
                    (rects["c"], f"(c) Storms, {year}", "Model storm series, largest by peak runup")):
                fig.text(x0, TOP + .085, ttl, fontsize=11, fontweight="bold", va="bottom")
                fig.text(x0, TOP + .06, sub_, fontsize=8.5, color="0.35", va="bottom")
            leg = fig.legend(handles=[Patch(fc=C_WASH, ec="0.2", label="Washover designated"),
                                      Patch(fc=C_NOWASH, ec="0.2", label="None designated"),
                                      Patch(fc="0.7", ec="0.2", label="Not assessed"),
                                      Line2D([], [], color="k", lw=.8, label="Model dune rows")]
                                     + road_handles(gis_list),
                             loc="lower left", ncol=4, frameon=False, fontsize=9, handlelength=1.2,
                             title="Observed washover (aerial record), model dune rows and NC-12", title_fontsize=9,
                             alignment="left", bbox_to_anchor=(x_ph - .006, BOT - .14))
            fig.suptitle(f"Figure 3.{fig_no[3]}. Overwash, {year}, {area}", **TITLE_KW)
            caption(fig, f"Observed washover from the {rec_txt}. Run {rd.name}.")
            pdf.savefig(fig)
            plt.close(fig)
            print(f"  {year}", flush=True)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
