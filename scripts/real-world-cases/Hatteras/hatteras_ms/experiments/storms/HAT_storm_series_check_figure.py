"""
Is the storm series reasonable? One simple figure per check in 2-water-levels/7-summary/.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/storms/HAT_storm_series_check_figure.py

Hannah, 2026-12-09: "a figure per approach", kept simple. Nothing new is computed; each figure redraws a saved
result:
    1. still water: each storm's peak at the Cape Hatteras Fishing Pier gauge (8654400, hourly, 1997-2003) against
       Duck (8651370), which the series uses; 1-still-water/tables/storm_peaks_by_gauge.csv. Isabel from the 6-min record: the
       pier reached 1.71 m NAVD88 before it failed, Duck peaked at 1.72 m, so Isabel's pier value is a
       lower bound.
    2. run-up: the series' total water level (Duck + Stockdon from WIS) minus the FRF-measured 2% run-up level at
       Duck, Oct 2015-2024, per storm peak at slope 0.06 (duck_runup/tables/duck_runup_storm_peaks.csv), a 1:1 scatter
       like (1); the all-hours Hs >= 3 m bias from duck_runup_vs_series_by_slope.csv.
    3. dune response: per storm, where the lidar/imagery says the water reached on the dunes (Dennis face-erosion
       tops; Isabel Buxton and Florence separating levels; Floyd and Dorian dune toes of untouched profiles, an
       upper limit) against each slope's storm peak. The % score version is runup_scorecard.png.
Writes 2-water-levels/7-summary/figures/storm_check_1_still_water.png, storm_check_2_runup_frf.png,
storm_check_3_dune_response.png. The summary figure (storm_check_summary*.png, caption, panels) is in
3-env-forcings/3-storms/storm_checks/figures/ since 2026-12-17. All elevations m NAVD88.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-09
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import HAT_storm_lidar_runup as L  # noqa: E402
import HAT_storm_runup_figures as RF  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
W = L.STUDY / "2-water-levels"
FIGS = L.SUMMARY_DIR / "figures"
ISABEL_DUCK, ISABEL_PIER = 1.716, 1.71      # m NAVD88, 6-min peaks; the pier gauge failed at 14:18 UTC 18 Sep
STORMS_C = {"isabel": ("Isabel 2003\nBuxton–Avon", "#d73027"),
            "dennis": ("Dennis 1999", "#4575b4"),
            "floyd": ("Floyd 1999", "#1a9850")}
PEAK_C, HS3_C = "0.15", "#7b3294"
PUBLISHED_SKILL = 55                        # %, Stockdon et al. (2007), NC Outer Banks
NOTE_C = "0.4"
# -----------------------------------------------------------------------------


def new_fig(title, size=(7.5, 6)):
    plt.rcParams.update({"font.family": "Arial", "font.size": 11})
    fig, ax = plt.subplots(figsize=size)
    fig.suptitle(title, x=.03, ha="left", fontsize=13.5, fontweight="bold")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    return fig, ax


def slope_axis(ax):
    ax.axvspan(.0575, .0625, color="0.9", zorder=0)
    ax.set_xticks(L.SLOPES, [f"{x:.2f}" for x in L.SLOPES])
    ax.set_xlim(.037, .118)
    ax.set_xlabel("Beach slope used to build the storm series")


def save(fig, name, note):
    fig.text(.03, .02, note, fontsize=8.5, color=NOTE_C, va="bottom")
    out = FIGS / name
    fig.savefig(out, dpi=150, facecolor="white")
    plt.close(fig)
    print(f"  {out.name}")


def still_water():
    fig, ax = new_fig("Storm water level at Hatteras is close to Duck,\nthe gauge the storm series uses")
    draw_still_water(ax)
    fig.subplots_adjust(left=.13, right=.97, top=.86, bottom=.15)
    save(fig, "storm_check_1_still_water.png", "NOAA verified water levels, hourly peaks of each storm in the "
         "series. Isabel from the 6-minute record.")


def draw_still_water(ax):
    g = pd.read_csv(L.STILL_DIR / "tables" / "storm_peaks_by_gauge.csv").dropna(subset=["duck_peak", "hatteras_peak"])
    g = g[g.hatteras_peak > -1]
    # Isabel shown once, as the triangle (its hourly row stops when the gauge failed); as panel a of the summary
    g = g[~g.start.astype(str).str.startswith("2003-09-09")]
    lim = (.2, 2.1)
    ax.plot(lim, lim, color="0.6", ls="--", lw=1)
    ax.text(2.0, 2.04, "same at both", fontsize=9, color=NOTE_C, ha="right", rotation=45, rotation_mode="anchor")
    ax.scatter(g.duck_peak, g.hatteras_peak, s=34, color="0.3", edgecolor="white", lw=.5, zorder=3)
    ax.plot([ISABEL_DUCK], [ISABEL_PIER], "^", ms=11, color="#d73027", zorder=4)
    ax.annotate("", (ISABEL_DUCK, ISABEL_PIER + .25), (ISABEL_DUCK, ISABEL_PIER + .04),
                arrowprops=dict(arrowstyle="->", color="#d73027", lw=1.6))
    ax.text(ISABEL_DUCK - .05, ISABEL_PIER + .12, "Isabel 2003:\nHatteras gauge failed\nat 1.71 m, before the peak",
            ha="right", va="center", fontsize=9, color="#d73027")
    d = g.hat_minus_duck
    ax.text(.97, .04, f"{len(g)} storms, 1997–2003\nHatteras − Duck: median {d.median():+.2f} m, "
            f"RMSE {np.sqrt((d ** 2).mean()):.2f} m".replace("-", "−"), transform=ax.transAxes, ha="right",
            va="bottom", fontsize=10.5)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_aspect("equal")
    ax.set_xlabel("Duck storm peak (m NAVD88)")
    ax.set_ylabel("Hatteras storm peak (m NAVD88)")


def runup_frf():
    """Per storm, the series' peak run-up level at 0.06 against the FRF-measured one, like the still-water figure."""
    fig, ax = new_fig("Storm run-up: the 0.06 series runs below\nwhat was measured at Duck")
    draw_runup(ax)
    fig.subplots_adjust(left=.13, right=.97, top=.86, bottom=.17)
    save(fig, "storm_check_2_runup_frf.png", "Measured: FRF lidar 2% run-up level, Oct 2015–2024. Series: "
         "Duck gauge + Stockdon et al. (2006) run-up from WIS waves at slope 0.06,\nbuilt the same way as the "
         "1997–2009 storm series.")


def draw_runup(ax):
    p = pd.read_csv(L.DUCK_DIR / "tables" / "duck_runup_storm_peaks.csv").dropna(subset=["obs_peak"])
    t = pd.read_csv(L.DUCK_DIR / "tables" / "duck_runup_vs_series_by_slope.csv")
    big = t[(t.set == "WIS Hs >= 3 m") & np.isclose(t.slope, .06)].bias_m.iloc[0]
    d = p["pred_0.06"] - p.obs_peak
    lim = (1.4, 5.0)
    ax.plot(lim, lim, color="0.6", ls="--", lw=1)
    ax.text(4.9, 4.94, "same at both", fontsize=9, color=NOTE_C, ha="right", rotation=45, rotation_mode="anchor")
    ax.scatter(p.obs_peak, p["pred_0.06"], s=34, color="0.3", edgecolor="white", lw=.5, zorder=3)
    ax.text(.04, .96, f"{len(p)} storms, 2015\u20132024\nSeries is {abs(d.median()):.2f} m lower at the peaks "
            f"(median)\nIn all hours with waves \u2265 3 m: {abs(big):.2f} m lower", transform=ax.transAxes,
            ha="left", va="top", fontsize=10.5)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_aspect("equal")
    ax.set_xlabel("Measured storm peak run-up level, FRF Duck (m NAVD88)")
    ax.set_ylabel("Storm series peak run-up level, slope 0.06 (m NAVD88)")


def dune_response():
    """Where the lidar/imagery says the water reached on the dunes, per storm, against each slope's storm peak."""
    T = L.LIDAR_DIR / "tables"
    rows = []          # (label, evidence, lo, mid, hi, kind, {slope: Rhigh m NAVD88})
    p = pd.read_csv(T / "dennis_lidar_runup_profiles.csv")
    c = p[p.regime == "collision"].runup_est
    rows.append(("Dennis 1999", "whole island, lidar a year apart:\ntop of dune-face erosion", c.quantile(.25), c.median(),
                 c.quantile(.75), "reach", L.storm_rhigh(L.EVENTS["dennis"]["window"])))
    p = pd.read_csv(T / "floyd_lidar_runup_profiles.csv")
    t = p[p.regime == "swash"].toe_m
    rows.append(("Floyd 1999", f"whole island, lidar: {(p.regime == 'swash').mean():.0%} of dunes\nuntouched, run-up below the toe", t.quantile(.25), t.median(), t.quantile(.75), "below",
                 L.storm_rhigh(L.EVENTS["floyd"]["window"])))
    s = pd.read_csv(T / "isabel_lidar_runup_split.csv").set_index("area").loc["Buxton GIS 8-14"]
    rows.append(("Isabel 2003", "Buxton, lidar 5 days apart: level between\noverwashed and surviving dune crests",
                 s.runup_lo_m, None, s.runup_hi_m, "reach", L.storm_rhigh(L.EVENTS["isabel"]["window"])))
    f = pd.read_csv(L.MORPH_DIR / "tables" / "florence_extent_morph_scores.csv")
    rows.append(("Florence 2018", "whole island, mapped overwash: level between\noverwashed and surviving dune crests",
                 f.split_lo_m.iloc[0], None, f.split_hi_m.iloc[0], "reach", dict(zip(f.slope.round(2), f.rhigh_m))))
    d = pd.read_csv(L.MORPH_DIR / "tables" / "dorian_dem_profiles.csv")
    dg = pd.read_csv(L.MORPH_DIR / "tables" / "dorian_dem_scores.csv")
    t = d[d.regime == "swash"].toe_m
    rows.append(("Dorian 2019", f"whole island, DEMs 9 days apart: {(d.regime == 'swash').mean():.0%}\nof dunes untouched, run-up below the toe", t.quantile(.25), t.median(), t.quantile(.75), "below",
                 dict(zip(dg.slope.round(2), dg.rhigh_m))))

    fig, ax = new_fig("Where the water reached on the dunes, against each slope's storm peak", size=(11, 6.6))
    for i, (lab, ev, lo, mid, hi, kind, rh) in enumerate(rows):
        y = len(rows) - 1 - i
        if kind == "reach":
            ax.barh(y, hi - lo, left=lo, height=.5, color="0.8", zorder=1)
        else:
            ax.barh(y, hi - lo, left=lo, height=.5, color="white", ec="0.6", hatch="///", lw=.8, zorder=1)
            ax.annotate("", (lo - .35, y), (lo, y), arrowprops=dict(arrowstyle="->", color="0.5", lw=1.3))
        if mid is not None:
            ax.plot([mid, mid], [y - .25, y + .25], color="0.35", lw=2, zorder=2)
        for b in L.SLOPES:
            v = rh[round(b, 2)]
            ax.plot(v, y, "o", ms=12 if b == .06 else 9, color=L.SLOPE_C[b], mec="black" if b == .06 else "white",
                    mew=1.6 if b == .06 else .8, zorder=4)
        ax.text(1.42, y + .07, lab, ha="right", va="bottom", fontsize=11.5, fontweight="bold")
        ax.text(1.42, y - .03, ev, ha="right", va="top", fontsize=8.5, color=NOTE_C)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(1.45, 7.5)
    ax.set_xticks(np.arange(2, 7.6, .5))
    ax.set_ylim(-.7, len(rows) - .3)
    ax.grid(axis="x", color="0.93")
    ax.set_xlabel("Elevation (m NAVD88)")
    h = [plt.Line2D([0], [0], marker="o", ls="", ms=12 if b == .06 else 9, color=L.SLOPE_C[b],
                    mec="black" if b == .06 else "white", label=f"{b:.2f}" + (" (base)" if b == .06 else ""))
         for b in L.SLOPES]
    h += [plt.Rectangle((0, 0), 1, 1, color="0.8", label="Observed: where the water reached"),
          plt.Rectangle((0, 0), 1, 1, fc="white", ec="0.6", hatch="///", label="Observed: water stayed below this")]
    ax.legend(handles=h, ncol=4, frameon=False, fontsize=9, loc="upper center", bbox_to_anchor=(.42, 1.13),
              title="Storm peak at each beach slope", title_fontsize=9.5)
    fig.subplots_adjust(left=.27, right=.97, top=.8, bottom=.17)
    save(fig, "storm_check_3_dune_response.png", "Bars: middle half of the profiles (dark tick: median), or the "
         "separating level for Isabel and Florence. Hatched: dune toes of the untouched profiles, so run-up mostly "
         "stayed below them.\nStorm peak = Duck water level + Stockdon et al. (2006) run-up from WIS waves. Dennis's "
         "overwash at the Buxton and Rodanthe hot spots (crests 5.1\u20136.6 m) is above every slope. "
         "All m NAVD88.")


PUB_WATER = (   # Isabel 2003 peak ocean still water, m NAVD88: (label, value or (lo, hi), ours?, lower bound?)
    ("Duck gauge (used by our storm series)", 1.72, True, False),
    ("Cape Hatteras Pier gauge\n(failed before the peak)", 1.71, False, True),
    # read off their Fig. 4 (ADCIRC at the offshore corners of the XBeach mesh, ~2 km off Rodanthe-Avon; checked
    # 2026-12-09). Not stated in their text; the axis gives no datum, but their model-gauge comparison (Fig. 6) is
    # NAVD88. At the shoreline, with wave setup, ADCIRC reaches 2.1 m NAVD88 (text p. 14, Fig. 16): footnote only.
    ("Gharagozlou et al. (2020) model,\n~2 km off Rodanthe\u2013Avon", (1.6, 1.75), False, False),
    # Kurum, Edge, Mitasova, Overton, ICCE 2010 p. 4: ADCIRC (surge + tide, no waves) "maximum water elevation of
    # 1.8 meters" at the Isabel breach; same paragraph gives crests "above MSL", so likely MSL (checked 2026-12-09)
    ("Kurum et al. (2010) model, Isabel breach\nnear Hatteras village (datum likely MSL)", 1.8, False, False),
)
PUB_SLOPE = (   # beach slope, dune toe to MHW: (label, value, sd or None, ours?)
    ("Our storm series (base)", .06, None, True),
    # Doran et al. (2017) USGS lidar morphology over domains 1-90, mean of 6 surveys 2005-2019 (usgs_hatteras_slopes),
    # as panel e of the summary (Hannah 2026-12-10: the reference measured slope everywhere)
    ("Doran et al. (2017), USGS lidar 2005\u20132019,\nHatteras (6 surveys, mean \u00b1 1 sd)", .056, .011, False),
    ("USGS national assessment, North Carolina\n(Stockdon et al. 2013, mean \u00b1 1 sd)", .054, .026, False),
)
# O'Dea et al. (2025) Coastal Eng. 202:104822, p. 5: Stockdon (2006) with published coefficients "consistently
# under-predicted the measured runup magnitude, with a bias of 0.85 m over the entire study period" (FRF Duck lidar,
# 11 days around Hurricane Matthew, Oct 2016; hourly measured foreshore slope, mean ~1:12.5). Checked 2026-12-09.
ODEA_BIAS = -.85
OURS_C, PUB_C = "#7fcdbb", "0.3"


def pub_row(ax, y, lab, v, ours, arrow=False, sd=None, dx=.02, sign=False, fs=10):
    """One labelled row of a published-values strip: a dot (with optional sd whisker or lower-bound arrow) or a bar."""
    col = OURS_C if ours else PUB_C
    if isinstance(v, tuple):
        ax.plot(v, [y, y], color=col, lw=7, solid_capstyle="round")
        txt = f"{v[0]:.2f}–{v[1]:.2f}"
        x = v[1]
    else:
        if sd:
            ax.plot([v - sd, v + sd], [y, y], color=col, lw=2)
        ax.plot(v, y, "o", ms=12 if ours else 10, color=col, mec="black" if ours else "white", mew=1.5)
        if arrow:
            ax.annotate("", (v + 4 * dx, y), (v + dx * .6, y), arrowprops=dict(arrowstyle="->", color=col, lw=1.5))
        txt = f"{v:+.2f}" if sign else (f"{v:.3f}".rstrip("0") if v < 1 else f"{v:.2f}")
        x = v + (sd or 0) + (4 * dx if arrow else 0)
    ax.text(x + dx, y, txt + (" (lower bound)" if arrow else ""), va="center", fontsize=fs)
    ax.text(-.02, y, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=fs,
            fontweight="bold" if ours else "normal")


def pub_strip(ax, n):
    ax.set_yticks([])
    ax.set_ylim(-.6, n - .4)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="x", color="0.93")


def draw_pub_water(ax, fs=10):
    for i, (lab, v, ours, lb) in enumerate(PUB_WATER):
        pub_row(ax, len(PUB_WATER) - 1 - i, lab, v, ours, arrow=lb, dx=.012, fs=fs)
    ax.set_xlim(1.4, 2.0)
    ax.set_xlabel("Hurricane Isabel 2003, peak ocean water level (m NAVD88)")
    pub_strip(ax, len(PUB_WATER))


def draw_pub_slope(ax, fs=10, rows=PUB_SLOPE):
    for i, (lab, v, sd, ours) in enumerate(rows):
        pub_row(ax, len(rows) - 1 - i, lab, v, ours, sd=sd, dx=.002, fs=fs)
    ax.set_xlim(.02, .1)
    ax.set_xlabel("Beach slope, dune toe to MHW (no vertical datum)")
    pub_strip(ax, len(rows))


def draw_pub_runup(ax, fs=10):
    t = pd.read_csv(L.DUCK_DIR / "tables" / "duck_runup_vs_series_by_slope.csv")
    p = pd.read_csv(L.DUCK_DIR / "tables" / "duck_runup_storm_peaks.csv").dropna(subset=["obs_peak"])
    big = t[(t.set == "WIS Hs >= 3 m") & np.isclose(t.slope, .06)].bias_m.iloc[0]
    peaks = float((p["pred_0.06"] - p.obs_peak).median())
    rows = (("Our series, slope 0.06: storm peaks\n2015–2024 (median)", peaks, True),
            ("Our series, slope 0.06: all hours with\nwaves ≥ 3 m, 2015–2024 (mean)", big, True),
            ("O'Dea et al. (2025): Hurricane Matthew 2016,\nmeasured foreshore slope (~0.08)", ODEA_BIAS, False))
    for i, (lab, v, ours) in enumerate(rows):
        pub_row(ax, len(rows) - 1 - i, lab, v, ours, dx=.03, sign=True, fs=fs)
    ax.axvline(0, color="0.3", lw=1.2)
    ax.text(.01, 2.45, "matches", fontsize=9, color=NOTE_C, va="bottom")
    ax.set_xlim(-1.0, .2)
    ax.set_xlabel("Stockdon run-up minus measured run-up at Duck (m; a difference)")
    pub_strip(ax, len(rows))


PUB_NOTE = ("Gharagozlou et al. (2020): ADCIRC+SWAN offshore water level read from their Fig. 4 (2.1 m at the shoreline "
            "with wave setup, their Fig. 16). Kurum et al. (2010): ADCIRC surge + tide, no waves.\nStockdon et al. "
            "(2013), USGS OFR 2013-1130: mean slope dune toe to MHW, 2009–10 lidar.")


def published():
    """Our storm series against published / independent values: Isabel still water, beach slope, run-up at Duck."""
    plt.rcParams.update({"font.family": "Arial", "font.size": 11})
    fig, (a, b, c) = plt.subplots(3, 1, figsize=(9, 9.4), gridspec_kw=dict(hspace=.85, height_ratios=[4, 3, 3]))
    fig.suptitle("Our storm series against published values", x=.03, ha="left", fontsize=13.5, fontweight="bold")
    draw_pub_water(a)
    a.set_title("(a) Storm water level", loc="left", fontsize=11.5, fontweight="bold")
    draw_pub_slope(b)
    b.set_title("(b) Beach slope used for run-up", loc="left", fontsize=11.5, fontweight="bold")
    draw_pub_runup(c)
    c.set_title("(c) Stockdon run-up in storms at Duck: below the measured run-up", loc="left", fontsize=11.5,
                fontweight="bold")
    fig.subplots_adjust(left=.42, right=.95, top=.91, bottom=.16)
    save(fig, "storm_check_published.png", "(a) NOAA verified gauges (6-minute peaks). Gharagozlou et al. (2020): "
         "ADCIRC+SWAN offshore water level read from their Fig. 4;\nat the shoreline, with wave setup, it reaches "
         "2.1 m (their Fig. 16), part of the Stockdon run-up in our series.\nKurum et al. (2010): ADCIRC surge + "
         "tide, no waves. (b) Stockdon et al. (2013), USGS OFR 2013-1130, mean slope dune toe to MHW\nfrom "
         "2009–10 lidar; Doran et al. (2017), doi:10.5066/F7GF0S0Z, the same over the model domains.\n(c) FRF "
         "lidar-measured 2% run-up; O'Dea et al. (2025), Coastal Eng. 202:104822. MHW = 0.36 m NAVD88.")


COASTSAT = Path("D:/research/UNC/ch1_hatteras/gis_sources/coastsat_zenodo_15626280/shoreline_data")
COASTSAT_LOOKUP = Path("D:/research/UNC/ch1_hatteras/model_runs/data/hatteras_init/5-scr/2-transect-frame/"
                       "transect_domains/transect_domain_lookup.csv")


def coastsat_slope():
    """CoastSat beach-face slope (Vos et al. 2020 method; US East Coast release, doi:10.5281/zenodo.15626280) over the
    transects in model domains 1-90: mean, s.d., n. Added to panel d 2026-12-09 (Hannah)."""
    lk = pd.read_csv(COASTSAT_LOOKUP).dropna(subset=["domain_number"])
    lk = lk[lk.domain_number.between(1, 90)]
    sl = pd.concat(pd.read_csv(p, index_col=0) for p in COASTSAT.glob("usa_NC_00*/transect_coordinates_and_beach_slopes.csv"))
    b = lk.merge(sl, left_on="transect_id", right_on="Transect id")["Beach face slope"].dropna()
    return float(b.mean()), float(b.std()), len(b)


USGS_MORPH = L.OBS / "usgs_morphology" / "csv"
USGS_SURVEYS = {"05CNT04": 2005, "08CNT01": 2008, "09CNT03": 2009, "14CNT01": 2014, "17CNT01": 2017,
                "2019-310-DD": 2019}   # 03LTS01 (2003) covers Kitty Hawk-Duck only, not Hatteras


def usgs_hatteras_slopes():
    """Mean beach slope (dune toe to MHW shoreline) per USGS lidar survey over model domains 1-90 (Doran et al.,
    Lidar-derived beach morphology for U.S. sandy coastlines, doi:10.5066/F7GF0S0Z). Shoreline points are given the
    domain of the nearest CoastSat transect seaward point within 400 m. Added to panel d 2026-12-09 (Hannah)."""
    from scipy.spatial import cKDTree
    lk = pd.read_csv(COASTSAT_LOOKUP).dropna(subset=["domain_number"])
    tc = pd.concat(pd.read_csv(p, index_col=0) for p in COASTSAT.glob("usa_NC_00*/transect_coordinates_and_beach_slopes.csv"))
    t = lk.merge(tc, left_on="transect_id", right_on="Transect id")
    t = t[t.domain_number.between(1, 90)]
    c = np.cos(np.deg2rad(35.4))
    xy = lambda lon, lat: np.c_[lon * 111320 * c, lat * 110540]
    tree = cKDTree(xy(t["Longitude - Seawards point"].values, t["Latitude - Seawards point"].values))
    out = {}
    for fan, yr in USGS_SURVEYS.items():
        d = pd.read_csv(USGS_MORPH / f"{fan}_morphology.csv", low_memory=False)
        sl = d[(d.feature_type == "SL") & (d.slope > 0) & (d.slope < 900) & (d.lat < 900)]
        dist, _ = tree.query(xy(sl.lon.values, sl.lat.values))
        out[yr] = float(sl.slope[dist < 400].mean())
    return out


USGS_FORECAST = L.OBS / "data_search_2026-12-08" / "impacts" / "usgs_forecast_archive" / "hatteras_forecast_rows.csv"


def usgs_forecast_extreme():
    """USGS storm-impact forecast archive (doi:10.5066/P9Z362BC), Hatteras rows: EXTREME = surge + run-up (Stockdon
    with local slopes), m NAVD88, TIDE = 0 (tide not included), one pre-landfall NHC advisory per storm (Dorian:
    advisory 40, 3 Sep 2019). Kept: points within 400 m of a CoastSat transect seaward point in model domains 1-90.
    Returns {storm: (min, median, max, n)}. Added to panel b 2026-12-09 (Hannah)."""
    from scipy.spatial import cKDTree
    lk = pd.read_csv(COASTSAT_LOOKUP).dropna(subset=["domain_number"])
    tc = pd.concat(pd.read_csv(p, index_col=0) for p in COASTSAT.glob("usa_NC_00*/transect_coordinates_and_beach_slopes.csv"))
    t = lk.merge(tc, left_on="transect_id", right_on="Transect id")
    t = t[t.domain_number.between(1, 90)]
    c = np.cos(np.deg2rad(35.4))
    xy = lambda lon, lat: np.c_[lon * 111320 * c, lat * 110540]
    tree = cKDTree(xy(t["Longitude - Seawards point"].values, t["Latitude - Seawards point"].values))
    f = pd.read_csv(USGS_FORECAST)
    dist, _ = tree.query(xy(f.lon.values, f.lat.values))
    f = f[dist < 400]
    names = {"Joaquin_2015": "Joaquin 2015", "Matthew_2016": "Matthew 2016", "Florence_2018": "Florence 2018",
             "Dorian_2019": "Dorian 2019"}
    return {names[k]: (g.EXTREME.min(), g.EXTREME.median(), g.EXTREME.max(), len(g))
            for k, g in f.groupby("storm") if k in names}


# panel headers of the lab version (Hannah 2026-12-17): the question each panel answers; keys as in tidy()
QUESTIONS = {"a": "Can Duck stand in for Hatteras?",
             "x": "Did the gauges agree in Isabel, 2003? (UTC)",
             "b": "Is the series as high as water measured on Hatteras?",
             "c": "Is the Isabel (2003) peak right?",
             "d": "Is a beach slope of 0.06 reasonable?"}


def summary():
    """Both versions of the summary (Hannah 2026-12-09): storm_check_summary.png has a header line saying what the
    storm series is (shared without a caption); storm_check_summary_pub.png has no header (journal: the caption says
    it). Built at 7.5 in wide (full page width), 600 dpi. Panel b (Isabel water level at Duck and the Cape
    Hatteras Pier) fills the space under a (Hannah 2026-12-09: option 1 over a histogram of Hatteras - Duck)."""
    _summary(header=True, name="storm_check_summary.png", fill="isabel")
    _summary(header=False, name="storm_check_summary_pub.png", fill="isabel")
    _summary(header=True, name="storm_check_summary_lab.png", fill="isabel", questions=True)   # question headers
    _summary(header=False, name=None, single=True)   # each panel on its own (Hannah 2026-12-10)


def summary_fill_options(out_dir):
    """Previews for the space under panel a (Hannah 2026-12-09): 'isabel' = Isabel hourly water at Duck and the
    Cape Hatteras Pier; 'hist' = Hatteras - Duck storm-peak differences. Written to out_dir, not figures/."""
    for fill in ("isabel", "hist"):
        _summary(header=True, name=f"storm_check_summary_fill_{fill}.png", fill=fill, out_dir=Path(out_dir))


def _summary(header, name, fill=None, out_dir=None, single=False, order="v1", questions=False):
    """Journal-style 2 x 2 summary of the storm-series checks (Hannah 2026-12-09): neutral panel titles, findings
    in the caption (figures/storm_check_summary_caption.md: keep it in step), no on-figure footnote; no run-up-bias panel and no own-lidar slope."""
    # publication sizes (Hannah 2026-12-09): 7.5 in wide; 9 pt titles/axis labels, 8 pt ticks/legends/row labels,
    # 7 pt sources and notes
    T9, T8, T7 = 9, 8, 7
    plt.rcParams.update({"font.family": "Arial", "font.size": T8, "axes.labelsize": T9, "axes.titlesize": T9,
                         "xtick.labelsize": T8, "ytick.labelsize": T8, "legend.fontsize": T8, "axes.linewidth": .7,
                         "xtick.major.width": .7, "ytick.major.width": .7, "lines.linewidth": 1.2,
                         "mathtext.fontset": "custom", "mathtext.bf": "Arial:bold", "mathtext.rm": "Arial"})
    if single:   # each panel as its own 7.5 in figure (Hannah 2026-12-10): no letters, sources kept, no header
        figs = {}

        def one(key, h):
            f_ = plt.figure(figsize=(7.5, h), layout="constrained")
            figs[key] = f_
            return f_.subplots()
        a, x_, b, c, d = (one("a_still_water", 5.6), one("b_isabel_water_level", 3.2),
                          one("c_ocean_front", 6.6), one("d_isabel_peak", 3.0), one("e_beach_slope", 3.6))
        LET, fill = {}, "isabel"
    elif order == "v2":   # preview 2026-12-10: inputs then the test. Left: still water (a-c); right: slope (d), ocean front (e)
        fill = "isabel"
        fig = plt.figure(figsize=(7.5, 9.3 if header else 9.05), layout="constrained")
        top = bot = None
        left, right = fig.subfigures(1, 2, width_ratios=[.85, 1.15], wspace=.02)
        # each panel in its own subfigure: the strips' long row labels must not narrow the panels above/below them
        a, x_, c = [sf.subplots() for sf in left.subfigures(3, 1, height_ratios=[2.1, 1.3, 2.05], hspace=.02)]
        # the ocean-front legend in its own row: hung below the axes it is cut off at the figure's foot
        b, lg_ax, d = [sf.subplots() for sf in right.subfigures(3, 1, height_ratios=[2.75, 1.0, 1.75], hspace=.02)]
        lg_ax.axis("off")
        LET = {"a": "a", "x": "b", "c": "c", "b": "d", "d": "e"}   # Hannah 2026-12-10: ocean front top-right (d), slope below (e)
    else:
        fig = plt.figure(figsize=(7.5, (7.6 if header else 7.35) + (1.0 if fill else 0)), layout="constrained")
        top, bot = fig.subfigures(2, 1, height_ratios=[1.85 if fill else 1.4, 1], hspace=.03)
    if single or order == "v2":
        pass
    elif fill:   # a small panel under a; panels after a move down one letter
        # left and right columns as their own subfigures, so b's legend margin does not leave a gap under the
        # small panel
        left, right = top.subfigures(1, 2, width_ratios=[.85, 1.15], wspace=.02)
        a, x_ = left.subplots(2, 1, height_ratios=[2.45, 1.3])
        b = right.subplots()
        LET = {"a": "a", "x": "b", "b": "c", "c": "d", "d": "e"}
    else:
        a, b = top.subplots(1, 2, width_ratios=[.85, 1.15])   # b wider (Hannah 2026-12-09: final layout)
        LET = {}
    if not single and order != "v2":
        c, d = bot.subplots(1, 2, width_ratios=[.85, 1.15])
    grey, red = "0.3", "#d73027"
    MS_OURS, MS = 7.5, 5.5   # teal series marker / other markers, the same in every panel

    def tidy(ax, letter, title, ygrid=False):
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax._panel_letter = LET.get(letter, letter)   # drawn after layout, 10 pt bold (Hannah 2026-12-09)
        ax.set_title(QUESTIONS[letter] if questions else title, loc="left", pad=6)
        ax.grid(axis="x" if ygrid else "both", color="0.92", lw=.6)
        ax.set_axisbelow(True)
        ax.tick_params(length=3, width=.8)
        if ygrid:
            ax.tick_params(axis="y", length=0)

    SRC = header or single   # Hannah 2026-12-09: no source lines in the journal version; footnotes stay

    def source(ax, text, pub_text=None):
        text = text if SRC else pub_text
        if text:
            ax.text(.98, .02, text, transform=ax.transAxes, ha="right", va="bottom", fontsize=T7, color="0.35",
                    linespacing=1.25)

    def stats(ax, text):
        ax.text(.04, .96, text, transform=ax.transAxes, ha="left", va="top", fontsize=T7, linespacing=1.25,
                bbox=dict(fc="white", ec="0.75", lw=.5, boxstyle="round,pad=0.35"))

    # a: still water, Cape Hatteras Pier vs Duck
    g = pd.read_csv(L.STILL_DIR / "tables" / "storm_peaks_by_gauge.csv").dropna(subset=["duck_peak", "hatteras_peak"])
    g = g[g.hatteras_peak > -1]
    # Isabel's hourly Hatteras record stops when the gauge failed (1.41 m); Isabel is shown once, as the triangle
    g = g[~g.start.astype(str).str.startswith("2003-09-09")]
    lim = (.2, 2.1)
    a.plot(lim, lim, color="0.55", ls="--", lw=.9, zorder=1)
    a.text(.29, .35, "1:1", color="0.45", fontsize=T7, rotation=45, rotation_mode="anchor")
    a.scatter(g.duck_peak, g.hatteras_peak, s=16, color=grey, edgecolor="white", lw=.35, zorder=3)
    a.plot([ISABEL_DUCK], [ISABEL_PIER], "^", ms=MS + 1, color=red, mec="white", mew=.5, zorder=4)
    a.annotate("", (ISABEL_DUCK, ISABEL_PIER + .22), (ISABEL_DUCK, ISABEL_PIER + .05),
               arrowprops=dict(arrowstyle="-|>", color=red, lw=1.1, mutation_scale=9))
    a.text(ISABEL_DUCK + .06, ISABEL_PIER - .05, "Isabel 2003\n(gauge failed)", color=red, fontsize=T7, va="top")
    dd = g.hat_minus_duck
    stats(a, f"{len(g)} storms, 1997–2003\nHatteras \u2212 Duck: median\n{dd.median():+.2f} m, "
             f"RMSE {np.sqrt((dd ** 2).mean()):.2f} m".replace("-", "−"))
    a.set(xlim=lim, ylim=lim, xlabel="Duck storm peak (m NAVD88)",
          ylabel="Hatteras storm peak (m NAVD88)")
    a.set_aspect("equal")
    a.set_xticks(np.arange(.5, 2.01, .5))
    a.set_yticks(np.arange(.5, 2.01, .5))
    tidy(a, "a", "Storm peak water level, Hatteras vs Duck")
    if single:
        source(a, "Data: NOAA CO-OPS verified hourly water levels, 8651370, 8654400")
    if fill == "isabel":   # hourly water through Isabel; the pier record stops when the gauge failed
        gd = L.OBS / "noaa_gauges"
        for sid, col, lab in (("8651370", OURS_C, "Duck"), ("8654400", grey, "Cape Hatteras Pier")):
            q = pd.read_csv(gd / f"{sid}_2003_hourly_navd88.csv", parse_dates=[0])
            q.columns = [c_.strip() for c_ in q.columns]
            q = q[(q["Date Time"] >= "2003-09-16") & (q["Date Time"] < "2003-09-21")]
            x_.plot(q["Date Time"], q["Water Level"], color=col, lw=1.4 if sid == "8651370" else 1.1, label=lab,
                    zorder=3 if sid == "8651370" else 2)
            if sid == "8654400":
                last = q.dropna(subset=["Water Level"]).iloc[-1]
        t_fail = pd.Timestamp("2003-09-18 14:18")
        x_.plot([last["Date Time"], t_fail], [last["Water Level"], ISABEL_PIER], ls=":", color=red, lw=1.1, zorder=3)
        x_.plot(t_fail, ISABEL_PIER, "^", ms=MS + 1, color=red, mec="white", mew=.5, zorder=4)
        x_.annotate("gauge failed", (t_fail, ISABEL_PIER), xytext=(-6, 0), textcoords="offset points", ha="right",
                    va="center", fontsize=T7, color=red)
        import matplotlib.dates as mdates
        x_.xaxis.set_major_locator(mdates.DayLocator())
        x_.xaxis.set_major_formatter(mdates.DateFormatter("%d Sep"))
        x_.set(ylabel="Water level (m NAVD88)", ylim=(-.6, 2.4))
        x_.legend(loc="upper right", frameon=False, fontsize=T7, handlelength=1.4, borderaxespad=.2)
        tidy(x_, "x", "Hurricane Isabel water level, 2003 (UTC)")
        if single:
            source(x_, "Data: NOAA CO-OPS verified hourly water levels, 8651370, 8654400")
    elif fill == "hist":   # spread of the Hatteras - Duck differences behind a's median and RMSE
        bins = np.arange(-.8, .41, .05)
        x_.hist(g.hat_minus_duck, bins=bins, color=grey, edgecolor="white", lw=.5, zorder=3)
        x_.axvline(0, color="0.55", ls="--", lw=.9, zorder=2)
        x_.axvline(dd.median(), color=red, lw=1.2, zorder=4)
        x_.annotate(f"median {dd.median():+.2f} m".replace("-", "−"), (dd.median(), 1), xycoords=("data", "axes fraction"),
                    xytext=(-5, -2), textcoords="offset points", ha="right", va="top", fontsize=T7, color=red,
                    bbox=dict(fc="white", ec="none", pad=.5))
        x_.set(xlabel="Hatteras − Duck storm peak (m)", ylabel="Storms", xlim=(-.8, .4))
        tidy(x_, "x", "Hatteras minus Duck, 43 storms")

    # b: Hatteras ocean-front water against the series (Hannah 2026-12-09: replaces the Duck FRF run-up panel, which
    # tested run-up at Duck, a steeper beach (~0.09), not Hatteras). Every record is a floor for run-up at the beach:
    # pier/beach sensor peaks (USGS STN; unfiltered maxima include wave crests; Irene = Avon Pier storm tide, USGS OFR
    # 2012-1022) and ocean-side high-water marks behind the dune. Oregon Inlet sensor left out (inlet, outside the
    # domains). Series = Duck still water + Stockdon Rhigh per slope (HAT_hwm_vs_series.py tables).
    h = pd.read_csv(L.HWM_DIR / "tables" / "hwm_vs_series.csv")
    sb = pd.read_csv(L.HWM_DIR / "tables" / "hwm_vs_series_by_storm.csv").set_index("storm")
    h = h[h.kind.isin(["ocean", "ocean_waves", "ocean_tide"]) & ~h.site.fillna("").str.contains("Oregon Inlet")]
    # Sandy Bay mark (Matthew, 2.32 m) left out (Hannah 2026-12-17): rated poor, USGS lists its water body as Pamlico
    # Sound, and it equals Matthew's motel mark; the marks shown are then all at the Buxton motel
    h = h[~h.site.fillna("").str.contains("Sandy Bay")]
    # Sensor peaks re-read from the posted STN data files (Hannah 2026-12-09, HAT_stn_sensor_peaks.py ->
    # stn_sensor_peaks.csv): highest UNFILTERED water (wave crests included) for every storm, so Dorian now matches
    # Matthew/Florence (STN's own Dorian peaks are filtered storm tides). Sensors that stayed dry are left out
    # (peak < 0.15 m above their dry reading: Frisco Joaquin/Matthew, motel Joaquin/Florence). Joaquin files hold only
    # the filtered storm tide, so its pier peaks stay the STN published ones (8.89/8.21 ft, no calc note; the motel's
    # published 5.7 ft is its high-water mark, sensor dry). Irene = Avon Pier storm tide (OFR 2012-1022).
    sp = pd.read_csv(L.HWM_DIR / "tables" / "stn_sensor_peaks.csv")
    sp = sp[sp.peak_unfiltered_m.notna() & (sp.peak_unfiltered_m - sp.dry_reading_m >= .15)]
    sp = pd.DataFrame(dict(storm=sp.storm, z=sp.peak_unfiltered_m,
                           site=sp.site.map({"AvonPier": "Avon Fishing Pier", "RodanthePier": "Rodanthe Pier",
                                             "Frisco": "Frisco beach", "Motel": "Lighthouse View Motel"})))
    keep = (h.kind != "ocean_waves") | ((h.storm == "Joaquin 2015") & h.site.str.contains("Pier"))
    h = pd.concat([h[keep & ~((h.kind == "ocean_waves") & ~h.storm.eq("Joaquin 2015"))], sp], ignore_index=True)
    # high-water marks keep kind "ocean" -> behind the dune; sensor rows have no kind
    h["kind"] = h["kind"].fillna("sensor")
    # Irene dropped (Hannah 2026-12-09): only a pier storm tide and no USGS forecast
    storms = ["Joaquin 2015", "Matthew 2016", "Florence 2018", "Dorian 2019"]
    # Frisco beach sensor (NCDAR12729) that stayed dry = ceiling for water there (Hannah 2026-12-09). Elevations m NAVD88
    # from the FEV sensor pages: Matthew 13.251 ft tapedown, "no water recorded above sensor"; Dorian 10.01 ft, "did not
    # indicate that this sensor became submerged" but the pipe end was buried in sand and the ground rose 8.9 -> 10.72 ft;
    # Joaquin: no tapedown, "no water at this site", elevation = the file's dry reading (4.036 m, same bracket height as
    # Matthew). Joaquin's second Frisco sensor (5015, Hobo WL) has no sensor elevation on its page: not used.
    # The Frisco parking-lot sensor (NCDAR18739, "Site 2 Parking Lot", wet: Matthew 2.19 m, Dorian 2.06 m) is sound-side
    # flooding, not ocean run-up: kind "sound", dropped by the ocean filter; named in the caption (Hannah 2026-12-09).
    FC = usgs_forecast_extreme()
    # Dorian's dry reading (10.01 ft = 3.05 m) dropped 2026-12-10 (Hannah): the pipe end was buried in sand, so the
    # sensor may have been covered rather than left dry, and it cannot act as a ceiling. Named in the caption.
    FRISCO_DRY = {"Joaquin 2015": 4.036, "Matthew 2016": 13.251 * .3048}
    # Hannah 2026-12-09: title as the question, a note on the "at least" logic, no Duck still-water line, series at
    # 0.06 only (open circles for other slopes dropped, Hannah 2026-12-09: too much in the panel)
    # thin teal line = series at slopes 0.04-0.10 (Hannah 2026-12-09), dot = 0.06
    slopes = [.04, .06, .10]
    HWM_C = "0.15"   # surveyed high-water marks (Hannah 2026-12-17: own symbol, Laura asked about them; grayscale)
    SURF_C, BAR_C = "0.62", "0.88"   # surf dots and forecast bars kept apart in tone (Hannah 2026-12-09)
    for i, st in enumerate(storms):
        r = h[h.storm == st]
        # symbols by where the record sits (Hannah 2026-12-09): surf (piers), beach (Frisco deck over the dune field),
        # behind the dune (Buxton motel carport sensor + high-water marks, Sandy Bay mark). STN site notes checked.
        loc = np.where(r.site.fillna("").str.contains("Pier"), "surf",
                       np.where(r.site.fillna("").str.contains("Frisco"), "beach", "behind"))
        loc = np.where(r.kind == "ocean", "mark", loc)   # kind "ocean" = surveyed mark; sensors have other kinds
        b.plot([i - .15] * (loc == "surf").sum(), r.z[loc == "surf"], "o", ms=MS, color=SURF_C, mec="white",
               mew=.5, zorder=3)
        b.plot([i - .15] * (loc == "beach").sum(), r.z[loc == "beach"], "o", ms=MS, color="0.15", mec="white",
               mew=.5, zorder=3)
        b.plot([i - .15] * (loc == "behind").sum(), r.z[loc == "behind"], "s", ms=MS - .5, mfc="white", mec="0.35",
               mew=1, zorder=3)
        # marks left of the sensors; two at the same height (Matthew: motel and Sandy Bay, 2.32 m) side by side
        seen = []
        for z in r.z[loc == "mark"]:
            b.plot(i - .27 - .12 * sum(abs(z - z_) < .05 for z_ in seen), z, "D", ms=MS - .7, color=HWM_C, mec="white",
                   mew=.5, zorder=3)
            seen.append(z)
        if st in FC:   # USGS forecast range along the model domains (surge + run-up, no tide); tick = median
            lo, md, hi, _ = FC[st]
            b.plot([i, i], [lo, hi], color=BAR_C, lw=6, solid_capstyle="butt", zorder=1)
            b.plot([i - .045, i + .045], [md, md], color="0.4", lw=1, zorder=2)
        if st in FRISCO_DRY:   # beach sensor stayed dry: water there stayed below it (a ceiling)
            b.plot(i - .15, FRISCO_DRY[st], "v", ms=MS + .5, color="0.15", mec="white", mew=.5, zorder=3)
            if st == "Dorian 2019":
                b.text(i - .25, FRISCO_DRY[st], "sensor\nburied", ha="right", va="center", fontsize=T7,
                       color="0.35")
        rh = [sb.loc[st, f"rhigh_{x:.2f}"] for x in slopes]
        b.plot([i + .15] * 2, [rh[0], rh[2]], color=OURS_C, lw=1.5, solid_capstyle="butt", zorder=3)
        b.plot(i + .15, rh[1], "o", ms=MS_OURS, color=OURS_C, mec="black", mew=1, zorder=4)
        if i == 0:
            for x, v in ((.04, rh[0]), (.10, rh[2])):
                b.text(i + .21, v, f"{x:.2f}", va="center", fontsize=T7, color="0.35")
    from matplotlib.lines import Line2D
    blank = Line2D([], [], ls="", marker="")
    # no group headings (Hannah 2026-12-17: the dry sensor, an upper limit, sat under "lower limit"); left = measured,
    # right = estimated; what each record can test is in the caption. Behind-dune records are not limits on run-up: at
    # the motel the water peaked with the sound, not the ocean, in Matthew (10:04 UTC; sound 09:40-10:11, piers
    # 17:29-19:15) and Dorian (15:15; sound 15:23-15:41), so they are likely sound-side flooding
    hand = [Line2D([], [], ls="", marker="o", ms=MS, color=SURF_C, mec="white"),
            Line2D([], [], ls="", marker="o", ms=MS, color="0.15", mec="white"),
            Line2D([], [], ls="", marker="v", ms=MS + .5, color="0.15", mec="white"),
            Line2D([], [], ls="", marker="s", ms=MS - .5, mfc="white", mec="0.35", mew=1),
            Line2D([], [], ls="", marker="D", ms=MS - .7, color=HWM_C, mec="white", mew=.5),
            (Line2D([], [], ls="", marker="|", ms=13, mew=1.5, color=OURS_C),
             Line2D([], [], ls="", marker="o", ms=MS_OURS, color=OURS_C, mec="black", mew=1)),
            (Line2D([], [], ls="", marker="|", ms=13, mew=6, color=BAR_C),
             Line2D([], [], ls="", marker="_", ms=7, mew=1, color="0.4")),
            blank, blank, blank]
    labs = ["Pier sensors (surf)",
            "Frisco sensor (beach)",
            "Frisco sensor, dry (water below)",
            "Buxton motel sensor (behind dune)",
            "Buxton motel high-water marks (HWM)",
            "Storm series, slope 0.06\n(line: slopes 0.04–0.10)",
            "USGS forecast, no tide\n(bar: range; tick: median)",
            "", "", ""]
    leg_host, leg_kw = ((lg_ax, dict(loc="center", bbox_to_anchor=(.5, .5))) if order == "v2" else
                        (b, dict(loc="upper center", bbox_to_anchor=(.5, -.15))))
    leg = leg_host.legend(hand, labs, **leg_kw, ncol=2, fontsize=T8, frameon=True,
                   fancybox=True, framealpha=1, edgecolor="0.75", borderpad=.7, handletextpad=.4,
                   columnspacing=1.5, labelspacing=.45, borderaxespad=0)
    leg.get_frame().set_linewidth(.5)   # boxed like a's stats box (Hannah 2026-12-09)
    right_col = leg._legend_handle_box.get_children()[1]   # the blanks only fill the column split: drop their rows
    right_col._children = right_col._children[:2]
    leg._legend_handle_box.align = "top"   # both columns start level
    b.set_xticks(range(len(storms)), [s_.replace(" ", "\n") for s_ in storms])
    b.tick_params(axis="x", length=0)
    b.set(xlim=(-.6, len(storms) - .4), ylim=(1.5, 6.1), ylabel="Peak water level (m NAVD88)")
    tidy(b, "b", "Storm peak water on the Hatteras ocean front")
    if SRC:
        b.text(.02, .985, "Data: USGS Short-Term Network (STN)\nsensors and high-water marks;\nforecast: USGS "
               "storm-impact archive,\ndoi:10.5066/P9Z362BC", transform=b.transAxes, ha="left", va="top",
               fontsize=T7, color="0.35", linespacing=1.25)

    # c, d: strips; labels as y tick labels, ours outlined teal, others grey
    def strip(ax, rows, xlim, xlabel, dx, fmt):
        n = len(rows)
        for i, (v, ours, extra) in enumerate(rows):
            y = n - 1 - i
            col = OURS_C if ours else grey
            if isinstance(v, tuple):
                ax.plot(v, [y, y], color=col, lw=4, solid_capstyle="round", zorder=3)
                txt, x = f"{fmt(v[0])}–{fmt(v[1])}", v[1]
            else:
                if extra.get("sd"):
                    ax.plot([v - extra["sd"], v + extra["sd"]], [y, y], color=col, lw=1.4, zorder=2)
                if extra.get("open"):
                    ax.plot(v, y, "o", ms=MS, mfc="white", mec=col, mew=1.1, zorder=4)
                else:
                    col = extra.get("color", col)
                    ax.plot(v, y, extra.get("marker", "o"), ms=MS_OURS if ours else MS + (1 if extra.get("marker")
                                                                                          else 0),
                            color=col, mec="black" if ours else "white", mew=1 if ours else .5, zorder=4)
                x, txt = v + extra.get("sd", 0), fmt(v)
                if extra.get("many"):   # one small open dot per survey, joined by a thin line; big dot = their mean
                    ax.plot([min(extra["many"]), max(extra["many"])], [y, y], color=col, lw=.8, zorder=2)
                    ax.plot(extra["many"], [y] * len(extra["many"]), "o", ms=3.8, mfc="white", mec=col, mew=.9,
                            zorder=3)
                    x, txt = max(extra["many"]), txt + " (mean)"
                gap = 6 if ours or extra.get("open") else 4
                if extra.get("lower"):   # arrow from the triangle, sized in points
                    from matplotlib.text import OffsetFrom
                    off = OffsetFrom(ax.transData, (v, y), unit="points")
                    ax.annotate("", xy=(20, 0), xycoords=off, xytext=(4, 0), textcoords=off,
                                arrowprops=dict(arrowstyle="-|>", color=col, lw=1.1, mutation_scale=8, shrinkA=0,
                                                shrinkB=0))
                    x, txt, gap = v, txt + " (lower bound)", 24
            if isinstance(v, tuple):
                gap = 4
            ax.annotate(txt, (x, y), xytext=(gap, 0), textcoords="offset points", va="center", fontsize=T8)
        ax.set_yticks(range(n)[::-1], [r[2]["label"] for r in rows])
        for lab, r in zip(ax.get_yticklabels()[::-1][::-1], rows):
            lab.set_fontweight("bold" if r[1] else "normal")
        ax.set_ylim(-.7, n - .3)
        ax.set_xlim(xlim)
        ax.set_xlabel(xlabel)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)

    strip(c, ((1.72, True, dict(label="Duck gauge\n(used by the series)")),
              (1.71, False, dict(label="Cape Hatteras Pier gauge", lower=True, marker="^", color=red)),
              ((1.6, 1.75), False, dict(label="Gharagozlou et al. (2020),\nADCIRC model")),
              (1.8, False, dict(label="Kurum et al. (2010),\nADCIRC model*"))),
          (1.5, 1.9), "Peak ocean water level (m NAVD88)", .01, lambda v: f"{v:.2f}")
    tidy(c, "c", "Hurricane Isabel (2003) peak water level", ygrid=True)
    c.set_ylim(-1.35, 3.6)
    if order == "v2":
        c.set_ylim(-2.0, 3.6)
    source(c, ("Data (a–c): NOAA CO-OPS 8651370, 8654400;\n" if order == "v2" else
               "Data (a, b, d): NOAA CO-OPS 8651370, 8654400;\n" if fill and not single else
               "Data: NOAA CO-OPS 8651370, 8654400; ") + ("Gharagozlou et al. (2020), Fig. 4;\nKurum et al. (2010). "
              "*Datum not stated;\nlikely MSL" if order == "v2" else "Gharagozlou et al. (2020), Fig. 4; Kurum et al.\n"
              "(2010). *Datum not stated; likely MSL"), pub_text="*Datum not stated; likely MSL")
    cs_mean, cs_sd, cs_n = coastsat_slope()
    usgs = usgs_hatteras_slopes()
    strip(d, ((.06, True, dict(label="Storm series")),
              # labels: source, then data / years / place (Hannah 2026-12-09: make the sources clearer)
              (.054, False, dict(label="Stockdon et al. (2013), USGS\nlidar 2009–10, all of North Carolina",
                                 sd=.026)),
              (round(float(np.mean(list(usgs.values()))), 3), False,
               dict(label="Doran et al. (2017), USGS data release\nlidar 2005–2019 (6 surveys), Hatteras",
                    many=list(usgs.values()))),
              # Stockdon et al. (2007) Table 1, p. 10: mean slope dune toe (or berm) to MHW, 1997 lidar, Masonboro,
              # Hutaff and Topsail islands (southern NC, not the Outer Banks), whole area 0.055 (0.02)
              (.055, False, dict(label="Stockdon et al. (2007)\nlidar 1997, southern North Carolina", sd=.02)),
              (round(cs_mean, 3), False, dict(label="Vos et al. (2020) method, CoastSat\n"
                                                    "satellite shorelines, Hatteras*", sd=cs_sd))),
              # Wetzell (2003) assumed 0.08 removed 2026-12-09 (Hannah)
          (.02, .1), "Beach slope", .002, lambda v: f"{v:.3f}".rstrip("0"))
    tidy(d, "d", "Beach slope used for run-up", ygrid=True)
    # context on the paper (Hannah 2026-12-09), checked in OFR 2013-1130: method p. 7, Table 1 p. 20, mean-slope
    # rationale p. 23
    d.set_ylim(-1.45, 4.5)
    # the other slopes run in the sensitivity tests (Hannah 2026-12-09): small open dots on the storm-series row
    others = [b_ for b_ in L.SLOPES if not np.isclose(b_, .06)]
    d.plot(others, [4] * len(others), "o", ms=MS - .5, mfc="white", mec=OURS_C, mew=1.2, zorder=3)
    d.set_xlim(.02, .105)
    for t_ in d.texts:   # the 0.06 value label would sit on the 0.07 dot: put it above the dot
        if t_.get_text() == "0.06":
            t_.set_position((.06, 4.22))
            t_.set_ha("center")
            t_.set_va("bottom")
    if SRC:
        d.text(.0625, 3.7, "open circles: also tested in the sensitivity runs", ha="center", va="top", fontsize=T7,
               color="0.35")
    d.text(.99, .01, "Dot: mean; bar: ± 1 s.d. Lidar: dune toe to MHW shoreline.\n*Beach face at the water line" +
           ("; CoastSat data doi:10.5281/zenodo.15626280" if SRC else ""),
           transform=d.transAxes, ha="right", va="bottom", fontsize=T7, color="0.35", linespacing=1.25)
    # source definitions for panel d are in the caption (box removed 2026-12-09: no room with five rows)

    # the figure is shared without its caption (Hannah 2026-12-09): say what the storm series is
    if single:   # titles start at the y tick labels' left edge, no letters
        for (key, f_), ax in zip(figs.items(), (a, x_, b, c, d)):
            f_.canvas.draw()
            rnd = f_.canvas.get_renderer()
            f_.set_layout_engine("none")
            bb = ax.yaxis.get_tightbbox(rnd)
            ax._left_title.set_x(ax.transAxes.inverted().transform((bb.x0, 0))[0])
            out_ = (out_dir or L.CHECKS_FIGS / "storm_check_summary_panels")
            out_.mkdir(exist_ok=True)
            # c's legend hangs below the axes and the layout engine does not keep room for it: crop to content
            f_.savefig(out_ / f"storm_check_panel_{key}.png", dpi=600, facecolor="white",
                       **(dict(bbox_inches="tight", pad_inches=.06) if key == "c_ocean_front" else {}))
            plt.close(f_)
            print(f"  storm_check_panel_{key}.png")
        plt.rcParams.update(plt.rcParamsDefault)
        return
    if header:   # sharing version only; in a journal this goes in the caption
        fig.suptitle("Storm series: NOAA Duck gauge 8651370 water level + Stockdon et al. (2006) 2% run-up from USACE "
                     "Wave Information Study (WIS)\nstation ST63228 waves, beach slope 0.06. All elevations m NAVD88.",
                     x=.012, ha="left", fontsize=T8, color="0.2", linespacing=1.3)
    # panel letters and titles start at each panel's left edge (tick labels included), so they line up
    fig.canvas.draw()
    wide = fill and order != "v2"
    if wide:   # the legend's width narrowed the ocean-front panel: stretch it to the beach-slope panel's right edge
        d_right = d.get_window_extent().x1
    rnd = fig.canvas.get_renderer()
    fig.set_layout_engine("none")
    for sub in ((top, bot) if top else ()) + ((left, right) if fill else ()):
        sub.set_layout_engine("none") if hasattr(sub, "set_layout_engine") else None
    if wide:
        p_, bw = b.get_position(), b.get_window_extent()
        b.set_position([p_.x0, p_.y0, p_.width * (d_right - bw.x0) / bw.width, p_.height])
    for ax in (a, b, c, d) + ((x_,) if fill else ()):
        bb = ax.yaxis.get_tightbbox(rnd)
        x_ax = ax.transAxes.inverted().transform((bb.x0, 0))[0]
        ax._left_title.set_x(x_ax)
    for row in (((a, b),) if order == "v2" else ((a, b), (c, d))):
        fig.canvas.draw()
        ys = [ax_._left_title.get_window_extent(rnd).y0 for ax_ in row]
        for ax_, y0 in zip(row, ys):
            if max(ys) - y0 > .5:
                ax_._autotitlepos = False
                ax_._left_title.set_y(ax_._left_title.get_position()[1] + (max(ys) - y0) / ax_.bbox.height)
    # panel letters: 10 pt bold, where the title started; the title moves right to make room. Titles in one column
    # start at the same x first, so the letters line up down each column.
    fig.canvas.draw()
    for col in (((a, x_, c), (b, d)) if order == "v2" else (((a, x_, c) if fill else (a, c)), (b, d))):
        x0s = [ax_._left_title.get_window_extent(rnd).x0 for ax_ in col]
        for ax_, x0 in zip(col, x0s):
            ax_._left_title.set_x(ax_._left_title.get_position()[0] + (min(x0s) - x0) / ax_.bbox.width)
    for ax in (a, b, c, d) + ((x_,) if fill else ()):
        shift = 15 / 72 * fig.dpi / ax.bbox.width   # 15 pt in axes fraction
        ax._left_title.set_x(ax._left_title.get_position()[0] + shift)
        ax.annotate(ax._panel_letter, xy=(0, 0), xycoords=ax._left_title, xytext=(-15, 0),
                    textcoords="offset points", ha="left", va="bottom", fontsize=10, fontweight="bold")
    if wide:   # legend box from the panel letter to the end of the axis (Hannah 2026-12-17)
        fig.canvas.draw()
        x0 = b.transAxes.inverted().transform((b._left_title.get_window_extent(rnd).x0 - 15 / 72 * fig.dpi, 0))[0]
        leg.set_loc("upper left")
        leg.set_bbox_to_anchor((x0, -.15, 1 - x0, 0), transform=b.transAxes)
        leg._mode = "expand"
        fig.canvas.draw()
        lb, ab, db = leg.get_frame().get_window_extent(rnd), b.get_window_extent(), d.get_window_extent()
        print(f"  legend {lb.x0:.1f}-{lb.x1:.1f}, panel c axis ends {ab.x1:.1f}, panel e axis ends {db.x1:.1f} px")
    out = (out_dir or L.CHECKS_FIGS) / name
    fig.savefig(out, dpi=600, facecolor="white")
    plt.close(fig)
    plt.rcParams.update(plt.rcParamsDefault)
    print(f"  {out.name}")


def runup_by_slope():
    """Panel b of the summary for every slope tested (Hannah 2026-12-09): series run-up at each slope against the FRF
    lidar run-up, same 57 storm peaks, same style. Reference figure, not part of the summary."""
    plt.rcParams.update({"font.family": "Arial", "font.size": 9, "axes.labelsize": 9.5, "axes.titlesize": 10,
                         "xtick.labelsize": 8.5, "ytick.labelsize": 8.5, "axes.linewidth": .8,
                         "mathtext.fontset": "custom", "mathtext.bf": "Arial:bold", "mathtext.rm": "Arial"})
    p = pd.read_csv(L.DUCK_DIR / "tables" / "duck_runup_storm_peaks.csv").dropna(subset=["obs_peak"])
    t = pd.read_csv(L.DUCK_DIR / "tables" / "duck_runup_vs_series_by_slope.csv")
    fig, axs = plt.subplots(2, 3, figsize=(10.5, 7.6), layout="constrained", sharex=True, sharey=True)
    lim = (1.4, 6.0)
    for k, (ax, b_) in enumerate(zip(axs.flat, L.SLOPES)):
        col = f"pred_{b_:.2f}" if f"pred_{b_:.2f}" in p else f"pred_{b_}"
        d_ = p[col] - p.obs_peak
        big = t[(t.set == "WIS Hs >= 3 m") & np.isclose(t.slope, b_)].bias_m.iloc[0]
        ax.plot(lim, lim, color="0.55", ls="--", lw=.9, zorder=1)
        ax.scatter(p.obs_peak, p[col], s=18, color="0.3", edgecolor="white", lw=.4, zorder=3)
        ax.text(.04, .96, (f"median difference {d_.median():+.2f} m\nRMSE {np.sqrt((d_ ** 2).mean()):.2f} m\n"
                           f"all hours, H$_s$ ≥ 3 m: {big:+.2f} m").replace("-", "−"),
                transform=ax.transAxes, ha="left", va="top", fontsize=8,
                bbox=dict(fc="white", ec="0.75", lw=.6, boxstyle="round,pad=0.35"))
        base = np.isclose(b_, .06)
        ax.set_title(rf"$\mathbf{{{'abcdef'[k]}}}$   Slope {b_:.2f}" + ("  (used in the series)" if base else ""),
                     loc="left", pad=6)
        ax.set(xlim=lim, ylim=lim)
        ax.set_aspect("equal")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.grid(color="0.92", lw=.6)
        ax.set_axisbelow(True)
        ax.tick_params(length=3, width=.8)
        if base:
            for s in ("left", "bottom"):
                ax.spines[s].set_color(OURS_C)
                ax.spines[s].set_linewidth(2)
    for ax in axs[1]:
        ax.set_xlabel("Measured run-up, FRF Duck (m NAVD88)")
    for ax in axs[:, 0]:
        ax.set_ylabel("Storm series run-up,\nStockdon et al. (2006) (m NAVD88)")
    fig.suptitle(f"Storm peak run-up at Duck, 2015–2024, for each slope tested ({len(p)} storms; "
                 "data: USACE FRF lidar wave run-up, 2% exceedance)", x=.01, ha="left", fontsize=10.5)
    out = FIGS / "storm_check_runup_by_slope.png"
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    plt.rcParams.update(plt.rcParamsDefault)
    print(f"  {out.name}")


def main():
    still_water()
    runup_frf()
    dune_response()
    published()
    summary()
    runup_by_slope()


if __name__ == "__main__":
    main()
