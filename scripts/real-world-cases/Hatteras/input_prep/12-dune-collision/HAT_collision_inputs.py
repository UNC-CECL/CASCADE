"""
The dune-collision module's inputs: dune toes from the lidar, the hourly total water level, and the collision
rule calibrated on the 1996-2009 surveys. Writes data/hatteras_init/12-dune-collision/ (D:).

    python scripts/real-world-cases/Hatteras/input_prep/12-dune-collision/HAT_collision_inputs.py toes
    python scripts/real-world-cases/Hatteras/input_prep/12-dune-collision/HAT_collision_inputs.py twl
    python scripts/real-world-cases/Hatteras/input_prep/12-dune-collision/HAT_collision_inputs.py calibrate
    python scripts/real-world-cases/Hatteras/input_prep/12-dune-collision/HAT_collision_inputs.py empirical

Moved 2026-12-04 out of modules/dune-collision/4-hindcast/1-calibration-1996-2009/HAT_dune_collision.py,
which imports everything here back, so its toes/twl/calibrate/empirical actions and `H.survey_table()` etc. in
the collision scripts still work. Until then calibrate and empirical wrote their figures and
collision_empirical.csv into the collision study folder; they now go into 12-dune-collision/ (figures/).

toes       per survey, domain and 10 m cell, on the 1996-start dune windows: the crest as
           HAT_survey_dune_crests.py finds it, the beach start (first cell above 0.5 m MHW) and the toe,
           the point between them farthest below the straight line from the beach start to the crest
           (the maximum-distance-below-line definition). Also the start's own arrays, the toe the model
           would use. Writes dune_toes.csv
twl        the hourly total water level the storm series is built from (Duck gauge + Stockdon R2% on WIS
           ST63228, slope 0.06, as historical_storm_creation_v3_HAT.py), checked against the series' peaks.
           Writes twl_hourly_1996_2009.csv
calibrate  for each pair of consecutive surveys, the cells the water never overtopped between them: the
           observed crest change against the exposure sum((TWL - toe)^2 dt / Tp) from the cell's toe (the
           median over the surveys that pass the toe screen), and the Cs that fits. Writes
           collision_calibration_cells.csv, collision_calibration.csv and figures/collision_calibration.png
empirical  the same cells in the terms of Long et al. (2014): crest lowering over pre-storm crest (dz/D_high)
           against R_high/D_high and against beach width, and the fit dz/D_high = a max(0, 1 - W / W0) on the
           storm intervals. Writes collision_empirical.csv, collision_empirical_fit.csv and
           figures/collision_empirical.png

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-10-26 (moved here 2026-12-04)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve()
# Hatteras/ holds the scripts; data/ and output/ live in the workspace on D: (hatteras_paths)
_HAT_DIR = next(_p for _p in _HERE.parents if (_p / "hatteras_paths.py").exists())
if str(_HAT_DIR) not in sys.path:
    sys.path.insert(0, str(_HAT_DIR))
from hatteras_paths import WORKSPACE as PROJECT_ROOT  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
# The calibration's inputs (toes, hourly TWL, the fits): model inputs, in data/ since 2026-12-04
INPUTS = PROJECT_ROOT / "data" / "hatteras_init" / "12-dune-collision"
START = "1996-start"
SURVEY_CRESTS = (PROJECT_ROOT / "data" / "hatteras_init" / "1-barrier3d-domains" / START
                 / "3-survey-crests" / "survey_dune_crests.csv")
STORM_SUMMARY = (PROJECT_ROOT / "data" / "hatteras_init" / "3-env-forcings" / "3-storms" / "hindcast_storms"
                 / "1997_2009" / "1997_2009_storms_v3_240_summary.csv")
MHW_NAVD88_M = 0.36
TWL_START, TWL_END = "1996-01-01 00:00:00", "2009-12-31 23:00:00"
BEACH_SLOPE = 0.06               # as the storm series
DUNE_WIDTH_M = 20.0              # Barrier3D's two 10 m dune cells
MIN_BEACH_CELLS = 2              # toe needs a beach start at least this many cells seaward of the crest
# The calibration's toe: per cell, the median over the surveys of the toes that pass the screen. Not each
# survey's own: the 1998 grid puts 38% of its toes on the wet beach (median 1.7 m, some below 0 m NAVD88),
# and it is the survey before Dennis
TOE_SURVEYS_EXCLUDED = (1998,)
TOE_MIN_M_NAVD88 = 1.0           # above the beach start (0.86 m NAVD88)
TOE_BELOW_CREST_M = 0.5          # and at least this far below the crest
# Fit on the storm intervals without the post-Isabel repairs (2001-2004) inside them; all intervals as well
FIT_INTERVALS = ("1996-1997", "1997-1998", "1998-1999", "1999-2000", "2000-2001", "2004-2005", "2005-2009")
# Empirical scaling: fit on the intervals with a storm signal in the crests (Dennis; 2004-05), each less its
# median change on beaches wider than this
EMPIRICAL_INTERVALS = ("1998-1999", "2004-2005")
BACKGROUND_BEACH_WIDTH_M = 60.0
# calibrate's and empirical's figures
FIGURES = INPUTS / "figures"


# Toes

# Beach start, crest and toe per profile (m MHW, ocean first): the input step's picker
# (input_prep/9-dune-toes/HAT_dune_toes.py), so the calibration and the runner read one rule.
# Until 2026-11-03 this was a copy of it, with the chord to the highest crest (deepest dip); since, the chord runs
# to the first dune (FOREDUNE_DROP_M there)
def crest_and_toe(z, i0, i1, X):
    p = str(_HAT_DIR / "input_prep" / "9-dune-toes")
    if p not in sys.path:
        sys.path.insert(0, p)
    import HAT_dune_toes
    return HAT_dune_toes.crest_and_toe(z, i0, i1, X)


def toes():
    sys.path.insert(0, str(_HAT_DIR / "input_prep" / "1-barrier3d-domains" / "3-survey-crests"))
    import HAT_survey_dune_crests as S
    import json
    import rasterio
    X, tv = S.X, S.tv
    prod, surveys = S.STARTS[START]
    # The hand-picked windows: CURRENT's if it has them, else v3's (fab_manual, CURRENT since 2026-12-04, has none)
    windows = json.loads(tv.picks_dir(START).joinpath(
        f"HAT_dune_search_windows_{tv.window_picks_version(START)}.json").read_text(encoding="utf-8"))
    frames = {g: S.frame(START, g, windows) for g in range(1, 91)}
    clips = S.product(prod).gapfill_1m
    grids = {g: S.clip_grid(clips / f"clip_domain_{g}_filled.tif") for g in range(1, 91)}
    offsets = S.SURVEY_VERTICAL_OFFSET_M.get(START, {})
    rows = []

    def add(survey, g, z, i0, i1):
        r = crest_and_toe(z, i0, i1, X)
        for cell in range(50):
            rows.append(dict(survey=survey, gis=g, cell=cell,
                             crest_m_navd88=r["crest"][cell] + MHW_NAVD88_M,
                             toe_m_navd88=r["toe"][cell] + MHW_NAVD88_M,
                             beach_width_m=(r["crest_idx"][cell] - r["beach_start_idx"][cell]) * 10,
                             toe_to_crest_m=(r["crest_idx"][cell] - r["toe_idx"][cell]) * 10))

    # The start's own arrays: the dunes the model starts from
    for g in range(1, 91):
        shear, c0, i0, i1 = frames[g]
        z = S.profiles(np.load(tv.npy_dirs(START)[0] / f"domain_{g}.npy").astype(float), shear, c0)
        add("start", g, z, i0, i1)
    print("start arrays done", flush=True)
    for year, (kind, path, flown, state, note) in surveys.items():
        files = sorted(path.parent.glob(path.name)) if "*" in path.name else [path]
        srcs = [rasterio.open(f) for f in files]
        try:
            unit = "m" if kind == "mosaic" else S.unit_of(srcs, START, grids)[0]
            scale = S.US_FT if unit == "ft" else 1.0
            for g in range(1, 91):
                shear, c0, i0, i1 = frames[g]
                on_clip = (S.mosaic_on_clip(srcs[0], grids[g]) if kind == "mosaic"
                           else S.raster_on_clip(srcs, grids[g]))
                z = S.profiles(S.downsample(on_clip * scale + offsets.get(year, 0.0)), shear, c0)
                # The survey's windows follow the dune, as the crest script moved them (2026-11-03)
                add(year, g, z, *S.survey_windows(START, year, g, i0, i1))
        finally:
            for s in srcs:
                s.close()
        print(f"{year} done", flush=True)
    t = pd.DataFrame(rows)
    # The crest script's spike screen: keep its status beside each survey cell
    sc = pd.read_csv(SURVEY_CRESTS)[["survey", "gis", "cell", "status", "crest_m_navd88"]]
    sc["survey"] = sc.survey.astype(str)
    t["survey"] = t.survey.astype(str)
    t = t.merge(sc.rename(columns={"crest_m_navd88": "crest_script_m_navd88"}), on=["survey", "gis", "cell"],
                how="left")
    t.loc[t.survey == "start", "status"] = "ok"
    INPUTS.mkdir(parents=True, exist_ok=True)
    t.round(3).to_csv(INPUTS / "dune_toes.csv", index=False)
    same = (t.crest_m_navd88 - t.crest_script_m_navd88).abs()
    print(f"crest check against survey_dune_crests.csv: max |difference| {same.max():.4f} m")
    ok = t[(t.status == "ok") & t.toe_m_navd88.notna()]
    print(ok.groupby("survey")[["toe_m_navd88", "crest_m_navd88", "beach_width_m"]].median().round(2))
    print(f"wrote {INPUTS / 'dune_toes.csv'}")


# Hourly total water level

def twl(slope=BEACH_SLOPE, summary=None, name="twl_hourly_1996_2009.csv"):
    from site_layer import hat_env_forcings as env
    summary = summary or STORM_SUMMARY
    w = pd.read_csv(env.DUCK_GAUGE_FILE, index_col="t", parse_dates=True)["v"]
    wis = pd.read_csv(env.WIS_FILE, index_col="time", parse_dates=True)[["waveHs", "waveTp"]]
    idx = pd.date_range(TWL_START, TWL_END, freq="h")
    df = pd.DataFrame({"water_level": w.reindex(idx), "Hs": wis.waveHs.reindex(idx),
                       "Tp": wis.waveTp.reindex(idx)}).dropna()
    # Stockdon et al. (2006) R2%, as historical_storm_creation_v3_HAT.calculate_r2_percent
    L0 = 9.81 * df.Tp ** 2 / (2 * np.pi)
    setup = 0.35 * slope * np.sqrt(df.Hs * L0)
    swash = np.sqrt((0.75 * slope * np.sqrt(df.Hs * L0)) ** 2 + (0.06 * np.sqrt(df.Hs * L0)) ** 2)
    df["R2"] = 1.1 * (setup + swash / 2)
    df["TWL"] = df.water_level + df.R2
    # Check: each storm's peak in the series is the peak of these hours
    ev = pd.read_csv(summary, parse_dates=["StartTime", "EndTime"])
    peak = np.array([df.TWL.loc[a:b].max() for a, b in zip(ev.StartTime, ev.EndTime)])
    diff = peak - (ev.Rhigh * 10 + MHW_NAVD88_M)
    print(f"{len(df)} hours; storm peaks against the series: max |difference| {np.nanmax(np.abs(diff)):.4f} m "
          f"over {len(ev)} events")
    INPUTS.mkdir(parents=True, exist_ok=True)
    df.round(4).to_csv(INPUTS / name, index_label="time")
    print(f"wrote {INPUTS / name}")


# Calibration

# The survey rows that passed the crest script's screen
def survey_table():
    t = pd.read_csv(INPUTS / "dune_toes.csv")
    t = t[(t.survey != "start") & (t.status == "ok")].copy()
    t["survey"] = t.survey.astype(int)
    return t


# Per cell, the median toe over the surveys whose toe passes the screen (m NAVD88)
def cell_toes(t):
    good = t[~t.survey.isin(TOE_SURVEYS_EXCLUDED) & (t.toe_m_navd88 > TOE_MIN_M_NAVD88)
             & (t.toe_m_navd88 < t.crest_m_navd88 - TOE_BELOW_CREST_M)]
    return good.groupby(["gis", "cell"]).toe_m_navd88.median().rename("toe_cell_m_navd88")


# The model's storm series: peak Rhigh (m NAVD88), period (s) and duration (h) per storm
def storm_table():
    st = pd.read_csv(STORM_SUMMARY, parse_dates=["StartTime", "EndTime"])
    return st.assign(rhigh_m_navd88=st.Rhigh * 10 + MHW_NAVD88_M)


# Per cell, the Larson exposure sum((Rhigh - toe)^2 duration / T) over the given storms (m^2)
def storm_exposure(storms, toe):
    excess = np.clip(storms.rhigh_m_navd88.to_numpy()[None, :] - toe[:, None], 0, None)
    return (excess ** 2 * (storms.duration * 3600.0 / storms.period).to_numpy()[None, :]).sum(axis=1)


# First and last day flown, from "YYYY-MM" or "YYYY-MM to YYYY-MM"
def flown_span(flown):
    parts = flown.split(" to ")
    first = pd.Timestamp(parts[0] + "-01")
    last = pd.Timestamp(parts[-1] + "-01") + pd.offsets.MonthEnd(0) + pd.Timedelta(hours=23)
    return first, last


def calibrate():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from site_layer.hat_figure_style import apply_style, record_caption
    apply_style()

    t = survey_table()
    toe_cell = cell_toes(t)
    print(f"per-cell toe: {len(toe_cell)} cells, median {toe_cell.median():.2f}, "
          f"10-90% {toe_cell.quantile(0.1):.2f}-{toe_cell.quantile(0.9):.2f} m NAVD88")
    flown = pd.read_csv(SURVEY_CRESTS).groupby("survey").flown.first()
    h = pd.read_csv(INPUTS / "twl_hourly_1996_2009.csv", index_col="time", parse_dates=True)
    storms = storm_table()
    years = sorted(t.survey.unique())
    cells, summary = [], []
    for a, b in zip(years[:-1], years[1:]):
        t0, t1 = flown_span(flown[a])[1], flown_span(flown[b])[0]
        hh = h.loc[t0:t1]
        pa = t[t.survey == a].set_index(["gis", "cell"])
        pb = t[t.survey == b].set_index(["gis", "cell"])
        j = pa.join(pb[["crest_m_navd88"]], rsuffix="_b", how="inner").join(toe_cell, how="inner").dropna(
            subset=["toe_cell_m_navd88", "crest_m_navd88", "crest_m_navd88_b"])
        twl_max = hh.TWL.max()
        # Not overtopped: the water never reached the earlier crest
        j = j[j.crest_m_navd88 > twl_max].copy()
        # Exposure, m^2: sum over hours of (TWL - toe)^2 * 3600 s / Tp
        toe = j.toe_cell_m_navd88.to_numpy()[:, None]
        excess = np.clip(hh.TWL.to_numpy()[None, :] - toe, 0, None)
        j["exposure_m2"] = (excess ** 2 * 3600.0 / hh.Tp.to_numpy()[None, :]).sum(axis=1)
        j["hours_above_toe"] = (excess > 0).sum(axis=1)
        # The same per storm, as the model sees it: each storm's peak Rhigh held over its duration
        ss = storms[(storms.StartTime >= t0) & (storms.StartTime <= t1)]
        j["exposure_storm_m2"] = storm_exposure(ss, j.toe_cell_m_navd88.to_numpy())
        j["crest_loss_m"] = j.crest_m_navd88 - j.crest_m_navd88_b
        j["interval"] = f"{a}-{b}"
        j["years"] = (t1 - t0).days / 365.25
        cells.append(j.reset_index())
        summary.append(dict(interval=f"{a}-{b}", years=round(j.years.iloc[0], 2), twl_max_m_navd88=round(twl_max, 2),
                            cells=len(j), toe_median=j.toe_cell_m_navd88.median(),
                            hours_above_toe_median=j.hours_above_toe.median(),
                            exposure_median_m2=j.exposure_m2.median(),
                            crest_loss_median_m=j.crest_loss_m.median()))
    c = pd.concat(cells, ignore_index=True)
    s = pd.DataFrame(summary).set_index("interval")

    # Fit dH = (4 Cs / W) E - g * years: Cs the collision coefficient, g the net growth between surveys
    A = np.column_stack([4 * c.exposure_m2 / DUNE_WIDTH_M, -c.years])
    cs_all, g_all = np.linalg.lstsq(A, c.crest_loss_m, rcond=None)[0]
    # The same on domain medians per interval, which damps the lidar's cell-to-cell noise
    d = c.groupby(["interval", "gis"]).agg(exposure_m2=("exposure_m2", "median"), years=("years", "first"),
                                           crest_loss_m=("crest_loss_m", "median")).reset_index()
    A = np.column_stack([4 * d.exposure_m2 / DUNE_WIDTH_M, -d.years])
    cs_every, _ = np.linalg.lstsq(A, d.crest_loss_m, rcond=None)[0]
    fit = d.interval.isin(FIT_INTERVALS).to_numpy()
    cs_dom, g_dom = np.linalg.lstsq(A[fit], d.crest_loss_m[fit], rcond=None)[0]
    # Per interval, the growth term held at the island fit
    s["cs_interval"] = [
        float(np.sum(4 * x.exposure_m2 / DUNE_WIDTH_M * (x.crest_loss_m + g_dom * x.years))
              / np.sum((4 * x.exposure_m2 / DUNE_WIDTH_M) ** 2)) if (x.exposure_m2 > 0).any() else np.nan
        for _, x in d.groupby("interval", sort=False)]
    c["predicted_loss_m"] = 4 * cs_dom * c.exposure_m2 / DUNE_WIDTH_M - g_dom * c.years
    d["predicted_loss_m"] = 4 * cs_dom * d.exposure_m2 / DUNE_WIDTH_M - g_dom * d.years
    r_cells = np.corrcoef(c.predicted_loss_m, c.crest_loss_m)[0, 1]
    r_dom = np.corrcoef(d.predicted_loss_m, d.crest_loss_m)[0, 1]
    # Per-storm form, fit the same way: the Cs the model's module takes
    ds = c.groupby(["interval", "gis"]).agg(exposure_m2=("exposure_storm_m2", "median"), years=("years", "first"),
                                            crest_loss_m=("crest_loss_m", "median")).reset_index()
    A = np.column_stack([4 * ds.exposure_m2 / DUNE_WIDTH_M, -ds.years])
    cs_storm, g_storm = np.linalg.lstsq(A[fit], ds.crest_loss_m[fit], rcond=None)[0]
    r_storm = np.corrcoef(A[fit] @ [cs_storm, g_storm], ds.crest_loss_m[fit])[0, 1]
    s["cs_storm_interval"] = [
        float(np.sum(4 * x.exposure_m2 / DUNE_WIDTH_M * (x.crest_loss_m + g_storm * x.years))
              / np.sum((4 * x.exposure_m2 / DUNE_WIDTH_M) ** 2)) if (x.exposure_m2 > 0).any() else np.nan
        for _, x in ds.groupby("interval", sort=False)]
    s["exposure_storm_median_m2"] = c.groupby("interval", sort=False).exposure_storm_m2.median()

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 30)
    print(s.round(3))
    print(f"\ncells:   Cs {cs_all:.2e}  growth {g_all:+.3f} m/yr   (n={len(c)})")
    print(f"domains: Cs {cs_dom:.2e}  growth {g_dom:+.3f} m/yr   r {r_dom:.2f} (cells r {r_cells:.2f}, n={len(d)}); "
          f"every interval, 2001-2004 too: Cs {cs_every:.2e}")
    print(f"per storm: Cs {cs_storm:.2e}  growth {g_storm:+.3f} m/yr   r {r_storm:.2f} (domain medians)")
    print(f"Larson et al. (2004) laboratory Cs: 1.7e-04")
    c.round(4).to_csv(INPUTS / "collision_calibration_cells.csv", index=False)
    s.assign(cs_domains=cs_dom, growth_domains_m_yr=g_dom, r_domains=r_dom, cs_storm_domains=cs_storm,
             growth_storm_m_yr=g_storm, r_storm_domains=r_storm).round(6).to_csv(
        INPUTS / "collision_calibration.csv")

    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2))
    ax = axs[0]
    for name, x in d.groupby("interval", sort=False):
        ax.plot(4 * x.exposure_m2 / DUNE_WIDTH_M, x.crest_loss_m, "o", ms=3.5, alpha=0.8, label=name)
    xs = np.linspace(0, (4 * d.exposure_m2 / DUNE_WIDTH_M).max(), 50)
    ax.plot(xs, cs_dom * xs, color="k", lw=1.2, label=f"fit, Cs = {cs_dom:.1e}")
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xlabel("4 Σ (TWL − toe)² Δt / T / 20 m   (m)")
    ax.set_ylabel("Crest lowering between surveys (m)")
    ax.set_title("Domain medians, cells never overtopped", loc="left")
    ax.legend(fontsize=7, ncol=2)
    ax = axs[1]
    toe0 = t[t.survey == years[0]].groupby("gis").toe_m_navd88.median()
    crest0 = t[t.survey == years[0]].groupby("gis").crest_m_navd88.median()
    ax.plot(toe0.index, crest0, color="0.5", lw=1.2, label=f"crest, {years[0]} survey")
    ax.plot(toe0.index, toe0, color="#2166AC", lw=1.6, label=f"toe, {years[0]} survey")
    st = pd.read_csv(INPUTS / "dune_toes.csv")
    st = st[st.survey == "start"].groupby("gis").toe_m_navd88.median()
    ax.plot(st.index, st, color="#2166AC", lw=1.0, ls="--", label="toe, model start arrays")
    ax.axhline(1.7, color="0.3", lw=0.8, ls=":", label="Barrier3D berm, 1.7 m")
    ax.set_xlabel("GIS domain")
    ax.set_ylabel("m NAVD88")
    ax.set_title("Dune toe and crest by domain (median)", loc="left")
    ax.legend(fontsize=7)
    fig.tight_layout()
    FIGURES.mkdir(parents=True, exist_ok=True)
    out = FIGURES / "collision_calibration.png"
    fig.savefig(out, dpi=200, facecolor="white")
    record_caption(out, (
        "Left: per domain and survey interval, the median crest lowering of the 10 m cells the total water "
        "level never overtopped between the two surveys, against the Larson et al. (2004) wave-impact exposure "
        "4 Σ (TWL − z_toe)² Δt / T over the hours above the earlier survey's toe, per 20 m of dune width; line: "
        f"the least-squares Cs with a net growth term ({g_dom:+.3f} m/yr) held for every interval. "
        "Right: domain-median toe and crest, the toe as the point farthest below the line from the beach start "
        f"(0.5 m MHW) to the crest."))
    print(f"wrote {out}")


# Empirical scaling, in the terms of Long et al. (2014): dz / D_high against R_high / D_high, and the beach width

def empirical():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.optimize import curve_fit
    from site_layer.hat_figure_style import apply_style, record_caption
    apply_style()

    c = pd.read_csv(INPUTS / "collision_calibration_cells.csv")
    r_high = pd.read_csv(INPUTS / "collision_calibration.csv").set_index("interval").twl_max_m_navd88
    c = c[c.interval != "2001-2004"].copy()
    c["r_high"] = c.interval.map(r_high)
    c["x"] = c.r_high / c.crest_m_navd88
    c["y"] = c.crest_loss_m / c.crest_m_navd88
    # Less each interval's background (growth, repair, lidar offset): the median on the wide beaches
    c["y_net"] = c.y - c.interval.map(c[c.beach_width_m > BACKGROUND_BEACH_WIDTH_M].groupby("interval").y.median())
    st = c[c.interval.isin(EMPIRICAL_INTERVALS) & (c.y.abs() < 1.5)]

    def rule(w, a, w0):
        return a * np.clip(1 - w / w0, 0, None)

    (a, w0), _ = curve_fit(rule, st.beach_width_m, st.y_net, p0=[0.4, 40.0])
    r_cells = np.corrcoef(rule(st.beach_width_m, a, w0), st.y_net)[0, 1]
    dm = st.assign(p=rule(st.beach_width_m, a, w0)).groupby(["interval", "gis"])[["p", "y_net", "x"]].median()
    r_dom, r_dom_x = np.corrcoef(dm.p, dm.y_net)[0, 1], np.corrcoef(dm.x, dm.y_net)[0, 1]
    print(f"dz/D_high = {a:.3f} max(0, 1 - W / {w0:.1f} m)   r {r_cells:.2f} cells, {r_dom:.2f} domain medians "
          f"(R_high/D_high alone: {r_dom_x:.2f}); fit on {', '.join(EMPIRICAL_INTERVALS)}, n={len(st)}")

    widths = [0, 20, 30, 40, 60, 400]
    tab = c.groupby(["interval", pd.cut(c.beach_width_m, widths), pd.cut(c.x, [0, .6, .7, .8, .9, 1])],
                    observed=True).y.agg(["size", "median"]).reset_index()
    tab.columns = ["interval", "beach_width_m", "r_high_over_d_high", "cells", "dz_over_d_high_median"]
    tab.round(4).to_csv(INPUTS / "collision_empirical.csv", index=False)
    pd.DataFrame([dict(a=a, w0_m=w0, r_cells=r_cells, r_domains=r_dom, r_domains_rhigh_only=r_dom_x,
                       intervals=" ".join(EMPIRICAL_INTERVALS), cells=len(st))]).round(4).to_csv(
        INPUTS / "collision_empirical_fit.csv", index=False)

    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2))
    shades = ["#7F2704", "#D94801", "#FD8D3C", "#FDBE85", "#BDBDBD"]
    xb = np.arange(0.45, 1.0, 0.1)
    ax = axs[0]
    for (lo, hi), col in zip(zip(widths[:-1], widths[1:]), shades):
        s = st[(st.beach_width_m > lo) & (st.beach_width_m <= hi)]
        m = s.groupby(pd.cut(s.x, np.arange(0.4, 1.01, 0.1)), observed=False).y
        ax.plot(xb, m.median(), "o-", color=col, lw=1.6, ms=5,
                label=f"beach {lo}–{hi} m" if hi < 400 else f"beach > {lo} m")
    ax.axhspan(-0.1, 0.1, color="0.9", zorder=0, label="Long et al. (2014): within 10%")
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xlabel("R_high / D_high")
    ax.set_ylabel("Crest lowering / D_high")
    ax.set_title("Dennis and 2004–05, cells in collision", loc="left")
    ax.legend(fontsize=7)
    ax = axs[1]
    wb = np.arange(5, 100, 10)
    for iv, x in c.groupby("interval"):
        storm = iv in EMPIRICAL_INTERVALS
        m = x.groupby(pd.cut(x.beach_width_m, np.arange(0, 101, 10)), observed=False).y_net.median()
        ax.plot(wb, m, "o-" if storm else "-", color="#D94801" if storm else "0.7", lw=1.6 if storm else 1.0,
                ms=4, label=f"{iv} (R_high {r_high[iv]:.2f} m)", zorder=3 if storm else 2)
    ws = np.linspace(0, 100, 200)
    ax.plot(ws, rule(ws, a, w0), color="k", lw=1.4, label=f"{a:.2f} max(0, 1 − W / {w0:.0f} m)")
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xlabel("Beach width, 0.5 m MHW contour to the crest (m)")
    ax.set_ylabel("Crest lowering / D_high, less background")
    ax.set_title("Every survey interval", loc="left")
    ax.legend(fontsize=6.5)
    fig.tight_layout()
    FIGURES.mkdir(parents=True, exist_ok=True)
    out = FIGURES / "collision_empirical.png"
    fig.savefig(out, dpi=200, facecolor="white")
    record_caption(out, (
        "Dune crest change across the 1996–2009 lidar surveys in the normalisation of Long et al. (2014), for the "
        "10 m cells the total water level (Duck gauge + Stockdon R2%, slope 0.06) never overtopped between two "
        "surveys. Left: median crest lowering over pre-storm crest elevation (NAVD88) against R_high / D_high, "
        "per beach-width class, for the two storm intervals (1998–99, Dennis; 2004–05); shaded, the collision-"
        "regime bound Long et al. report. Right: the same, less each interval's median on beaches wider than "
        f"{BACKGROUND_BEACH_WIDTH_M:g} m, against beach width (beach start at 0.5 m MHW to the crest); storm "
        f"intervals orange, the rest grey; line, the least-squares fit on the storm intervals (r {r_cells:.2f} "
        f"cells, {r_dom:.2f} domain medians)."))
    print(f"wrote {out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("action", choices=["toes", "twl", "calibrate", "empirical"])
    args = ap.parse_args()
    {"toes": toes, "twl": twl, "calibrate": calibrate, "empirical": empirical}[args.action]()


if __name__ == "__main__":
    main()
