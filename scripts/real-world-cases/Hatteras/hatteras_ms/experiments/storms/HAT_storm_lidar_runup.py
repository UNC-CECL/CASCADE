"""
How high a storm's water reached on Hatteras, read from the lidar flown just before and just after it, against each
storm-series beach slope's Rhigh for that storm.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/storms/HAT_storm_lidar_runup.py              # both
    python ... HAT_storm_lidar_runup.py --storm isabel        (or dennis)

Storms with a survey on each side (EVENTS):
    isabel  USGS EAARL-A 16 Sep 2003 -> 21 Sep 2003, GIS 1-19 (points binned here)
    dennis  NOAA/NASA ATM 1-7 Sep 1998 -> 1999 after Dennis, before Floyd, all 90 domains (the survey arrays already
            on the domain grids, with HAT_survey_dune_crests.py's vertical offsets; the year between also holds the
            1998-99 winter storms, all smaller than Dennis in every slope's series)
Renamed from HAT_isabel_lidar_runup.py when Dennis was added (2026-12-08).

Laura (2026-12-08): find independent water levels for the major storms; which slopes get them right? No run-up marks
are published for Hatteras (NOTE.md step 2), so the lidar is the record: USGS EAARL-A bare earth, 16 Sep 2003
(pre-Isabel) and 21 Sep 2003 (post-Isabel), m NAVD88 (GEOID96), Frisco to Avon (35.187-35.314 N, GIS 1 to about 18).
Hannah, 2026-12-08: "yes do the lidar run-up check".

Each survey's points are binned (median) into the model's 10 m domain cells, on the same clips and in the same
orientation as the other survey arrays (HAT_first_above_berm_picks_on_surveys.py), so the 1996 fab_manual front-row
picks (the dune toe) line up. Per alongshore profile (50 per domain), the dune is the highest pre-storm cell within
CREST_CELLS landward of the toe pick; when that maximum is on the band's landward edge the ground is still rising, so
the search follows it landward while each next cell is higher, up to CREST_CLIMB_MAX (the climb rule, Hannah
2026-12-11: "go with the climb rule"; with 80 m alone 42% of Isabel's overtopped crests were read on the dune face,
see experiments/dunes/HAT_crest_band_sensitivity.py); the change is post minus pre, after removing the domain's median change on
back-barrier cells: the post-Isabel flight reads ~0.45 m below the pre-Isabel flight AND the 2001 and 2004 surveys
there, which agree with each other within ~0.1 m, so it is a datum bias of that flight, not real change; domains with
fewer than DATUM_MIN_CELLS such cells take the island median. Sallenger (2000) regimes, from the change:
    overwash   the crest lowered by more than DROP_M, or more than DEPOSIT_M of new sand on two adjacent cells within
               BEHIND_CELLS behind it:
               run-up reached at least the pre-storm crest (a lower bound: runup_low = crest)
    collision  the crest held but the dune face (toe to crest) lost more than ERODE_M: run-up reached the highest
               eroded face cell (runup_est; the true value lies between it and the crest)
    swash      neither: run-up stayed below the toe (an upper bound: runup_high = toe)
Profiles with a gap in either survey, a spike above SPIKE_M, or the 1996 toe pick under MHW are skipped.
The overwash bound favours high run-up (a higher Rhigh always clears more crests), so the run-up level is also
estimated without that bias: the elevation that best separates overwashed crests (below it) from crests that held
(collision or swash, above it), fewest profiles on the wrong side; over all profiles, Buxton GIS 8-14, and the rest.

Writes into the study's 2-water-levels/3-lidar-runup/: tables/<storm>_lidar_runup_profiles.csv (one row per profile),
_by_domain.csv, _split.csv, figures/<storm>_lidar_runup.png.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-08
"""
from __future__ import annotations

import argparse
import glob
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
from pyproj import Transformer  # noqa: E402

HERE = Path(__file__).resolve().parent
_HAT = next(p for p in HERE.parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT))
sys.path.insert(0, str(_HAT / "input_prep/1-barrier3d-domains/2-dune-topo/variants/first_above_berm/outputs"))
import HAT_first_above_berm_picks_on_surveys as P  # noqa: E402
from HAT_first_above_berm_picks_on_surveys import S  # noqa: E402
from hatteras_paths import WORKSPACE  # noqa: E402
from site_layer.hat_elevation_products import product  # noqa: E402
from site_layer.hat_figure_style import apply_style  # noqa: E402
from site_layer.hatteras_site_config import HATTERAS_NCDOT_HOTSPOTS  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
LIDAR = Path("D:/research/UNC/ch1_hatteras/gis_sources/elevation/lidar/2003")
PRE = LIDAR / "usgs_eaarl_2003_PreIsabel" / "CAHA2003_PreIsabel_EAARLA_BE_n88g96.xyz"     # 16 Sep 2003
POST = LIDAR / "usgs_eaarl_2003_PostIsabel" / "CAHA2003_PostIsabel_EAARLA_BE_n88g96.xyz"  # 21 Sep 2003
STUDY = WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-08-base-committee-questions"
OUT = STUDY / "2-water-levels"                 # reorganized 2026-12-10: one numbered folder per check
SERIES_DIR = OUT / "0-storm-series"            # 1997-2024 series, b<slope>/
STILL_DIR = OUT / "1-still-water"
DUCK_DIR = OUT / "2-runup-duck-frf"
LIDAR_DIR = OUT / "3-lidar-runup"
MORPH_DIR = OUT / "4-morphology"
HWM_DIR = OUT / "5-high-water-marks"
NC12_DIR = OUT / "6-nc12-overwash"
SUMMARY_DIR = OUT / "7-summary"
# the summary figure and sensor map moved here 2026-12-17 (Hannah)
CHECKS_FIGS = WORKSPACE / "data/hatteras_init/3-env-forcings/3-storms/storm_checks/figures"
OBS = WORKSPACE.parent / "data" / "raw" / "storm_observations"   # downloads: gauges, STN, data search, papers
STORMS = STUDY / "1-slope-sensitivity" / "storms"          # b<slope>/*_summary.csv
SLOPES = (0.04, 0.05, 0.06, 0.07, 0.08, 0.10)
# name: title, survey labels, the storm's window in the series (its Rhigh = the highest in it), still-water lines
EVENTS = {
    "isabel": dict(title="Hurricane Isabel", flights="EAARL lidar 16 and 21 Sep 2003", window=("2003-09-01", "2003-09-25"),
                   still=[(1.72, "Duck still-water peak 1.72 m")]),
    "dennis": dict(title="Hurricane Dennis", flights="ATM lidar Sep 1998 and Sep 1999 (after Dennis, before Floyd)",
                   window=("1999-08-25", "1999-09-08"),
                   still=[(1.42, "Duck still-water peak 1.42 m"), (1.27, "Cape Hatteras pier still-water peak 1.27 m")]),
    # Isabel island-wide: the only published Isabel lidar (EAARL) ends at GIS 19 (USGS doi:10.5066/F76W9879; the
    # 350 km survey Gharagozlou et al. 2020 cite is not public, NOAA's archive has no 2003 Outer Banks set), so the
    # NOAA surveys either side: 2001 NC Phase I (3 Jan-23 Mar 2001, unclassified first returns) -> 2004 ATM (Apr-Sep
    # 2004). Isabel dominates the window in every series (0.06: 5.58 m; next 2.92 m)
    "isabel_2001_2004": dict(title="Hurricane Isabel (2001-2004 surveys)", flights="lidar Jan-Mar 2001 and Apr-Sep 2004",
                             window=("2003-09-01", "2003-09-25"),
                             still=[(1.72, "Duck still-water peak 1.72 m"), (1.71, "Cape Hatteras pier at failure 1.71 m")]),
    # Floyd: 1999 ATM after Dennis (cache) -> ATM 18 Sep 1999 after Floyd (NOAA dataset 61, unclassified; noise
    # class 7 dropped), only Floyd between them in every series
    "floyd": dict(title="Hurricane Floyd", flights="ATM lidar Sep 1999 after Dennis and 18 Sep 1999 after Floyd",
                  window=("1999-09-06", "1999-09-18"),
                  still=[(0.74, "Duck still-water peak 0.74 m"), (0.67, "Cape Hatteras pier peak 0.67 m")]),
    # Nor'Ida: 2009 USACE (Aug 2009, cache) -> USGS EAARL 27-29 Nov 2009 (NOAA dataset 1071, ground class 2); the
    # window also holds Bill (Aug 2009) and an Oct 2009 storm, both smaller in every series
    "norida": dict(title="Nor'Ida (Nov 2009)", flights="lidar Aug 2009 and EAARL 27-29 Nov 2009",
                   window=("2009-11-05", "2009-11-20"),
                   still=[(1.36, "Duck still-water peak 1.36 m")]),
}
LAZ = {"floyd": (1999, LIDAR.parent / "1999" / "noaa_1999_ATM_PostFloyd_61"),
       "norida": (2009, LIDAR.parent / "2009" / "usgs_2009_EAARL_PostIda_1071")}


def read_laz(folder):
    """x, y (UTM 18N), z (m NAVD88) of a NOAA laz set: ground (class 2) if classified, else all but noise (7)."""
    import laspy
    out = []
    for f in sorted(folder.glob("*.laz")):
        las = laspy.read(f)
        c = np.asarray(las.classification)
        keep = (c == 2) if (c == 2).any() else (c != 7)
        out.append(np.column_stack([np.asarray(las.x)[keep], np.asarray(las.y)[keep], np.asarray(las.z)[keep]]))
    return np.vstack(out)
MHW = S.X.MHW_M            # m NAVD88
MIN_POINTS = 2             # lidar points a 10 m cell needs
CREST_CELLS = 8            # dune crest searched up to 80 m landward of the toe pick ...
CREST_CLIMB = True         # ... and further while the ground keeps rising, if the maximum is on that edge (2026-12-11)
CREST_CLIMB_MAX = 20       # the climb stops 200 m from the toe at most
BEHIND_CELLS = 6           # overwash deposit searched up to 60 m behind the crest
# Above the flights' noise: on stable back-barrier cells the post-minus-pre change has IQR -0.16..+0.22 m, 16% of
# single cells above +0.3 m, 4% above +0.5, 9% below -0.5 (first pass at 0.5 / 0.3 single cell / 0.3 called 70% of
# profiles overwash, mostly noise behind the crest). A deposit needs DEPOSIT_M on two adjacent cells.
DROP_M, DEPOSIT_M, ERODE_M = 0.75, 0.5, 0.5
SPIKE_M = 12.0             # m MHW: a dune-zone cell above this in either survey is a lidar spike (1998 ATM: 20-34 m)
DATUM_MIN_CELLS = 50       # back-barrier cells a domain needs for its own datum shift
DATUM_FROM = 15            # back-barrier cells for the datum check: this many cells landward of the toe and beyond
SLOPE_C = {0.04: "#c7e9b4", 0.05: "#a3dbb7", 0.06: "#7fcdbb", 0.07: "#41b6c4", 0.08: "#1d91c0", 0.10: "#253494"}   # YlGnBu, as step 1
# -----------------------------------------------------------------------------


def read_points(path):
    a = pd.read_csv(path, sep=r"\s+", header=None, names=["lon", "lat", "z"], dtype=float).to_numpy()
    x, y = Transformer.from_crs(4326, 26918, always_xy=True).transform(a[:, 0], a[:, 1])
    return np.column_stack([x, y, a[:, 2]])


def on_domain(pts, grid):
    """Median of the points in each 10 m block of the 1 m clip, oriented as the other survey arrays (m MHW)."""
    t, (h, w), _ = grid
    col = np.floor((pts[:, 0] - t.c) / t.a).astype(int) // S.BLOCK
    row = np.floor((pts[:, 1] - t.f) / t.e).astype(int) // S.BLOCK
    hb, wb = h // S.BLOCK, w // S.BLOCK
    ok = (row >= 0) & (row < hb) & (col >= 0) & (col < wb)
    df = pd.DataFrame(dict(k=row[ok] * wb + col[ok], z=pts[ok, 2]))     # m NAVD88; P.orient converts to m MHW
    g = df.groupby("k").z.agg(["median", "size"])
    g = g[g["size"] >= MIN_POINTS]
    out = np.full(hb * wb, np.nan)
    out[g.index.to_numpy()] = g["median"].to_numpy()
    return P.orient(out.reshape(hb, wb))


def crest_cells(pre, toe):
    """Cells from the toe the crest is searched over: CREST_CELLS, or, when the maximum is on that edge and
    CREST_CLIMB is on, further landward while each next cell is higher (the front dune's own peak, not a row behind)."""
    n = CREST_CELLS
    seg = pre[toe:toe + n + 1]
    if CREST_CLIMB and len(seg) == n + 1 and np.isfinite(seg).all() and int(np.argmax(seg)) == n:
        while (n < CREST_CLIMB_MAX and toe + n + 1 < len(pre) and np.isfinite(pre[toe + n + 1])
               and pre[toe + n + 1] > pre[toe + n]):
            n += 1
    return n


def classify(pre, post, toe):
    """One profile's regime and run-up bounds (m NAVD88)."""
    n = crest_cells(pre, toe)
    seg = slice(toe, toe + n + 1)
    if not (np.isfinite(pre[seg]).all() and np.isfinite(post[seg]).all()):
        return None
    zone = slice(toe, toe + n + BEHIND_CELLS + 1)
    if np.nanmax(pre[zone]) > SPIKE_M or np.nanmax(post[zone]) > SPIKE_M:
        return None                     # a spike
    if pre[toe] < 0:
        return None                     # the 1996 toe pick is under MHW in the pre-storm survey: picks out of date
    c = toe + int(np.argmax(pre[seg]))
    crest, toe_z = pre[c], pre[toe]
    dz = post - pre
    behind = dz[c + 1:c + 1 + BEHIND_CELLS]
    face = np.arange(toe, c + 1)
    eroded = face[dz[face] < -ERODE_M]
    pair = np.fmin(behind[:-1], behind[1:]) if len(behind) > 1 else np.array([np.nan])   # two adjacent cells
    deposit = float(np.nanmax(pair)) if np.isfinite(pair).any() else np.nan
    r = dict(toe_m=toe_z + MHW, crest_m=crest + MHW, crest_change_m=post[seg].max() - crest,
             deposit_behind_m=deposit)
    if r["crest_change_m"] < -DROP_M or deposit > DEPOSIT_M:
        r.update(regime="overwash", runup_low=crest + MHW, runup_est=np.nan, runup_high=np.nan)
    elif len(eroded):
        r.update(regime="collision", runup_low=np.nan, runup_est=pre[eroded].max() + MHW, runup_high=crest + MHW)
    else:
        r.update(regime="swash", runup_low=np.nan, runup_est=np.nan, runup_high=toe_z + MHW)
    return r


def surveys(storm):
    """{gis: (pre, post)} on the domain grids, m MHW, oriented as the picks."""
    pairs = {"dennis": (1998, 1999), "isabel_2001_2004": (2001, 2004)}
    if storm in LAZ:
        year, folder = LAZ[storm]
        arrays = dict(np.load(P.CACHE))
        print(f"reading {folder.name} ...", flush=True)
        pts = read_laz(folder)
        clips = product(S.STARTS[P.START][0]).gapfill_1m
        return {g: (arrays[f"{year}_{g}"].astype(float),
                    on_domain(pts, S.clip_grid(clips / f"clip_domain_{g}_filled.tif"))) for g in range(1, 91)}
    if storm in pairs:
        a, b = pairs[storm]
        arrays = dict(np.load(P.CACHE))
        return {g: (arrays[f"{a}_{g}"].astype(float), arrays[f"{b}_{g}"].astype(float)) for g in range(1, 91)}
    print("reading the lidar ...", flush=True)
    pre_pts, post_pts = read_points(PRE), read_points(POST)
    clips = product(S.STARTS[P.START][0]).gapfill_1m
    out = {}
    for g in range(1, 91):
        grid = S.clip_grid(clips / f"clip_domain_{g}_filled.tif")
        out[g] = (on_domain(pre_pts, grid), on_domain(post_pts, grid))
    return out


def storm_rhigh(window):
    """Each slope's highest Rhigh in the storm's window, m NAVD88."""
    out = {}
    for b in SLOPES:
        s = pd.read_csv(glob.glob(str(STORMS / f"b{b:.2f}" / "*_summary.csv"))[0], parse_dates=["StartTime", "EndTime"])
        w = s[(s.EndTime >= window[0]) & (s.StartTime <= window[1])]
        out[b] = float(w.Rhigh.max() * 10 + MHW)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--storm", choices=list(EVENTS))
    args = ap.parse_args()
    for storm in ([args.storm] if args.storm else list(EVENTS)):
        print(f"\n===== {storm} =====", flush=True)
        run(storm, EVENTS[storm])


def run(storm, ev):
    RH = storm_rhigh(ev["window"])
    print("Rhigh by slope:", {b: round(r, 2) for b, r in RH.items()})
    picks = pd.read_csv(P.EXPORT / "dune_source_rows.csv")
    d1 = picks[picks.dune_row == 1]
    rows, datum, grids = [], [], {}
    for g, (pre, post) in surveys(storm).items():
        if not np.isfinite(pre).any() or not np.isfinite(post).any():
            continue
        toes = d1[d1.domain == g].set_index("alongshore_profile").full_source_row_zero_based
        # Datum check: median change on back-barrier cells both flights saw
        back = np.zeros_like(pre, bool)
        for j, toe in toes.items():
            back[j, int(toe) + DATUM_FROM:] = True
        both = back & np.isfinite(pre) & np.isfinite(post)
        own = float(np.median((post - pre)[both])) if both.sum() >= DATUM_MIN_CELLS else np.nan
        datum.append(dict(gis=g, back_cells=int(both.sum()), own_shift_m=own))
        grids[g] = (pre, post, toes)
    dat = pd.DataFrame(datum)
    island = float(dat.own_shift_m.median())
    dat["post_minus_pre_m"] = dat.own_shift_m.fillna(island)
    print(f"post-storm survey minus pre-storm on the back-barrier: island median {island:+.2f} m")
    for g, (pre, post, toes) in grids.items():
        shift = float(dat.set_index("gis").post_minus_pre_m[g])
        for j, toe in toes.items():
            r = classify(pre[j], post[j] - shift, int(toe))
            if r:
                rows.append(dict(gis=g, profile=j, **r))
    t = pd.DataFrame(rows)
    print(dat.to_string(index=False))
    if t.empty:
        raise SystemExit("no profile seen by both flights")
    (LIDAR_DIR / "tables").mkdir(parents=True, exist_ok=True)
    t.to_csv(LIDAR_DIR / "tables" / f"{storm}_lidar_runup_profiles.csv", index=False, float_format="%.3f")

    by = t.groupby("gis").agg(
        profiles=("profile", "size"),
        overwash=("regime", lambda s: (s == "overwash").mean()),
        collision=("regime", lambda s: (s == "collision").mean()),
        swash=("regime", lambda s: (s == "swash").mean()),
        toe_m=("toe_m", "median"), crest_m=("crest_m", "median"),
        overwash_crest_m=("runup_low", "median"), collision_runup_m=("runup_est", "median"),
        swash_toe_m=("runup_high", lambda s: s[t.loc[s.index, "regime"] == "swash"].median())).reset_index()
    by = by.merge(dat, on="gis")
    by.to_csv(LIDAR_DIR / "tables" / f"{storm}_lidar_runup_by_domain.csv", index=False, float_format="%.3f")
    print(by.round(2).to_string(index=False))

    # Island summary: the run-up all profiles allow, and each slope's Rhigh against the regimes
    ow, co, sw = (t[t.regime == k] for k in ("overwash", "collision", "swash"))
    print(f"\n{len(t)} profiles, GIS {t.gis.min()}-{t.gis.max()}: overwash {len(ow)}, collision {len(co)}, "
          f"swash {len(sw)}")
    for k, s in (("overwash: run-up >= crest", ow.runup_low), ("collision: run-up ~", co.runup_est),
                 ("swash: run-up < toe", sw.runup_high)):
        if len(s):
            print(f"  {k}: median {s.median():.2f}, 10-90% {s.quantile(.1):.2f}-{s.quantile(.9):.2f} m NAVD88")
    print("\nper slope: share of profiles whose observed regime the slope's Rhigh agrees with")
    for b, R in RH.items():
        agree = np.where(t.regime == "overwash", R >= t.crest_m,
                         np.where(t.regime == "collision", (R >= t.toe_m) & (R < t.crest_m), R < t.toe_m))
        print(f"  {b:.2f}: Rhigh {R:.2f} m, agrees {agree.mean():.0%} "
              f"(overwash {np.mean(R >= ow.crest_m) if len(ow) else np.nan:.0%}, "
              f"collision {np.mean((R >= co.toe_m) & (R < co.crest_m)) if len(co) else np.nan:.0%}, "
              f"swash {np.mean(R < sw.toe_m) if len(sw) else np.nan:.0%})")

    # Run-up level without the overwash bias: the elevation that best splits overwashed from held crests
    print("\nrun-up level that best separates overwashed crests (below) from held crests (above), m NAVD88")
    split = {}
    areas = {"all": t.gis > 0, "Buxton GIS 8-14": t.gis.between(8, 14), "Avon GIS 28-35": t.gis.between(28, 35),
             "Rodanthe GIS 81-88": t.gis.between(81, 88)}
    areas["rest"] = ~(areas["Buxton GIS 8-14"] | areas["Avon GIS 28-35"] | areas["Rodanthe GIS 81-88"])
    for name, sel in areas.items():
        if sel.sum() < 30:
            continue
        u = t[sel]
        over = u.regime == "overwash"
        cand = np.arange(2.0, 9.01, 0.05)
        wrong = np.array([((over & (u.crest_m > c)) | (~over & (u.crest_m <= c))).mean() for c in cand])
        best = cand[wrong <= wrong.min() + 0.01]
        if best.min() <= cand[0]:      # best split below every crest: too few overwashed profiles to place it
            split[name] = (np.nan, np.nan, wrong.min())
            print(f"  {name}: not separable (overwash {over.mean():.0%} of {len(u)} profiles; calling all held "
                  f"leaves {wrong.min():.0%} wrong)")
            continue
        split[name] = (best.min(), best.max(), wrong.min())
        print(f"  {name}: {best.min():.2f}-{best.max():.2f} m ({wrong.min():.0%} of {len(u)} profiles on the "
              f"wrong side)")
    pd.DataFrame([dict(area=k, runup_lo_m=v[0], runup_hi_m=v[1], wrong_side=v[2]) for k, v in split.items()]).to_csv(
        LIDAR_DIR / "tables" / f"{storm}_lidar_runup_split.csv", index=False, float_format="%.3f")

    # Figure: along the island, the observed bounds per profile and each slope's Rhigh
    apply_style()
    plt.rcParams.update({"font.family": "Arial"})
    fig, ax = plt.subplots(figsize=(12, 5.2))
    x = t.gis + t.profile / 50
    ax.scatter(x[t.regime == "overwash"], ow.runup_low, s=9, marker="^", color="#d73027",
               label="Overwash: run-up at least the pre-storm crest")
    ax.scatter(x[t.regime == "collision"], co.runup_est, s=9, marker="o", color="#fc8d59",
               label="Collision: highest eroded dune-face cell (run-up between it and the crest)")
    ax.scatter(x[t.regime == "swash"], sw.runup_high, s=9, marker="v", color="#4575b4",
               label="Swash: run-up below the toe")
    for b, R in RH.items():
        ax.axhline(R, color=SLOPE_C[b], lw=1.6)
        ax.text(t.gis.max() + 1.15, R, f"slope {b:.2f}", va="center", fontsize=8.5, color="0.25")
    for k, (v, lab) in enumerate(ev["still"]):
        ax.axhline(v, color="0.4", lw=1, ls=(":", "--")[k % 2])
        ax.text(t.gis.min() + (t.gis.max() - t.gis.min()) * (.55 + .25 * k), v + .08, lab, fontsize=8, color="0.4")
    lo_, hi_ = split["Buxton GIS 8-14"][:2]
    if np.isfinite(lo_):
        ax.fill_between([8, 15], lo_, hi_, color="0.3", alpha=.25, lw=0, zorder=0,
                        label=f"Buxton GIS 8-14: level that best separates overwashed from held crests, "
                              f"{lo_:.2f}-{hi_:.2f} m")
    for name, lo, hi in HATTERAS_NCDOT_HOTSPOTS.values():
        if lo <= t.gis.max():
            ax.axvspan(lo, min(hi, t.gis.max()) + 1, color="#e66101", alpha=.08, lw=0)
    ax.set_xlim(t.gis.min(), t.gis.max() + 1)
    ax.set_xlabel("GIS domain (alongshore, south to north)")
    ax.set_ylabel("Elevation (m NAVD88)")
    ax.set_title(f"{ev['title']} run-up from {ev['flights']} against each storm series' Rhigh", loc="left",
                 fontsize=11.5, fontweight="bold")
    ax.legend(loc="upper left", fontsize=8.5, frameon=False)
    fig.text(.01, .01, "Per 10 m profile at the 1996 fab_manual toe picks; regimes after Sallenger (2000). Horizontal "
             "lines: the storm's highest TWL (Duck still water + Stockdon 2006 R2%) at each beach slope. Orange bands: "
             "NCDOT hot spots.", fontsize=8, color="0.35")
    fig.tight_layout(rect=(0, .03, .95, 1))
    (LIDAR_DIR / "figures").mkdir(parents=True, exist_ok=True)
    fig.savefig(LIDAR_DIR / "figures" / f"{storm}_lidar_runup.png", dpi=200)
    plt.close(fig)
    print(f"wrote {LIDAR_DIR}")


if __name__ == "__main__":
    main()
