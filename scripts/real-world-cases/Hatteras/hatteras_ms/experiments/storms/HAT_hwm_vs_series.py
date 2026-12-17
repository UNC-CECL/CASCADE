"""
Every public surveyed high-water mark and storm-tide sensor peak on Hatteras Island against the storm series: the
series' still water (Duck gauge peak) and each beach slope's Rhigh for the same storm.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/storms/HAT_hwm_vs_series.py

Laura (2026-12-08): find independent water levels for the major storms (high-water marks); which slopes get them
right? Hannah, 2026-12-09: "yes do both" (this comparison and the Isabel mark request). Public marks found
(data/raw/storm_observations/data_search_2026-12-08/README.md, sections 2 and 5):
    Bonnie 1998   9 USACE/USGS marks (gis_sources/water_levels/hwm_bonnie_1998/, ft msl = NGVD29 -> m NAVD88)
    Irene 2011, Joaquin 2015, Matthew 2016, Dorian 2019   USGS STN marks (hatteras_stn_hwm.csv, m NAVD88)
    Irene 2011    Avon Fishing Pier ocean storm-tide sensor 7.27 ft NAVD88 (USGS OFR 2012-1022, Table 4)
    Joaquin-Isaias  STN sensor peaks (hatteras_stn_peaks.csv); ocean pier/beach sensors are unfiltered pressure
                  peaks that include waves, so they are drawn but not scored
    Wrack lines from papers (Hannah, 2026-12-09: "add the Pea Island and Emily marks to the figure"), sound side,
                  drawn hollow and not scored: Clinch et al. 2012 (Shore & Beach 80(2), Table 1) Irene 2011 Pea Island
                  wrack 2.57 m NAVD88 (average; north of Rodanthe, outside the model domain); Emily 1993 Buxton 3.2 m
                  max, 1.9 m average NAVD88 (Bush et al. 1996 wrack survey; before the series, so no Rhigh lines)
What a mark can test:
    sound side    still water in Pamlico Sound: a different water body from the Duck gauge (wind setup in the
                  sound), so it tests whether Duck still water stands in for Hatteras, not the slope
    ocean side    a mark behind the dune (Lighthouse View Motel, Buxton; Sandy Bay overwash debris) means water
                  crossed the dune there: run-up was at least this high, so a slope whose Rhigh is below it is
                  too low (a floor, not a value). Only if the water came from the ocean: in Matthew and Dorian
                  the motel peaked with the sound, hours from the ocean piers' peaks, so those are likely
                  sound-side flooding and no floor (2026-12-17)
    ocean storm tide  still water + setup at the pier (Irene, Avon): compared with Duck still water
Writes 2-water-levels/5-high-water-marks/tables/hwm_vs_series.csv, figures/hwm_vs_series.png.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-09 (paper wrack lines added)
"""
from __future__ import annotations

import glob
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import HAT_storm_lidar_runup as L  # noqa: E402
from site_layer import hat_env_forcings as env  # noqa: E402

REF = L.OBS / "data_search_2026-12-08"
OUT = L.HWM_DIR
BONNIE = Path("D:/research/UNC/ch1_hatteras/gis_sources/water_levels/hwm_bonnie_1998/bonnie_1998_hwm_hatteras_island.csv")
SERIES = L.SERIES_DIR
FT = 0.3048
STORMS = {   # window for the series' event and the Duck gauge peak
    "Emily 1993": ("1993-08-30", "1993-09-02"),
    "Bonnie 1998": ("1998-08-25", "1998-08-30"),
    "Irene 2011": ("2011-08-26", "2011-08-29"),
    "Joaquin 2015": ("2015-09-30", "2015-10-08"),
    "Matthew 2016": ("2016-10-07", "2016-10-11"),
    "Florence 2018": ("2018-09-10", "2018-09-17"),
    "Dorian 2019": ("2019-09-04", "2019-09-08"),
    "Isaias 2020": ("2020-08-02", "2020-08-05"),
}
KIND = {"sound": ("o", "0.55", "Sound-side mark or sensor (still water)"),
        "ocean": ("^", "#d73027", "Ocean-side mark behind the dune (run-up at least this)"),
        "ocean_tide": ("s", "#6a51a3", "Ocean storm tide at the pier (still water + setup)"),
        "ocean_waves": ("x", "#fc8d59", "Ocean sensor peak incl. waves (not scored)"),
        "sound_paper": ("o", "none", "Sound-side wrack from papers (Emily: Buxton; Irene: Pea Island, outside domain)")}
PAPER = [("Emily 1993", "Buxton wrack, max (Clinch et al. 2012)", 35.27, 3.2),
         ("Emily 1993", "Buxton wrack, average (Clinch et al. 2012)", 35.27, 1.9),
         ("Irene 2011", "Pea Island wrack, average (Clinch et al. 2012)", 35.70, 2.57)]
# -----------------------------------------------------------------------------


def marks():
    rows = []
    b = pd.read_csv(BONNIE)
    for r in b.itertuples():
        rows.append(dict(storm="Bonnie 1998", site=r.place, lat=r.lat, kind="sound", z=r.m_navd88,
                         src="USACE/USGS 1998", what=r.type))
    h = pd.read_csv(REF / "hatteras_stn_hwm.csv").dropna(subset=["elev_m"])
    ev = {"2011 Irene": "Irene 2011", "2015 Joaquin": "Joaquin 2015", "2016 Matthew": "Matthew 2016",
          "2019 Dorian": "Dorian 2019"}
    for r in h.itertuples():
        kind = "ocean" if str(r.side).startswith("ocean") else "sound"
        rows.append(dict(storm=ev[r.event_name], site=str(r.site_description)[:40], lat=r.latitude, kind=kind,
                         z=r.elev_m, src="USGS STN mark", what=f"{r.hwm_type_name}, {r.hwm_quality_name}"))
    for st, site, lat, z in PAPER:
        rows.append(dict(storm=st, site=site, lat=lat, kind="sound_paper", z=z, src="Clinch et al. 2012",
                         what="wrack line"))
    rows.append(dict(storm="Irene 2011", site="Avon Fishing Pier (SSS-NC-DAR-003WL)", lat=35.3473, kind="ocean_tide",
                     z=7.27 * FT, src="USGS OFR 2012-1022", what="storm-tide sensor peak"))
    p = pd.read_csv(REF / "hatteras_stn_peaks.csv")
    p["date"] = pd.to_datetime(p.peak_date)
    for r in p.itertuples():
        storm = next((s for s, (a, z) in STORMS.items()
                      if pd.Timestamp(a, tz="UTC") <= r.date <= pd.Timestamp(z, tz="UTC") + pd.Timedelta("2D")), None)
        if storm is None or not np.isfinite(r.peak_stage):
            continue
        ocean = "Atlantic" in str(r.waterbody) or "Oregon Inlet at Atlantic" in str(r.waterbody)
        rows.append(dict(storm=storm, site=str(r.description)[:40], lat=r.latitude_dd,
                         kind="ocean_waves" if ocean else "sound", z=r.peak_stage * FT, src="USGS STN sensor peak",
                         what="sensor peak"))
    return pd.DataFrame(rows)


def series(window):
    wl = pd.read_csv(env.DUCK_GAUGE_FILE, index_col="t", parse_dates=True)["v"]
    duck = float(wl[window[0]:window[1]].max())
    RH = {}
    for b in L.SLOPES:
        s = pd.read_csv(glob.glob(str(SERIES / f"b{b:.2f}" / "*_summary.csv"))[0], parse_dates=["StartTime", "EndTime"])
        w = s[(s.EndTime >= window[0]) & (s.StartTime <= window[1])]
        RH[b] = float(w.Rhigh.max() * 10 + L.MHW) if len(w) else np.nan
    return duck, RH


def main():
    m = marks()
    out, summ = [], []
    for storm, win in STORMS.items():
        duck, RH = series(win)
        u = m[m.storm == storm].copy()
        if u.empty:
            continue
        u["duck_still_m"] = duck
        for b, R in RH.items():
            u[f"rhigh_{b:.2f}"] = R
        out.append(u)
        snd, oce, tide = (u[u.kind == k].z for k in ("sound", "ocean", "ocean_tide"))
        summ.append(dict(storm=storm, duck_still_m=duck, n_sound=len(snd), sound_median_m=snd.median(),
                         sound_minus_duck_m=snd.median() - duck, ocean_tide_m=tide.max() if len(tide) else np.nan,
                         n_ocean=len(oce), ocean_max_m=oce.max() if len(oce) else np.nan,
                         **{f"rhigh_{b:.2f}": R for b, R in RH.items()},
                         slopes_below_ocean_marks=",".join(f"{b:.2f}" for b, R in RH.items()
                                                           if len(oce) and R < oce.max()) or "none"))
    t = pd.concat(out)
    s = pd.DataFrame(summ)
    (OUT / "tables").mkdir(parents=True, exist_ok=True)
    t.to_csv(OUT / "tables" / "hwm_vs_series.csv", index=False, float_format="%.3f")
    s.to_csv(OUT / "tables" / "hwm_vs_series_by_storm.csv", index=False, float_format="%.3f")
    print(s.round(2).to_string(index=False))

    L.apply_style()
    plt.rcParams.update({"font.family": "Arial"})
    storms = list(s.storm)
    fig, ax = plt.subplots(figsize=(15.5, 6.4))
    for i, st in enumerate(storms):
        r = s[s.storm == st].iloc[0]
        for b in L.SLOPES:
            R = r[f"rhigh_{b:.2f}"]
            ax.plot([i - .38, i + .38], [R, R], color=L.SLOPE_C[b], lw=2.4 if b == 0.06 else 1.6,
                    label=f"Rhigh, slope {b:.2f}" if i == 0 else None, zorder=2)
        ax.plot([i - .38, i + .38], [r.duck_still_m] * 2, color="black", lw=1.6, ls="--",
                label="Series still water (Duck gauge peak)" if i == 0 else None, zorder=2)
        u = t[t.storm == st]
        for k, (mk, c, lab) in KIND.items():
            v = u[u.kind == k]
            if len(v):
                jit = np.linspace(-.25, .25, len(v)) if len(v) > 1 else np.zeros(1)
                if k == "sound_paper":
                    jit = np.full(len(v), .3)
                    ax.scatter(i + jit, v.z, marker=mk, s=46, facecolor="none", edgecolor="0.25", lw=1.3, zorder=4,
                               label=lab if lab not in ax.get_legend_handles_labels()[1] else None)
                    for x, r2 in zip(i + jit, v.itertuples()):
                        ax.annotate(r2.site.split(" (")[0].replace(" wrack", ""), (x, r2.z), xytext=(5, 0),
                                    textcoords="offset points", fontsize=7.5, color="0.3", va="center")
                    continue
                ax.scatter(i + jit, v.z, marker=mk, s=40 if k != "sound" else 22, color=c, zorder=4,
                           edgecolor="white" if mk not in ("x",) else None, lw=.5,
                           label=lab if lab not in ax.get_legend_handles_labels()[1] else None)
        if int(st[-4:]) < 1997:
            ax.text(i, r.duck_still_m + .12, "before the storm series:\nno Rhigh", ha="center", fontsize=8,
                    color="0.4", va="bottom")
    ax.set_xticks(range(len(storms)), storms)
    ax.set_xlim(-.6, len(storms) - .4)
    ax.set_ylabel("Elevation (m NAVD88)")
    ax.set_title("Surveyed high-water marks and sensors on Hatteras Island against the storm series",
                 loc="left", fontsize=12.5, fontweight="bold")
    ax.grid(axis="y", color="0.92")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.08), ncol=4, fontsize=8.5, frameon=False)
    fig.text(.01, .01, "Marks: Bonnie USACE/USGS 1998; USGS STN (Irene-Dorian); Irene Avon pier storm tide USGS OFR "
             "2012-1022. Sound-side marks test the still water, not the slope; ocean-side marks behind the dune give "
             "a floor for run-up. Wrack: Clinch et al. 2012. Isabel's 454 FEMA marks are not public.", fontsize=8, color="0.35")
    fig.tight_layout(rect=(0, .03, 1, 1))
    (OUT / "figures").mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "figures" / "hwm_vs_series.png", dpi=200)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
