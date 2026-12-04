"""
How the model's storm series is built: the generator's rule reproduced, checked, and drawn.

    python scripts/figure_making/pipeline/3-env-forcings/storm_construction_figures.py

Rebuilds the events of the adopted series (v3_240: storm hours grouped when under
24 h apart, an event of 8 to 240 hours above the berm kept whole) from the Duck
water level and WIS waves, and stops unless they equal the committed 1997_2009
and 2010_2025 summaries; writes storm_construction_steps.png and
storm_events_by_duration.png to output/figures/3-model-inputs/3-env-forcings/.
Rewritten 2026-12-04 for v3_240; the v3_split12_trim24 version (12 h split,
24 h trim) and its figures are in output/figures/_archive/2026-12-04-old-windows/.
Details: scripts/figure_making/pipeline/README.md.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-04
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402


# --- CONFIG ------------------------------------------------------------------
# Hatteras/ holds the scripts; data/ and output/ live in the workspace on D: (hatteras_paths)
import sys as _hat_sys  # noqa: E402
_HAT_DIR = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
if str(_HAT_DIR) not in _hat_sys.path:
    _hat_sys.path.insert(0, str(_HAT_DIR))
from hatteras_paths import WORKSPACE as REPO  # noqa: E402
sys.path.insert(0, str(_HAT_DIR))
from site_layer import hat_env_forcings as env  # noqa: E402
from site_layer.hat_figure_style import (  # noqa: E402
    apply_style, C, C_1984, C_1997, INK, INK_MUTED, figsize, figure_dir, save, record_caption,
    _title, open_frame,
)
OUT = figure_dir("inputs", "3-env-forcings")
# The generator's inputs, as in the series in use (historical_storm_creation_v3_HAT.py)
BEACH_SLOPE = 0.06
BERM_NAVD = 1.7
MHW_NAVD = 0.36
WEATHER_GROUPING_H = 24
MIN_DUR_H = 8
MAX_DUR_H = 240
VARIANT = "v3_240"
# storm years, both inclusive, and the run each feeds: calibration 1996-2009, test 2009-2025
WINDOWS = ((1997, 2009), (2010, 2025))
WINDOW_NAMES = ("calibration", "test")
WINDOW_COLOURS = (C_1984, C_1997)
# Duck and WIS through 2025 (hat_env_forcings' defaults end 2024-12-31), as storm_figures.py reads them
DUCK_FILE = env.WATER_LEVEL_DIR / "8651370_DUCK_19840101_20251231_NAVD.csv"
WIS_FILE = env.WIS_FILE.parent / "ST63228_19840101_20251231_export_plus_archive.csv"
# the worked stretch: Hurricanes Dennis (late Aug-early Sep), Floyd (16 Sep) and Irene (17-18 Oct) 1999
EXAMPLE = (pd.Timestamp("1999-08-26"), pd.Timestamp("1999-10-22"))
C_KEPT = C["ACCENT"]        # an event the model receives
C_SHORT = C["BASE_FILL"]    # a group under MIN_DUR_H hours: not a storm
# -----------------------------------------------------------------------------


# Hourly water level and waves on one index, gaps dropped (the generator's load_data)
def load_merged(start_year, end_year):
    idx = pd.date_range(f"{start_year}-01-01 00:00:00", f"{end_year}-12-31 23:00:00", freq="h")
    wl = pd.read_csv(DUCK_FILE, index_col="t", parse_dates=True)["v"]
    wis = pd.read_csv(WIS_FILE, index_col="time", parse_dates=True)
    df = pd.DataFrame(index=idx)
    df["water_level"] = wl
    df["Hs"] = wis["waveHs"]
    df["Tp"] = wis["waveTp"]
    return df.dropna()


# Stockdon et al. (2006) R2% run-up
def r2_stockdon(hs, tp, slope=BEACH_SLOPE):
    L0 = 9.81 * tp ** 2 / (2 * np.pi)
    a = np.sqrt(hs * L0)
    setup = 0.35 * slope * a
    s_inc, s_ig = 0.75 * slope * a, 0.06 * a
    return 1.1 * (setup + np.sqrt(s_inc ** 2 + s_ig ** 2) / 2)


# The generator's create_storms: the hourly table and every group of storm hours, kept or not
def build_events(df, window_start_year):
    df = df.copy()
    df["R2"] = r2_stockdon(df.Hs, df.Tp)
    df["TWL"] = df.water_level + df.R2
    d = pd.DataFrame({"Time": pd.to_datetime(df.index), "TWL": df.TWL.values, "Tp": df.Tp.values})
    d = d.sort_values("Time").reset_index(drop=True)
    d["AboveBerm"] = d.TWL > BERM_NAVD
    d["StormStart"] = d.AboveBerm & (~d.AboveBerm.shift(1, fill_value=False))
    above = d.index[d.AboveBerm]
    for prev, cur in zip(above[:-1], above[1:]):
        if d.at[cur, "StormStart"]:
            if (d.Time[cur] - d.Time[prev]).total_seconds() / 3600 < WEATHER_GROUPING_H:
                d.at[cur, "StormStart"] = False
    d["StormID"] = d.StormStart.cumsum().astype(float)
    d.loc[~d.AboveBerm, "StormID"] = np.nan
    rows = []
    for sid, g in d.dropna(subset=["StormID"]).groupby("StormID"):
        g = g.sort_values("Time")
        peak = g.TWL.idxmax()
        n = len(g)                                  # hours above the berm, not the event's span
        rows.append(dict(
            system=sid, calendar_year=g.Time.iloc[0].year,
            StartTime=g.Time.iloc[0], EndTime=g.Time.iloc[-1],
            Rhigh=(g.TWL.max() - MHW_NAVD) / 10, Rlow=(g.TWL.min() - MHW_NAVD) / 10,
            period=g.loc[peak, "Tp"], duration=n, peak=g.Time[peak],
            span_h=(g.Time.iloc[-1] - g.Time.iloc[0]).total_seconds() / 3600 + 1,
            storm=MIN_DUR_H <= n <= MAX_DUR_H))
    ev = pd.DataFrame(rows)
    ev["time"] = ev.calendar_year - int(window_start_year) + 1
    return d, ev


# The rebuilt events must equal the committed series row for row
def verify():
    lines = []
    for w in WINDOWS:
        _, ev = build_events(load_merged(*w), w[0])
        k = ev[ev.storm].reset_index(drop=True)
        ref = pd.read_csv(env.storm_summary_file(*w, variant=VARIANT), parse_dates=["StartTime", "EndTime"])
        ok = (len(k) == len(ref)
              and (k.StartTime.values == ref.StartTime.values).all()
              and (k.EndTime.values == ref.EndTime.values).all()
              and np.allclose(k.Rhigh, ref.Rhigh) and np.allclose(k.Rlow, ref.Rlow)
              and np.allclose(k.period, ref.period) and (k.duration.values == ref.duration.values).all()
              and (k.time.values == ref.time.values).all())
        lines.append(f"{w[0]}_{w[1]}: {len(k)} storms reproduced vs {len(ref)} in {VARIANT} -> "
                     f"{'IDENTICAL' if ok else 'DIFFERENT'}")
        if not ok:
            raise SystemExit("reproduction differs from the committed storm file:\n  " + "\n  ".join(lines))
    return lines


# Figures

# The construction chain on the worked 1999 stretch
def fig_steps():
    lo, hi = EXAMPLE
    df = load_merged(lo.year, lo.year)
    d, ev = build_events(df, WINDOWS[0][0])
    s = df.loc[lo:hi].copy()
    s["R2"] = r2_stockdon(s.Hs, s.Tp)
    s["TWL"] = s.water_level + s.R2
    s = s.reindex(pd.date_range(lo, hi, freq="h"))   # gaps in the record drawn as gaps, not joined
    dd = d[(d.Time >= lo) & (d.Time <= hi)]
    evw = ev[(ev.EndTime >= lo) & (ev.StartTime <= hi)]

    fig, axes = plt.subplots(4, 1, figsize=figsize("double", height=7.2), sharex=True,
                             constrained_layout=True, gridspec_kw=dict(height_ratios=[1, 1, 1.3, 1.0]))
    ax = axes[0]
    ax.plot(s.index, s.water_level, color=C_1997, lw=0.8)
    ax.set_ylabel("water level\n(m NAVD88)")
    open_frame(ax)
    _title(ax, 0, "Duck gauge (NOAA 8651370), hourly")
    ax = axes[1]
    ax.plot(s.index, s.Hs, color=INK, lw=0.8)
    ax.set_ylabel("H$_s$ (m)")
    open_frame(ax)
    _title(ax, 1, "WIS ST63228 significant wave height")
    ax = axes[2]
    ax.fill_between(s.index, s.water_level, s.TWL, color=C["BASE_FILL"], lw=0, label="run-up R2% (Stockdon 2006)")
    ax.plot(s.index, s.water_level, color=C_1997, lw=0.6, label="water level")
    ax.plot(s.index, s.TWL, color=INK, lw=0.8, label="total water level")
    ax.axhline(BERM_NAVD, color=C["ADDED"], lw=1.0, ls=(0, (3, 2)), label=f"berm {BERM_NAVD} m NAVD88")
    ax.fill_between(s.index, BERM_NAVD, s.TWL, where=s.TWL > BERM_NAVD, color=C["ACCENT_FILL"], lw=0,
                    label="hours above the berm")
    ax.set_ylabel("elevation\n(m NAVD88)")
    ax.legend(frameon=False, fontsize=7, ncol=3, loc="upper left")
    ax.set_ylim(None, max(s.TWL.max() * 1.3, 3))
    open_frame(ax)
    _title(ax, 2, "Total water level = water level + run-up")

    # (d) two rows: the storm hours, and the groups they make
    ax = axes[3]
    y_hours, y_group = 1.0, 0.0
    hours = dd[dd.AboveBerm]
    ax.plot(hours.Time, np.full(len(hours), y_hours), "|", color=INK_MUTED, ms=9, mew=0.8)
    for _, e in evw.iterrows():
        ax.plot([e.StartTime, e.EndTime], [y_group] * 2, color=C_KEPT if e.storm else C_SHORT, lw=5,
                solid_capstyle="butt")
        if e.storm:
            mid = e.StartTime + (e.EndTime - e.StartTime) / 2
            ax.text(mid, y_group - 0.3, f"{e.duration} h\n{e.Rhigh * 10:.2f} m", ha="center", va="top",
                    fontsize=7, color=INK)
    ax.set_yticks([y_group, y_hours])
    ax.set_yticklabels([f"events\n(grouped < {WEATHER_GROUPING_H} h apart)", "hours above\nthe berm"], fontsize=7)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    open_frame(ax)
    ax.set_ylim(-1.25, 1.6)
    ax.legend(handles=[Line2D([], [], color=C_KEPT, lw=4, label=f"a storm: {MIN_DUR_H}-{MAX_DUR_H} h, kept whole"),
                       Line2D([], [], color=C_SHORT, lw=4, label=f"under {MIN_DUR_H} h: not a storm")],
              frameon=False, fontsize=7, loc="upper right", ncol=2)
    _title(ax, 3, "Storm hours made into model events")
    ax.xaxis.set_major_locator(mdates.WeekdayLocator(byweekday=mdates.MO, interval=1))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    ax.set_xlabel(str(lo.year))
    ax.set_xlim(lo, hi)

    storms = evw[evw.storm].sort_values("StartTime")
    short = evw[~evw.storm]
    parts = [f"{e.StartTime:%d %b}-{e.EndTime:%d %b}: {e.duration} hours above the berm over "
             f"{e.span_h:.0f} h, peak {e.Rhigh * 10:.2f} m MHW" for _, e in storms.iterrows()]
    out = save(fig, OUT / "storm_construction_steps.png")
    plt.close(fig)
    record_caption(out[0],
        "How the model's storm series is built, on Hurricanes Dennis, Floyd and Irene, late August to October "
        "1999. (a) Hourly water level at Duck (NOAA 8651370, m NAVD88). (b) Significant wave height at WIS "
        "station ST63228; the peak period Tp is used too. (c) The 2% exceedance run-up of Stockdon et al. (2006) "
        f"on a {BEACH_SLOPE} beach slope (grey) added to the water level gives the total water level (black); "
        f"hours when it stands above the {BERM_NAVD} m NAVD88 berm (purple fill) are storm hours. (d) Storm "
        f"hours (ticks) less than {WEATHER_GROUPING_H} h apart are one event, so a storm that tops the berm at "
        "high tide for several days stays one event across the low tides between. An event of "
        f"{MIN_DUR_H} to {MAX_DUR_H} hours above the berm is a storm and is kept whole (purple, labelled with "
        f"its hours above the berm and peak run-up); a group under {MIN_DUR_H} h is not a storm (pale; "
        f"{len(short)} here; the gauge record has a gap in early October). Here: " + "; ".join(parts) + ". Each storm is one row of the storm file: Rhigh "
        f"and Rlow are its highest and lowest total water level less MHW ({MHW_NAVD} m NAVD88), in decametres; "
        "period is Tp at the peak; duration is its hours above the berm, not its span. Series "
        f"{VARIANT} (adopted 2026-10-20; no event in either window exceeds {MAX_DUR_H} h). The reproduction "
        "used here returns the committed 1997-2009 and 2010-2025 files row for row.")
    return out


# Every event 1997-2025 by hours above the berm and Rhigh, and storm hours per year
def fig_events():
    evs = []
    for i, w in enumerate(WINDOWS):
        _, ev = build_events(load_merged(*w), w[0])
        ev["window"] = i
        evs.append(ev)
    ev = pd.concat(evs).reset_index(drop=True)
    ev["Rhigh_m"] = ev.Rhigh * 10
    st = ev[ev.storm]

    fig, axes = plt.subplots(1, 2, figsize=figsize("double", height=3.4), constrained_layout=True,
                             gridspec_kw=dict(width_ratios=[1.2, 1]))
    ax = axes[0]
    for i, (w, name, col) in enumerate(zip(WINDOWS, WINDOW_NAMES, WINDOW_COLOURS)):
        e = st[st.window == i]
        ax.scatter(e.duration, e.Rhigh_m, s=11, color=col, lw=0, alpha=0.85,
                   label=f"{name} {w[0]}-{w[1]} ({len(e)})")
    ax.axvline(MIN_DUR_H, color=INK_MUTED, lw=0.8, ls=(0, (3, 2)))
    ax.axvline(MAX_DUR_H, color=INK_MUTED, lw=0.8, ls=(0, (3, 2)))
    ax.text(MAX_DUR_H, ax.get_ylim()[1], f"{MAX_DUR_H} h limit ", fontsize=7, color=INK_MUTED,
            rotation=90, va="top", ha="right")
    for k, (_, e) in enumerate(st.nlargest(5, "Rhigh_m").iterrows()):
        ax.annotate(f"{e.peak:%b %Y}", xy=(e.duration, e.Rhigh_m), xytext=(-5, 6 if k % 2 == 0 else -7),
                    textcoords="offset points", fontsize=7, va="center", ha="right")
    ax.set_xscale("log")
    ax.set_xticks([8, 24, 48, 120, 240])
    ax.set_xticklabels(["8", "24", "48", "120", "240"])
    ax.set_xlabel("hours above the berm (log)")
    ax.set_ylabel("R$_{high}$ (m MHW)")
    open_frame(ax)
    ax.legend(frameon=False, fontsize=7, loc="upper left")
    _title(ax, 0, f"Every storm {WINDOWS[0][0]}-{WINDOWS[-1][1]}")

    ax = axes[1]
    years = np.arange(WINDOWS[0][0], WINDOWS[-1][1] + 1)
    kept = st.groupby("calendar_year").duration.sum().reindex(years, fill_value=0)
    short = ev[~ev.storm].groupby("calendar_year").duration.sum().reindex(years, fill_value=0)
    colours = [WINDOW_COLOURS[0] if y <= WINDOWS[0][1] else WINDOW_COLOURS[1] for y in years]
    ax.bar(years, kept, color=colours, width=0.8)
    ax.bar(years, short, bottom=kept, color=C["BASE_FILL"], width=0.8)
    ax.set_xlabel("year")
    ax.set_ylabel("hours above the berm")
    open_frame(ax)
    ax.legend(handles=[Line2D([], [], color=WINDOW_COLOURS[0], lw=5, label="in storms, calibration"),
                       Line2D([], [], color=WINDOW_COLOURS[1], lw=5, label="in storms, test"),
                       Line2D([], [], color=C["BASE_FILL"], lw=5, label=f"in groups under {MIN_DUR_H} h")],
              frameon=False, fontsize=7, loc="upper left", ncol=2)
    ax.set_ylim(0, (kept + short).max() * 1.3)
    _title(ax, 1, "Hours above the berm each year")

    out = save(fig, OUT / "storm_events_by_duration.png")
    plt.close(fig)
    top = st.nlargest(5, "Rhigh_m")
    n = [int((st.window == i).sum()) for i in range(len(WINDOWS))]
    record_caption(out[0],
        f"Every storm in the model's series ({VARIANT}): {n[0]} in the calibration storm years "
        f"{WINDOWS[0][0]}-{WINDOWS[0][1]} (red, the 1996-2009 run) and {n[1]} in the test storm years "
        f"{WINDOWS[1][0]}-{WINDOWS[1][1]} (blue, the 2009-2025 run). (a) Each storm by its hours above the berm "
        f"and its peak run-up R_high. Dashed lines: the {MIN_DUR_H} h minimum and the {MAX_DUR_H} h limit; no "
        f"event reaches the limit, so every storm is in the model whole. The five highest are labelled ("
        + ", ".join(f"{e.peak:%b %Y} {e.Rhigh_m:.2f} m" for _, e in top.iterrows())
        + f"). (b) Hours above the berm each year: in storms (coloured by window) and in groups under "
        f"{MIN_DUR_H} h, which are not storms (pale). {int(kept.sum())} of {int((kept + short).sum())} hours "
        f"above the berm, {100 * kept.sum() / (kept + short).sum():.0f}%, are in storms. Barrier3D applies a "
        "storm's peak R_high for every hour it lasts.")
    return out


# Run: verify the reproduction, then draw both figures
def main():
    apply_style()
    for line in verify():
        print("  reproduction", line)
    for f in (fig_steps, fig_events):
        print(f.__name__, "->", f()[0].relative_to(REPO))


if __name__ == "__main__":
    main()
