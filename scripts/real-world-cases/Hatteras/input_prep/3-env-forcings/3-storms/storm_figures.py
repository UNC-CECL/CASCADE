"""
Storm figures for the calibration (1997-2009) and test (2010-2025) storm windows, typed by HURDAT2.

    python scripts/input_prep/3-env-forcings/3-storms/storm_figures.py
    python scripts/input_prep/3-env-forcings/3-storms/storm_figures.py --variant v3_split12_trim24 --out-dir <dir>

Writes the record, characteristics and duration-histogram figures for the adopted
series (hat_env_forcings.DEFAULT_STORM_VARIANT) to 3-storms/figures/<window pair>/.
Details: scripts/input_prep/3-env-forcings/README.md.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-10-20
"""
import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# Hatteras/ holds the scripts; data/ and output/ live in the workspace on D: (hatteras_paths)
import sys as _hat_sys  # noqa: E402
_HAT_DIR = next(p for p in Path(__file__).resolve().parents  if (p / "hatteras_paths.py").exists())
if str(_HAT_DIR) not in _hat_sys.path:
    _hat_sys.path.insert(0, str(_HAT_DIR))
from hatteras_paths import WORKSPACE as _REPO  # noqa: E402
sys.path.insert(0, str(_HAT_DIR))

from site_layer import hat_env_forcings as env  # noqa: E402
from site_layer.hat_figure_style import (C, C_1984, C_1997, SMOOTH_RAMP,  # noqa: E402
                                         INK, INK_MUTED, apply_style, caption, figsize,
                                         open_frame, save, support_dir, _title, figure_dir)

# --- CONFIG ------------------------------------------------------------------
MHW_NAVD88 = 0.36          # generator's MHW: 0 m MHW = 0.36 m NAVD88
BERM_NAVD88 = 1.7          # generator's berm_elevation
BERM_MHW = BERM_NAVD88 - MHW_NAVD88
PERIODS = ((1997, 2009), (2010, 2025))     # storm years, both inclusive: calibration, test
PERIOD_NAMES = ("calibration", "test")
RUN_STARTS = (1996, 2009)                  # the HATTERAS_PERIODS run each window's storms feed
PERIOD_COLOURS = (C_1984, C_1997)          # calibration red, test blue (house pair)
TAG = "_".join(f"{a}_{b}" for a, b in PERIODS)
OUT_DIR = env.HINDCAST_STORMS.parent / "figures" / TAG   # figures/ holds one folder per window pair
PUBLISH = figure_dir("inputs", "3-env-forcings")   # the adopted series is also drawn into output/figures (2026-12-04)
# Duck and WIS through 2025; hat_env_forcings' defaults end 2024-12-31
DUCK_FILE = env.WATER_LEVEL_DIR / "8651370_DUCK_19840101_20251231_NAVD.csv"
WIS_FILE = env.WIS_FILE.parent / "ST63228_19840101_20251231_export_plus_archive.csv"
HIST_BIN_H = 8             # duration histogram bin width, hours

# STORM TYPE, FROM THE NHC BEST TRACKS (HURDAT2)
HURDAT2_FILE = (_REPO / "data" / "hatteras_init" / "3-env-forcings" / "1-records" / "hurdat2"
                / "hurdat2-1851-2025-091226.txt")
CAPE_HATTERAS = (35.25, -75.53)
TC_STATUSES = ("TD", "TS", "HU", "SD", "SS")
TC_NEAR_KM = 500
TC_WINDOW_H = 24
TYPES = ("tropical", "other")
TYPE_LABELS = {"tropical": f"Tropical cyclone within {TC_NEAR_KM} km",
               "other": "Other high-water event"}
# House colours (Hannah, 2026-09-29)
TYPE_COLOURS = {"tropical": C["ADDED"], "other": SMOOTH_RAMP[1]}

# The generator's total water level, rebuilt to find each event's peak hour
BEACH_SLOPE = 0.06
# -----------------------------------------------------------------------------


# Duck water level and WIS waves on one hourly index
def load_forcing():
    wl = pd.read_csv(DUCK_FILE, index_col="t", parse_dates=True)["v"]
    wis = pd.read_csv(WIS_FILE, index_col="time", parse_dates=True)
    m = pd.DataFrame({"wl": wl, "Hs": wis.waveHs, "Tp": wis.waveTp,
                      "dir": wis.waveMeanDirection}).dropna()
    sq = np.sqrt(m.Hs * 9.81 * m.Tp ** 2 / (2 * np.pi))
    m["TWL"] = m.wl + 1.1 * (0.35 * BEACH_SLOPE * sq
                             + np.sqrt((0.75 * BEACH_SLOPE * sq) ** 2 + (0.06 * sq) ** 2) / 2)
    return m


# Both windows' storm summaries as one record
def load_record(variant, forcing):
    parts = []
    for i, (a, b) in enumerate(PERIODS):
        df = pd.read_csv(env.storm_summary_file(a, b, variant), parse_dates=["StartTime", "EndTime"])
        df["pi"] = i   # which window holds the event
        parts.append(df)
    # "period" in the summary is the wave period (Tp, s), not the hindcast period
    df = pd.concat(parts, ignore_index=True).rename(columns={"period": "tp_s"})
    df["peak"] = [forcing.TWL.loc[s:e].idxmax() for s, e in zip(df.StartTime, df.EndTime)]
    df["rhigh_m"] = df.Rhigh * 10.0
    rebuilt = forcing.TWL.loc[df.peak].values - MHW_NAVD88
    if not np.allclose(rebuilt, df.rhigh_m, atol=0.01):
        raise RuntimeError("rebuilt TWL does not reproduce the summary's Rhigh; the peak hours are wrong")
    trimmed = df["trimmed_from"] if "trimmed_from" in df else pd.Series(0, index=df.index)
    df["raw_hours"] = np.where(trimmed > 0, trimmed, df.duration)
    df["frac_year"] = df.peak.dt.year + (df.peak.dt.dayofyear - 1 + df.peak.dt.hour / 24) / 365.25
    return df


# Tropical/subtropical fixes since `first_year`, with the distance (km) of each fix from Cape Hatteras
def load_hurdat2(path=HURDAT2_FILE, first_year=1990):
    rows, name = [], None
    with open(path) as f:
        for line in f:
            p = [x.strip() for x in line.split(",")]
            if p[0][:2].isalpha():                     # header: AL092011, IRENE, 39,
                name = p[1].title()
                continue
            if int(p[0][:4]) < first_year or p[3] not in TC_STATUSES:
                continue
            lat = float(p[4][:-1]) * (1 if p[4][-1] == "N" else -1)
            lon = float(p[5][:-1]) * (-1 if p[5][-1] == "W" else 1)
            rows.append((name, pd.Timestamp(p[0] + p[1]), p[3], lat, lon))
    h = pd.DataFrame(rows, columns=["tc_name", "t", "status", "lat", "lon"])
    la, lo = np.radians(h.lat), np.radians(h.lon)
    la0, lo0 = np.radians(CAPE_HATTERAS[0]), np.radians(CAPE_HATTERAS[1])
    h["km"] = 6371.0 * 2 * np.arcsin(np.sqrt(np.sin((la - la0) / 2) ** 2
                                             + np.cos(la) * np.cos(la0) * np.sin((lo - lo0) / 2) ** 2))
    return h


# Each event's type from HURDAT2: tropical near, tropical far, or nor'easter
def classify(df, forcing):
    h = load_hurdat2()
    win = pd.Timedelta(hours=TC_WINDOW_H)
    names, statuses, kms = [], [], []
    for t in df.peak:
        c = h[(h.t >= t - win) & (h.t <= t + win)]
        r = c.loc[c.km.idxmin()] if not c.empty else None
        names.append(r.tc_name if r is not None else None)
        statuses.append(r.status if r is not None else None)
        kms.append(r.km if r is not None else np.nan)
    df["tc_name"], df["tc_status"], df["tc_km"] = names, statuses, kms
    df["type"] = np.where(df.tc_km <= TC_NEAR_KM, "tropical", "other")
    df["wave_dir"] = forcing.dir.loc[df.peak].values
    df["name"] = np.where(df.type == "tropical", df.tc_name, None)
    return df


# A named storm's label
def label_text(row):
    if row["name"] == "Unnamed":    # HURDAT2's unnamed systems (the October 2000 subtropical storm)
        kind = "Subtropical" if str(row.get("tc_status", "")).startswith("S") else "Tropical"
        return f"{kind} storm {row.peak.year}"
    return f"{row['name']} {row.peak.year}"


# How the series' events were made, from its name: v3_240, v3_split12_trim24, v3_72
def rule_text(variant, df):
    import re
    split = re.search(r"split(\d+)", variant)
    trim = re.search(r"trim(\d+)", variant)
    txt = "grouped when <24 h apart, kept when ≥8 h; "
    if split:
        txt += f"each group split where the water stays below the berm ≥{split.group(1)} h; "
    if trim:
        n = int(trim.group(1))
        return txt + (f"{int((df.raw_hours > n).sum())} events longer than {n} h reach the model as the "
                      f"{n} h around their peak.")
    limit = int(re.search(r"_(\d+)$", variant).group(1))
    return txt + (f"each kept whole as the model receives it (longest {df.duration.max():.0f} h); "
                  f"an event over {limit} h would be dropped and none is.")


# The line between the two windows, labelled
def period_boundary(ax, label_y=None):
    b = PERIODS[1][0]
    ax.axvline(b, color=INK_MUTED, lw=0.7, ls=(0, (4, 2)), zorder=1)
    if label_y is not None:
        for (a, e), name, x, ha in zip(PERIODS, PERIOD_NAMES, (b - 0.3, b + 0.3), ("right", "left")):
            ax.text(x, label_y, f"{name} {a}–{e}", transform=ax.get_xaxis_transform(), ha=ha,
                    va="top", color=INK_MUTED, fontsize=7.5)


# Figure 1: the record

# Every event through time, and the count per year
def fig_record(df, variant, out_dir):
    y0, y1 = PERIODS[0][0], PERIODS[1][1]
    years = np.arange(y0, y1 + 1)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=figsize("double", height=5.4), sharex=True,
                                   gridspec_kw=dict(height_ratios=[1, 2.6], hspace=0.1))
    halo = [pe.withStroke(linewidth=2.4, foreground="white")]

    # (a) events per year, other high-water events below, tropical above
    counts = {k: df[df.type == k].groupby(df.peak.dt.year).size().reindex(years, fill_value=0)
              for k in TYPES}
    bottom = np.zeros(len(years))
    for k in ("other", "tropical"):
        ax1.bar(years + 0.5, counts[k], width=0.74, bottom=bottom, color=TYPE_COLOURS[k],
                lw=0, zorder=2)
        bottom = bottom + counts[k].values
    total = sum(counts.values())
    means = []
    for i, (a, b) in enumerate(PERIODS):
        yrs = years[(years >= a) & (years <= b)]
        m = total.loc[yrs].mean()
        means.append(m)
        ax1.plot([yrs[0] + 0.1, yrs[-1] + 0.9], [m, m], color=INK, lw=0.9, ls=(0, (5, 2)), zorder=3)
        # in the headroom above the bars, at the period's left edge
        ax1.text(yrs[0] + 0.3, 0.98, f"mean {m:.1f} events yr$^{{-1}}$ (dashed)",
                 transform=ax1.get_xaxis_transform(), ha="left", va="top", fontsize=7,
                 color=INK, path_effects=halo, zorder=4)
    ax1.set_ylabel("Events per year")
    ax1.set_ylim(0, total.max() * 1.3)
    ax1.yaxis.grid(True, zorder=0)
    ax1.set_axisbelow(True)
    open_frame(ax1)
    period_boundary(ax1)
    _title(ax1, 0, "")

    # (b) every event, coloured by type; tropical drawn last so they sit on top
    for k, size in (("other", 15), ("tropical", 19)):
        d = df[df.type == k]
        ax2.scatter(d.frac_year, d.rhigh_m, s=size, color=TYPE_COLOURS[k], alpha=0.9,
                    edgecolors="white", linewidths=0.35, zorder=3)
    ax2.axhline(BERM_MHW, color=INK_MUTED, lw=0.8, ls=(0, (4, 2)), zorder=1)
    ax2.text(y1 + 0.9, BERM_MHW + 0.04, f"berm crest ({BERM_MHW:.2f} m)", ha="right",
             fontsize=7, color=INK_MUTED, va="bottom", path_effects=halo)

    # EVERY tropical event is labelled (Hannah, 2026-09-29), once per storm
    top = (df[df["name"].notna()].sort_values("rhigh_m", ascending=False)
           .drop_duplicates(subset=["name", "calendar_year"]).sort_values("frac_year"))
    labelled = []
    for _, r in top.iterrows():
        txt = label_text(r)
        labelled.append(dict(peak=r.peak, rhigh_m_mhw=round(r.rhigh_m, 3),
                             rhigh_m_navd88=round(r.rhigh_m + MHW_NAVD88, 3),
                             hours_above_berm=int(r.raw_hours), label=txt,
                             type=r["type"], nearest_tc=r["tc_name"],
                             nearest_tc_km=round(r["tc_km"]) if np.isfinite(r["tc_km"]) else None))
    # The highest non-tropical event, marked by type (it has no official name)
    ne = df[df.type == "other"].nlargest(1, "rhigh_m").iloc[0]
    ax2.annotate("nor'easter", (ne.frac_year, ne.rhigh_m), xytext=(0, 5), textcoords="offset points",
                 ha="center", va="bottom", fontsize=6.8, fontstyle="italic", color=INK, zorder=6,
                 path_effects=[pe.withStroke(linewidth=2.2, foreground="white")])

    ax2.set_xlim(y0, y1 + 1)
    ax2.set_ylim(1.0, df.rhigh_m.max() + 0.45)
    ax2.set_ylabel(r"Peak total water level, $R_{high}$ (m above MHW)")
    ax2.set_xlabel("Year")
    ax2.set_xticks(np.arange(y0, y1 + 2, 2))
    ax2.set_xticks(np.arange(y0, y1 + 2, 1), minor=True)
    ax2.yaxis.grid(True, zorder=0)
    ax2.set_axisbelow(True)
    open_frame(ax2)
    period_boundary(ax2, label_y=0.99)
    _title(ax2, 1, "")
    _place_labels(ax2, top, [d["label"] for d in labelled], df)

    # one legend for both panels: the storm types
    handles = [Patch(color=TYPE_COLOURS[k], label=TYPE_LABELS[k]) for k in TYPES]
    fig.legend(handles=handles, loc="lower right", bbox_to_anchor=(0.9, 0.885), ncol=3,
               fontsize=7.5, handlelength=1.2)

    (c0, c1), (t0, t1) = PERIODS
    caption(fig, (
        f"Storm record for the calibration ({c0}–{c1}) and test ({t0}–{t1}) windows: the {variant} series "
        f"the model runs on ({len(df)} events). Events are hours when total water level (Duck gauge "
        f"8651370 + Stockdon 2006 R2% from WIS 63228 waves, beach slope 0.06) exceeds the berm "
        f"({BERM_NAVD88} m NAVD88 = {BERM_MHW:.2f} m MHW), " + rule_text(variant, df) + " "
        f"Dark orange: a tropical or subtropical cyclone in the NHC best tracks (HURDAT2) was within "
        f"{TC_NEAR_KM} km of Cape Hatteras within {TC_WINDOW_H} h of the event's peak "
        f"({(df.type == 'tropical').sum()} events). Slate: every other event "
        f"({(df.type == 'other').sum()}), mostly nor'easters "
        f"({int(df[df.type == 'other'].peak.dt.month.isin([10, 11, 12, 1, 2, 3, 4]).sum())} of them "
        f"peak October–April), but identified only by the absence of a nearby cyclone. Water levels "
        f"are the model's estimate from the gauge and hindcast waves, not observations at Hatteras. "
        f"Each event is placed at the hour of its peak total water level. "
        f"(a) Events per calendar year; dashed lines are each window's mean "
        f"({means[0]:.1f} yr⁻¹ {c0}–{c1}, {means[1]:.1f} yr⁻¹ {t0}–{t1}). "
        f"(b) Rhigh of every event (m above MHW; add {MHW_NAVD88} m for NAVD88). The dashed vertical "
        f"line is the {t0} boundary between the two windows. Every tropical cyclone is labelled with "
        f"its HURDAT2 name, at its highest event where it made two; the other events have no official "
        f"name and are unlabelled, except the highest, the nor'easter of {ne.peak:%B %Y}."
        + ("" if "split" in variant else " Storms less than 24 h apart are one event, so a storm that "
           "follows another closely (Jose 2017, inside Maria's event) carries the event's single peak.")))
    save(fig, out_dir / f"storm_record_{TAG}.png", bbox_inches="tight")
    plt.close(fig)
    return pd.DataFrame(labelled)


# Label placement: first free offset, highest events first
_LABEL_CANDIDATES = [(0, 5), (0, -5), (14, 6), (-14, 6), (14, -6), (-14, -6), (0, 14), (0, -14),
                     (24, 12), (-24, 12), (24, -12), (-24, -12), (0, 24), (0, -24), (34, 0), (-34, 0),
                     (30, 22), (-30, 22), (30, -22), (-30, -22), (0, 34), (0, -34)]
LABEL_PT = 6.5


# Place event labels clear of each other and the dots
def _place_labels(ax, top, texts, events):
    from matplotlib.text import Text
    fig = ax.figure
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    ax_box = ax.get_window_extent(rend)
    dots = ax.transData.transform(np.c_[events.frac_year, events.rhigh_m])
    r_dot = 3.2 * fig.dpi / 72                         # a dot's radius, display units
    placed = [t.get_window_extent(rend) for t in ax.texts]  # period, berm and nor'easter text
    # the berm line and the 2010 divider, as thin bands a label must not sit on
    from matplotlib.transforms import Bbox
    (bx, by), = ax.transData.transform([(PERIODS[1][0], BERM_MHW)])
    pad = 2.0 * fig.dpi / 72
    placed += [Bbox([[ax_box.x0, by - pad], [ax_box.x1, by + pad]]),
               Bbox([[bx - pad, ax_box.y0], [bx + pad, ax_box.y1]])]
    order = np.argsort(-top.rhigh_m.values)
    rows = list(top.iterrows())
    for i in order:
        (_, r), txt = rows[i], texts[i]
        own = ax.transData.transform((r.frac_year, r.rhigh_m))
        best = None
        for dx, dy in _LABEL_CANDIDATES:
            ann = ax.annotate(txt, (r.frac_year, r.rhigh_m), xytext=(dx, dy), textcoords="offset points",
                              ha="center", va="bottom" if dy >= 0 else "top", fontsize=LABEL_PT)
            ann.update_positions(rend)     # an annotation is only positioned at draw time
            bb = Text.get_window_extent(ann, rend).expanded(1.06, 1.2)
            ann.remove()
            inside = ax_box.x0 <= bb.x0 and bb.x1 <= ax_box.x1 and ax_box.y0 <= bb.y0 and bb.y1 <= ax_box.y1
            hit_lab = sum(bb.overlaps(o) for o in placed)
            near = ((dots[:, 0] > bb.x0 - r_dot) & (dots[:, 0] < bb.x1 + r_dot)
                    & (dots[:, 1] > bb.y0 - r_dot) & (dots[:, 1] < bb.y1 + r_dot))
            near &= np.hypot(*(dots - own).T) > 1.0          # not its own dot
            cost = (0 if inside else 1e6) + 1e4 * hit_lab + 6 * int(near.sum()) + np.hypot(dx, dy)
            if best is None or cost < best[0]:
                best = (cost, dx, dy, bb)
            if cost < 6:
                break
        _, dx, dy, bb = best
        placed.append(bb)
        ax.annotate(txt, (r.frac_year, r.rhigh_m), xytext=(dx, dy), textcoords="offset points",
                    ha="center", va="bottom" if dy >= 0 else "top", fontsize=LABEL_PT, color=INK, zorder=6,
                    arrowprops=(dict(arrowstyle="-", lw=0.4, color=INK_MUTED, shrinkA=0, shrinkB=2.5)
                                if np.hypot(dx, dy) > 10 else None),
                    path_effects=[pe.withStroke(linewidth=2.0, foreground="white")])


# Figure 2: the two periods compared

# Height, duration and seasonality by type
def fig_characteristics(df, variant, out_dir):
    fig, axs = plt.subplots(2, 2, figsize=figsize("double", height=5.4),
                            gridspec_kw=dict(hspace=0.45, wspace=0.3))
    (a, b), (c, d) = axs
    nyears = [b - a + 1 for a, b in PERIODS]
    labels = [f"{name} {a}–{b} ({n} yr)" for name, (a, b), n in zip(PERIOD_NAMES, PERIODS, nyears)]

    # (a) exceedance: events per year with Rhigh >= x
    x = np.linspace(BERM_MHW, df.rhigh_m.max() + 0.1, 300)
    for i in (0, 1):
        r = df[df.pi == i].rhigh_m.values
        a.step(x, [(r >= v).sum() / nyears[i] for v in x], where="post", color=PERIOD_COLOURS[i],
               lw=1.3, label=labels[i])
    a.set_yscale("log")
    a.set_xlabel(r"$R_{high}$ (m MHW)")
    a.set_ylabel(r"Events per year with $R_{high}$ ≥ x")
    a.set_xlim(BERM_MHW, df.rhigh_m.max() + 0.1)
    a.yaxis.grid(True, which="major")
    a.xaxis.grid(True)
    open_frame(a)
    _title(a, 0, "")

    # (b) seasonality: events per year by month
    months = np.arange(1, 13)
    wbar = 0.38
    for i in (0, 1):
        cnt = df[df.pi == i].groupby(df.peak.dt.month).size().reindex(months, fill_value=0) / nyears[i]
        b.bar(months + (i - 0.5) * wbar, cnt, width=wbar, color=PERIOD_COLOURS[i], zorder=2)
    b.set_xticks(months)
    b.set_xticklabels(list("JFMAMJJASOND"))
    b.set_xlabel("Month of peak")
    b.set_ylabel("Events per year")
    b.yaxis.grid(True, zorder=0)
    b.set_axisbelow(True)
    open_frame(b)
    _title(b, 1, "")

    # (c) hours above the berm as grouped (before any trim)
    bins = np.concatenate([np.arange(8, 49, 4), [72, 96, 144, 200]])
    for i in (0, 1):
        h = np.clip(df[df.pi == i].raw_hours.values, None, bins[-1] - 1)
        cnt, _ = np.histogram(h, bins=bins)
        c.stairs(cnt / nyears[i], np.arange(len(bins)), color=PERIOD_COLOURS[i], lw=1.3)
    c.set_xticks(np.arange(len(bins)))
    c.set_xticklabels([str(v) if v not in (200,) else "" for v in bins], fontsize=7)
    c.set_xlim(0, len(bins) - 1)
    trimmed = "trim" in variant
    if trimmed:
        hrs = int(variant.split("trim")[1])
        xi = list(bins).index(hrs)
        c.axvline(xi, color=INK_MUTED, lw=0.7, ls=(0, (4, 2)))
        c.text(xi + 0.12, 0.97, f"longer events\ntrimmed to {hrs} h", transform=c.get_xaxis_transform(),
               fontsize=6.8, color=INK_MUTED, va="top")
    c.set_xlabel("Hours above the berm (" + ("before trimming; " if trimmed else "") + "bins unequal)")
    c.set_ylabel("Events per year")
    c.yaxis.grid(True)
    open_frame(c)
    _title(c, 2, "")

    # (d) Rhigh vs peak wave period
    for i in (0, 1):
        e = df[df.pi == i]
        d.scatter(e.tp_s, e.rhigh_m, s=10, color=PERIOD_COLOURS[i], alpha=0.7,
                  edgecolors="white", linewidths=0.3)
    d.axhline(BERM_MHW, color=INK_MUTED, lw=0.7, ls=(0, (4, 2)))
    d.set_xlabel("Peak wave period, $T_p$ (s)")
    d.set_ylabel(r"$R_{high}$ (m MHW)")
    d.yaxis.grid(True)
    d.xaxis.grid(True)
    open_frame(d)
    _title(d, 3, "")

    fig.legend(handles=[Line2D([], [], color=PERIOD_COLOURS[i], lw=1.6, label=labels[i]) for i in (0, 1)],
               loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.02), fontsize=8)
    fig.subplots_adjust(bottom=0.14)

    rates = [len(df[df.pi == i]) / nyears[i] for i in (0, 1)]
    (c0, c1), (t0, t1) = PERIODS
    caption(fig, (
        f"The calibration and test windows' storm series compared ({variant}; calibration {c0}–{c1}, red, "
        f"{rates[0]:.1f} events/yr; test {t0}–{t1}, blue, {rates[1]:.1f} events/yr). Every panel is "
        f"normalised per year so the {nyears[0]}- and {nyears[1]}-year windows compare. "
        f"(a) Exceedance: events per year whose Rhigh reaches the value on the x-axis, from the berm "
        f"({BERM_MHW:.2f} m MHW) up; log scale. "
        f"(b) Events per year by the month of the peak. "
        f"(c) Length of each event above the berm as it came out of grouping "
        f"(bins widen past 48 h; the last bin holds everything ≥144 h). "
        + (f"Events right of the dashed line reach the model as the {hrs} h around their peak. " if trimmed
           else "The model receives each event at this length. ")
        + "(d) Rhigh against the event's wave period (Tp, the value the model receives)."))
    save(fig, out_dir / f"storm_characteristics_{TAG}.png", bbox_inches="tight")
    plt.close(fig)


# Figure 3: number of storms by the duration the model receives
def fig_duration_histogram(df, variant, out_dir):
    top = HIST_BIN_H * np.ceil(df.duration.max() / HIST_BIN_H)
    edges = np.arange(0, top + HIST_BIN_H, HIST_BIN_H)
    width = HIST_BIN_H * 0.42
    fig, ax = plt.subplots(figsize=figsize("double", height=3.2))
    for i, (name, (a, b)) in enumerate(zip(PERIOD_NAMES, PERIODS)):
        d = df[df.pi == i].duration.to_numpy()
        # right-closed bins, so a 24 h storm counts in 16-24
        n = np.array([((d > lo) & (d <= hi)).sum() for lo, hi in zip(edges[:-1], edges[1:])])
        ax.bar(edges[:-1] + HIST_BIN_H / 2 + (i - 0.5) * width, n, width=width, color=PERIOD_COLOURS[i],
               lw=0, label=f"{name} {a}–{b}: {len(d)} storms")
    ax.set_xlabel("Storm duration (hours above the berm)")
    ax.set_ylabel("Number of storms")
    ax.set_xticks(np.arange(0, top + 1, 24))
    ax.set_xlim(0, top)
    ax.legend(frameon=False, loc="upper right")
    open_frame(ax)
    longest = [df[df.pi == i].duration.max() for i in (0, 1)]
    (c0, c1), (t0, t1) = PERIODS
    caption(fig, (
        f"Number of storms by the duration the model receives ({variant}): calibration {c0}–{c1} (red, "
        f"{(df.pi == 0).sum()} storms, longest {longest[0]:.0f} h) and test {t0}–{t1} (blue, "
        f"{(df.pi == 1).sum()} storms, longest {longest[1]:.0f} h). Duration is the hours the total water "
        f"level stands above the {BERM_NAVD88} m NAVD88 berm, spells less than 24 h apart grouped into one "
        f"storm; {HIST_BIN_H} h bins, each holding durations above its left edge up to its right edge. "
        f"Counts, not rates: the test window is {t1 - t0 + 1} years, calibration {c1 - c0 + 1}."))
    save(fig, out_dir / f"storm_duration_histogram_{TAG}.png", bbox_inches="tight")
    plt.close(fig)


# Run: load, classify, draw the three figures
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--variant", default=env.DEFAULT_STORM_VARIANT)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = ap.parse_args()

    apply_style()
    forcing = load_forcing()
    df = classify(load_record(args.variant, forcing), forcing)
    publish = args.variant == env.DEFAULT_STORM_VARIANT and args.out_dir == OUT_DIR
    for d in [args.out_dir] + ([PUBLISH] if publish else []):
        labelled = fig_record(df, args.variant, d)
        fig_characteristics(df, args.variant, d)
        fig_duration_histogram(df, args.variant, d)
    labelled.to_csv(support_dir(args.out_dir) / f"storm_record_{TAG}_labelled_events.csv", index=False)
    types = df[["peak", "calendar_year", "rhigh_m", "raw_hours", "wave_dir", "type",
                "tc_name", "tc_status", "tc_km"]].copy()
    types["tc_km"] = types.tc_km.round(0)
    types.round(3).to_csv(support_dir(args.out_dir) / f"storm_types_{TAG}.csv", index=False)
    print(df.type.value_counts().to_string())
    print(f"{len(df)} events; figures in {args.out_dir}")
    print(labelled.to_string(index=False))


if __name__ == "__main__":
    main()
