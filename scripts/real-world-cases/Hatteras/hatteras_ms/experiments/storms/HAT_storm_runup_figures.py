"""
Pictures of the lidar run-up test: what each storm did to the dunes, and which storm-series beach slope matches it.

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/storms/HAT_storm_runup_figures.py
    python ... HAT_storm_runup_figures.py --storm isabel        (one storm; default isabel, dennis, floyd)

Reads the tables HAT_storm_lidar_runup.py writes (<study>/2-water-levels/3-lidar-runup/tables/<storm>_lidar_runup_*.csv) and, for
the example cross-sections, the same pre/post surveys on the model's 10 m domain grids. Per storm, one figure:
    (a) along the island: what the dunes did in each domain (share of profiles overwashed / face eroded / untouched),
        NCDOT hot spots marked
    (b) the test itself: pre-storm dune crest heights of the profiles that were overwashed and of those that held,
        with each slope's storm peak (Rhigh). A slope fits where its line separates the two groups
    (c)-(e) one real cross-section per outcome, pre- and post-storm lidar, with each slope's Rhigh
and one summary figure, runup_scorecard.png: storms against slopes, share of profiles each slope's Rhigh agrees with.
Hannah, 2026-12-08: the dot-cloud figures were not helpful; wanted a visual way to see the test.

Writes <study>/2-water-levels/3-lidar-runup/figures/<storm>_runup_explained.png and runup_scorecard.png

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-08
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import HAT_storm_lidar_runup as L  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
TABLES, FIGS = L.LIDAR_DIR / "tables", L.LIDAR_DIR / "figures"
STORMS = ("isabel", "dennis", "floyd")
SCORE_STORMS = (("isabel", "Isabel 2003\nBuxton-Avon, survey 5 days apart"),
                ("dennis", "Dennis 1999\nwhole island, surveys a year apart"),
                ("floyd", "Floyd 1999\nwhole island, surveys 2 weeks apart"),
                ("isabel_2001_2004", "Isabel 2003 (weak proxy)\nwhole island, surveys 3 years apart"))
SHOW = (0.04, 0.05, 0.06, 0.08, 0.10)          # slopes drawn as lines (0.07 left out to keep them readable)
REGIME_C = {"overwash": "#d7301f", "collision": "#fd8d3c", "swash": "#4a7fbf"}
REGIME_LABEL = {"overwash": "Overwashed: run-up topped the crest", "collision": "Face eroded: run-up hit the dune",
                "swash": "Untouched: run-up stayed below the toe"}
HOT_C = "#e66101"
PRE_C, POST_C = "0.55", "#2b2b8f"
X_CELLS = (-8, 26)
JUMP_M = 2.5                                    # example cross-sections: no cell-to-cell jump above this                              # cross-section window, cells from the 1996 toe pick
# -----------------------------------------------------------------------------


def agreement(t, R):
    return np.where(t.regime == "overwash", R >= t.crest_m,
                    np.where(t.regime == "collision", (R >= t.toe_m) & (R < t.crest_m), R < t.toe_m)).mean()


def slope_line(ax, R, b, vertical=False, label=True):
    kw = dict(color=L.SLOPE_C[b], lw=2.2 if b == 0.06 else 1.6, ls="-" if b == 0.06 else (0, (5, 2)), zorder=3)
    (ax.axvline if vertical else ax.axhline)(R, **kw)


def clean(t, sv, toes):
    """Profiles whose beach (seaward of the toe, in the drawn window) stays under the toe height + 1 m in both
    surveys, and with no jump over JUMP_M between neighbouring cells (buildings in the village grids)."""
    keep = []
    for idx, r in t.iterrows():
        pre, post = sv[int(r.gis)]
        toe = toes.get((int(r.gis), int(r.profile)))
        if toe is None:
            keep.append(False)
            continue
        i = slice(max(toe + X_CELLS[0], 0), toe)
        lim = pre[int(r.profile), toe] + 1
        w = slice(max(toe + X_CELLS[0], 0), toe + X_CELLS[1])
        jumps = max(np.nanmax(np.r_[np.abs(np.diff(a[int(r.profile), w])), 0]) for a in (pre, post))
        keep.append(bool(np.nanmax(np.r_[pre[int(r.profile), i], -9]) < lim and
                         np.nanmax(np.r_[post[int(r.profile), i], -9]) < lim + 1 and jumps < JUMP_M))
    return t[np.array(keep)]


def examples(t):
    """One profile per regime with a clear signal, from Buxton where it has enough of them."""
    out = {}
    for reg in ("overwash", "collision", "swash"):
        pool = t[(t.regime == reg) & t.gis.between(8, 14)]
        if len(pool) < 5:
            pool = t[t.regime == reg]
        if pool.empty:
            continue
        if reg == "overwash":
            key = (pool.crest_change_m - pool.crest_change_m.quantile(.25)).abs()
        elif reg == "collision":
            key = (pool.runup_est - pool.runup_est.median()).abs()
        else:
            key = (pool.toe_m - pool.toe_m.median()).abs() + (pool.crest_change_m.abs())
        out[reg] = pool.loc[key.idxmin()]
    return out


def storm_figure(storm):
    ev = L.EVENTS[storm]
    t = pd.read_csv(TABLES / f"{storm}_lidar_runup_profiles.csv")
    by = pd.read_csv(TABLES / f"{storm}_lidar_runup_by_domain.csv")
    split = pd.read_csv(TABLES / f"{storm}_lidar_runup_split.csv").set_index("area")
    RH = L.storm_rhigh(ev["window"])
    sv = L.surveys(storm)
    toes = pd.read_csv(L.P.EXPORT / "dune_source_rows.csv")
    toes = toes[toes.dune_row == 1]
    toe_of = {(int(a), int(b)): int(c) for a, b, c in
              toes[["domain", "alongshore_profile", "full_source_row_zero_based"]].itertuples(index=False)}
    ex = examples(clean(t, sv, toe_of))

    plt.rcParams.update({"font.family": "Arial", "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(16, 13.5))
    gs = fig.add_gridspec(3, 3, height_ratios=[.8, 1.15, 1.1], hspace=.78, wspace=.22, left=.06, right=.97,
                          top=.855, bottom=.06)

    # (a) along the island
    ax = fig.add_subplot(gs[0, :])
    bottom = np.zeros(len(by))
    for reg in ("overwash", "collision", "swash"):
        ax.bar(by.gis, by[reg] * 100, bottom=bottom, width=.85, color=REGIME_C[reg], label=REGIME_LABEL[reg])
        bottom += by[reg].to_numpy() * 100
    for _, (name, lo, hi) in L.HATTERAS_NCDOT_HOTSPOTS.items():
        ax.plot([lo - .45, lo - .45, hi + .45, hi + .45], [103, 108, 108, 103], color=HOT_C, ls=(0, (4, 2)), lw=1.4,
                clip_on=False)
        ax.text((lo + hi) / 2, 110, name.split()[0], color=HOT_C, ha="center", va="bottom", fontsize=10,
                fontweight="bold")
    ax.set_xlim(.4, 90.6 if by.gis.max() > 30 else by.gis.max() + .6)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Share of profiles (%)")
    ax.set_xlabel("Model domain (GIS number, south to north)")
    ax.set_title("(a) What the dunes did, domain by domain", loc="left", fontweight="bold", pad=38)
    ax.set_xticks(range(1, int(by.gis.max()) + 1, 1 if by.gis.max() <= 30 else 5))
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.3), ncol=3, frameon=False, fontsize=10.5)

    # (b) the test: crest heights of overwashed vs held profiles, with each slope's Rhigh
    ax = fig.add_subplot(gs[1, :2])
    bins = np.arange(1, 11.01, .25)
    held = t[t.regime != "overwash"].crest_m
    ow = t[t.regime == "overwash"].crest_m
    ax.hist(held, bins=bins, color=REGIME_C["swash"], alpha=.85, label=f"Dunes that held ({len(held)} profiles)")
    ax.hist(ow, bins=bins, color=REGIME_C["overwash"], alpha=.9, label=f"Dunes overwashed ({len(ow)} profiles)")
    top = ax.get_ylim()[1]
    for i, b in enumerate(SHOW):
        slope_line(ax, RH[b], b, vertical=True)
        ax.text(RH[b], top * (1.02 + .055 * (i % 2)), f"{b:.2f}", color=L.SLOPE_C[b] if b > .05 else "0.35",
                ha="center", fontsize=10, fontweight="bold")
    ax.text(.995, 1.12, "storm peak (Rhigh) at each beach slope ↓", transform=ax.transAxes, ha="right", fontsize=9.5,
            color="0.3")
    bx = split.loc["Buxton GIS 8-14"] if "Buxton GIS 8-14" in split.index else None
    if bx is not None and np.isfinite(bx.runup_lo_m):
        ax.axvspan(bx.runup_lo_m, bx.runup_hi_m, color="0.85", zorder=0)
        ax.text((bx.runup_lo_m + bx.runup_hi_m) / 2, top * .93, "Buxton:\nbest\ndividing\nlevel", ha="center",
                va="top", fontsize=9, color="0.3")
    ax.set_ylim(0, top)
    ax.set_xlim(1, 11)
    ax.set_xlabel("Pre-storm dune crest (m NAVD88)")
    ax.set_ylabel("Profiles")
    ax.legend(loc="upper right", frameon=False, fontsize=10)
    ax.set_title("(b) The test: a slope fits if its storm peak sits above the overwashed crests (red)\n"
                 "     and below the crests that held (blue)", loc="left", fontweight="bold", pad=30)

    # (b2) match by slope
    ax = fig.add_subplot(gs[1, 2])
    bs = list(RH)
    sc = [agreement(t, RH[b]) * 100 for b in bs]
    best = int(np.argmax(sc))
    ax.barh(range(len(bs)), sc, color=[L.SLOPE_C[b] for b in bs], height=.7,
            edgecolor=["black" if i == best else "none" for i in range(len(bs))], linewidth=1.5)
    for i, (b, s) in enumerate(zip(bs, sc)):
        ax.text(s + 1, i, f"{s:.0f}%   (peak {RH[b]:.1f} m)", va="center", fontsize=10)
    ax.set_yticks(range(len(bs)), [f"{b:.2f}" + (" base" if b == .06 else "") for b in bs])
    ax.invert_yaxis()
    ax.set_xlim(0, max(sc) * 1.6)
    ax.set_xlabel("Profiles whose outcome the slope predicts (%)")
    ax.set_title("Match by storm-series beach slope\n(best outlined)", loc="left", fontweight="bold", pad=30)

    # (c)-(e) example cross-sections
    for k, reg in enumerate(("overwash", "collision", "swash")):
        ax = fig.add_subplot(gs[2, k])
        if reg not in ex:
            ax.set_axis_off()
            continue
        r = ex[reg]
        g, j = int(r.gis), int(r.profile)
        pre, post = sv[g]
        shift = float(by.set_index("gis").post_minus_pre_m[g])
        toe = int(toes[(toes.domain == g) & (toes.alongshore_profile == j)].full_source_row_zero_based.iloc[0])
        i = np.arange(max(toe + X_CELLS[0], 0), min(toe + X_CELLS[1], pre.shape[1]))
        x = (i - toe) * 10
        zp, zq = pre[j, i] + L.MHW, post[j, i] - shift + L.MHW
        ax.fill_between(x, -1, zp, color="0.88", step="mid", zorder=0)
        ax.step(x, zp, where="mid", color=PRE_C, lw=2, label="Before the storm")
        ax.step(x, zq, where="mid", color=POST_C, lw=2, label="After the storm")
        for b in SHOW:
            slope_line(ax, RH[b], b)
            ax.text(x[-1] + 4, RH[b], f"{b:.2f}", color=L.SLOPE_C[b] if b > .05 else "0.35", va="center",
                    fontsize=9, fontweight="bold")
        ax.axvline(0, color="0.4", lw=.8, ls=":")
        ax.set_xlim(x[0], x[-1])
        lo_ = np.nanmin([np.nanmin(zp), np.nanmin(zq)])
        ax.set_ylim(max(lo_ - .3, -.5), max(np.nanmax(zp), max(RH[b] for b in SHOW)) + .5)
        ax.set_xlabel("Distance from the dune toe (m)   ocean ←   → sound")
        if k == 0:
            ax.set_ylabel("Elevation (m NAVD88)")
            ax.legend(loc="upper left", frameon=False, fontsize=9.5)
        ok = [b for b in L.SLOPES if agreement(pd.DataFrame([r]), RH[b]) > 0]
        verdict = ("slopes that predict this: " + ", ".join(f"{b:.2f}" for b in ok)) if ok else             "no slope predicts this (every peak is too high)" if reg != "overwash" else "no slope reaches this crest"
        ax.set_title(f"({'cde'[k]}) {REGIME_LABEL[reg].split(':')[0]}: GIS {g}, profile {j}", loc="left",
                     fontweight="bold", color=REGIME_C[reg], pad=20)
        ax.text(0, 1.015, verdict, transform=ax.transAxes, fontsize=9.5, color="0.25")

    fig.suptitle(f"{ev['title']}: what the dunes did, and which beach slope's storm peak explains it",
                 x=.06, ha="left", fontsize=16, fontweight="bold", y=.975)
    fig.text(.06, .935, f"Lidar: {ev['flights']}. One profile every 10 m at the 1996 dune toe picks; outcomes after "
             "Sallenger (2000). Storm peak = Duck still water + Stockdon (2006) run-up at each slope.",
             fontsize=10.5, color="0.3")
    FIGS.mkdir(parents=True, exist_ok=True)
    out = FIGS / f"{storm}_runup_explained.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  {out.name}", flush=True)


SCORE_LINES = {   # storm: (label, colour, line style, weight) for the scorecard (simplified 2026-12-09, Hannah)
    "isabel": ("Isabel 2003, Buxton–Avon\n(lidar 5 days apart)", "#d73027", "-", 2.6),
    "dennis": ("Dennis 1999, whole island\n(lidar a year apart)", "#4575b4", "-", 2.2),
    "floyd": ("Floyd 1999, whole island\n(lidar 2 weeks apart)", "#1a9850", "-", 2.2),
    "isabel_2001_2004": ("Isabel 2003, whole island\n(weak: lidar 3 years apart)", "0.6", (0, (4, 2)), 1.6),
}
PUBLISHED_SKILL = 55     # %: Stockdon et al. (2007), the storm-impact scale on the NC Outer Banks (Bonnie, Floyd)


def scorecard():
    """One line per storm: the share of dune profiles whose outcome each slope's storm peak predicts."""
    plt.rcParams.update({"font.family": "Arial"})
    fig, ax = plt.subplots(figsize=(10, 6))
    x = np.array(L.SLOPES)
    for storm, (label, c, ls, lw) in SCORE_LINES.items():
        f = TABLES / f"{storm}_lidar_runup_profiles.csv"
        if not f.exists():
            continue
        t = pd.read_csv(f)
        RH = L.storm_rhigh(L.EVENTS[storm]["window"])
        y = np.array([agreement(t, RH[b]) * 100 for b in L.SLOPES])
        ax.plot(x, y, color=c, ls=ls, lw=lw, marker="o", ms=6, zorder=3)
        k = int(np.argmax(y))
        ax.plot(x[k], y[k], "o", ms=13, mfc="none", mec=c, mew=2, zorder=4)
        ax.text(x[-1] + .002, y[-1], label, color=c if c != "0.6" else "0.45", va="center", fontsize=9.5)
    ax.axvspan(.0575, .0625, color="0.9", zorder=0)
    ax.text(.06, 2, "base\n0.06", ha="center", va="bottom", fontsize=9, color="0.35")
    ax.axhline(PUBLISHED_SKILL, color="0.4", lw=1, ls=":")
    ax.text(.0405, PUBLISHED_SKILL + 1, f"published skill for this test: {PUBLISHED_SKILL}% (Stockdon et al. 2007, "
            "NC Outer Banks)", fontsize=8.5, color="0.4", va="bottom")
    ax.set_xticks(x, [f"{b:.2f}" for b in x])
    ax.set_xlim(.038, .102)
    ax.set_ylim(0, 65)
    ax.set_xlabel("Beach slope used to build the storm series")
    ax.set_ylabel("Dune profiles whose storm response\nthe storm peak predicts (%)")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="y", color="0.93")
    fig.suptitle("Gentler slopes (0.04–0.06) best match what the dunes did in each storm", x=.02, ha="left",
                 fontsize=14, fontweight="bold")
    fig.text(.02, .02, "Each 10 m dune profile in the before/after lidar is called overwashed, face eroded or "
             "untouched;\na slope 'predicts' it if its storm peak (Duck still water + Stockdon run-up) is above the "
             "crest, between toe and crest, or below the toe.\nCircled: best slope per storm. Nor'Ida 2009 left out "
             "(its two lidar surveys read tall dunes differently).", fontsize=8.5, color="0.35")
    fig.subplots_adjust(left=.11, right=.74, top=.89, bottom=.23)
    out = FIGS / "runup_scorecard.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  {out.name}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--storm", choices=STORMS, action="append")
    args = ap.parse_args()
    for storm in args.storm or STORMS:
        storm_figure(storm)
    scorecard()
    print(f"wrote {FIGS}")


if __name__ == "__main__":
    main()
