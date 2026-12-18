"""
Methods figures for the C1/C2 dune-loss fit: how the curve was measured, fitted and tested, step by step.

    python scripts/real-world-cases/Hatteras/input_prep/13-barrier3d-parameters/1-dune-loss-c1c2/1-methods/HAT_c1c2_methods_figures.py [--only 1,2,...]

Hannah, 2026-12-11: "make more figure showing the methods and whatnot I want it to be clear how this was done".
Five figures, into data/hatteras_init/13-barrier3d-parameters/1-dune-loss-c1c2/, the first three in 1-methods/ and the
last two in 2-lidar-fit/ (captions in each folder's supporting/CAPTIONS.md; folder reorganized 2026-12-15):
    1_workflow.png        the whole procedure, data to adopted values
    2_profile.png         two real Isabel 2003 lidar profiles: what crest, lowering, loss and Rnorm are
    3_rhigh_rnorm.png     one Rhigh per storm from the series, and the crests it overtops
    1_fit.png             every profile, the bin means the fit follows, the bootstrap, the G&M envelope
    2_lidar_test.png      fitted curve against all ten lidar pairs, and each fitted storm held out
Reads the fit's inputs the same way HAT_dune_loss_fit.py does (its load() and fit_all()), and the ten-pair table of
HAT_dune_loss_validation.py. The profile figure re-bins the EAARL points (about a minute).

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-11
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
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

HERE = Path(__file__).resolve().parent
_HAT = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(HERE.parent / "2-lidar-fit"))
sys.path.insert(0, str(_HAT / "hatteras_ms" / "experiments" / "storms"))
import HAT_dune_loss_fit as F  # noqa: E402
import HAT_storm_lidar_runup as L  # noqa: E402
from hatteras_paths import WORKSPACE  # noqa: E402
from site_layer import hat_figure_style as H  # noqa: E402

# --- CONFIG ------------------------------------------------------------------
DOC = WORKSPACE / "data" / "hatteras_init" / "13-barrier3d-parameters" / "1-dune-loss-c1c2"
FIT_FIGURES = ("1_fit.png", "2_lidar_test.png")        # in 2-lidar-fit/; the others in 1-methods/
PAIRS = DOC / "2-lidar-fit" / "tables" / "dune_loss_profiles_all_pairs.csv"
C_ADOPTED = (25.1, 3.97)              # option C on climb-rule crests, adopted 2026-12-11 (was 23.1, 1.25)
GM_UPPER, GM_LOWER = (6.0, 4.0), (32.0, 7.0)   # Goldstein and Moore (2016) envelopes, most / least erosion
COL = {"C": "#2166ac", "default": "0.35", "obs": H.INK, "env": "0.86", "held": "#d6604d"}
STORM_C = {"Isabel 2003": "#d73027", "Floyd 1999": "#4575b4", "Dorian 2019": "#fc8d59"}
FITTED = ("Isabel 2003", "Floyd 1999", "Dorian 2019")
BINS = [0, .4, .6, .8, 1, 1.2, 1.4, 1.7, 2.0, 2.6]
RS = np.linspace(0.01, 2.8, 300)
# -----------------------------------------------------------------------------


def curve(r, c):
    return np.asarray(r, float) / (c[0] + np.asarray(r, float) * (np.asarray(r, float) - c[1]))


def fitted_profiles():
    d = F.load(F.SLOPE)
    return d[d.fitted].copy()


def fit_c(u):
    """C's fit (HAT_dune_loss_fit.fit_all) without the bootstrap: every profile plus the zero-loss anchors."""
    grid = np.linspace(0.01, 3, 300)

    def res(p, x, y):
        x, y = np.r_[x, F.ANCHORS], np.r_[y, np.zeros(len(F.ANCHORS))]
        pen = 10 * np.clip(0.05 - (p[0] + grid * (grid - p[1])).min(), 0, None)
        return np.r_[F.dloss_smooth(x, *p) - y, pen]
    return least_squares(res, F.C_DEFAULT, args=(u.rnorm.to_numpy(), u.f_obs.to_numpy()),
                         bounds=([0.05, -20], [200, 20])).x


def boot_mean(x, n=1000, seed=1973):
    rng = np.random.default_rng(seed)
    x = np.asarray(x)
    if len(x) < 2:
        return np.nan, np.nan
    m = rng.choice(x, (n, len(x))).mean(axis=1)
    return np.percentile(m, 2.5), np.percentile(m, 97.5)


def title(ax, i, text):
    ax.set_title(f"({chr(97 + i)}) {text}", loc="left")


def out(name):
    folder = DOC / ("2-lidar-fit" if name in FIT_FIGURES else "1-methods")
    folder.mkdir(parents=True, exist_ok=True)
    return folder / name


# ----------------------------------------------------------------------------- 1. workflow
def fig_workflow(u, p):
    n = u.event.value_counts()
    fig, ax = plt.subplots(figsize=H.figsize("double", height=5.4))
    ax.set_axis_off()
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 60)
    cols = {"data": "#deebf7", "measure": "#e5f5e0", "fit": "#efedf5", "test": "#fee6ce", "adopt": "#c6dbef"}

    def box(x, y, w, h, head, body, kind):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.25,rounding_size=1.2",
                                    fc=cols[kind], ec="0.55", lw=0.6))
        ax.text(x + 0.8, y + h - 1.0, head, fontsize=7.4, fontweight="bold", va="top")
        ax.text(x + 0.8, y + h - 1.8 - 2.4 * (head.count("\n") + 1), body, fontsize=6.2, va="top",
                linespacing=1.35)

    def arrow(a, b):
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=9, lw=0.9, color="0.35"))

    for x, t in ((1, "1  Data"), (27, "2  Measure, per profile"), (53, "3  Fit"), (77, "4  Test and choose")):
        ax.text(x, 59, t, fontsize=9, fontweight="bold", color=H.INK_MUTED, va="top")
    box(1, 25, 23, 29, "Lidar pairs around\na storm",
        "Fitted (surveys days apart):\n Isabel 2003: EAARL\n   16 → 21 Sep\n Floyd 1999: ATM\n   Sep → 18 Sep\n"
        " Dorian 2019: SfM DEMs\n   30 Aug → 8 Sep\nTest only: 7 more pairs\n (Nor'Ida 2009, six 1-3 yr)", "data")
    box(1, 1, 23, 20, "Storm water level",
        "The model's own storm series:\nDuck gauge + Stockdon\nrun-up (WIS waves),\nbeach slope 0.06\n\n"
        "Rhigh = largest event in\nthe storm's window\n(one value for the island)", "data")
    box(27, 1, 23, 53, "50 cross-shore profiles\nper 500 m domain",
        "Both surveys binned onto\nthe model's 10 m cells;\npost-storm survey matched\nto pre-storm on the\nback barrier\n\n"
        "Crest = highest pre-storm\ncell within 80 m landward\nof the dune toe; if still\nrising at 80 m, followed\nto the peak (climb rule);\nheight D above MHW\n\n"
        "Lowering ΔD = pre crest\nminus highest post-storm\ncell in the same band\n\n"
        "Loss = ΔD / D  (gain = 0)\nRnorm = Rhigh / D\n(both above MHW)", "measure")
    box(53, 20, 21, 34, "Least-squares fit",
        "Dloss = Rnorm /\n (C1 + Rnorm (Rnorm − C2))\n\n"
        f"to all {len(u):,} profiles:\n Isabel {n.get('Isabel 2003', 0):,}\n Floyd {n.get('Floyd 1999', 0):,}\n"
        f" Dorian {n.get('Dorian 2019', 0):,}\nRnorm < 1 included,\n+ zero-loss points at\nRnorm 0.02-0.2\n"
        "(Goldstein and Moore\nstyle)", "fit")
    box(53, 1, 21, 15, "Uncertainty",
        "200 bootstrap resamples\nof the profiles → spread\nof C1, C2 and the curve", "fit")
    box(77, 32, 22, 22, "Test on the lidar",
        "All 10 pairs: observed\nmean loss vs the curve,\nRnorm > 1\nEach fitted storm left\nout and refitted\n"
        "Default and G&M envelope\nscored the same way", "test")
    box(77, 13, 22, 15, "Test in the model",
        "Hindcasts 1996-2009 and\n2009-2025 (not in the fit):\ncrest, overwash, shoreline;\nflat losses 2.5-16% too", "test")
    box(77, 1, 22, 8, "Adopted 2026-12-11",
        f"C1 {C_ADOPTED[0]}, C2 {C_ADOPTED[1]} (option C)", "adopt")
    for a, b in (((24.6, 40), (26.4, 40)), ((24.6, 11), (26.4, 11)), ((50.6, 37), (52.4, 37)),
                 ((63.5, 19.4), (63.5, 16.6)), ((74.6, 43), (76.4, 43)), ((74.6, 9), (76.4, 20)),
                 ((88, 31.4), (88, 28.6)), ((88, 12.4), (88, 9.6))):
        arrow(a, b)
    H.caption(fig, "How the Barrier3D dune-loss parameters C1 and C2 were fitted to Hatteras and tested. "
                   "(1) Data: lidar or DEM surveys flown days before and after three storms (fitted) and seven further "
                   "pairs used only for testing; the storm water level is the model's own storm series (Duck gauge "
                   "plus Stockdon run-up from WIS waves at beach slope 0.06), one Rhigh per storm. (2) Each domain's "
                   "50 cross-shore profiles give the pre-storm dune crest height D above MHW, its lowering, the loss "
                   "fraction and Rnorm = Rhigh / D. (3) Barrier3D's dune-loss formula is fitted by least squares to "
                   "every profile, with zero-loss points near Rnorm 0 as in Goldstein and Moore (2016); a bootstrap "
                   "gives the spread. (4) The curve is tested on all ten lidar pairs and with each fitted storm left "
                   "out, and in model hindcasts for 1996-2009 and the independent 2009-2025 period "
                   f"(3-model-tests/). Adopted: C1 {C_ADOPTED[0]}, C2 {C_ADOPTED[1]} (option C, lidar crests by the climb rule), 2026-12-11. "
                   f"This fit reproduces C1 {p[0]:.2f}, C2 {p[1]:.2f}.")
    H.save(fig, out("1_workflow.png"), bbox_inches="tight", close=True)


# ----------------------------------------------------------------------------- 2. profiles
def isabel_profiles():
    """{gis: (pre, post shifted, toes)} for the Isabel EAARL pair, as HAT_storm_lidar_runup.run() builds them."""
    picks = pd.read_csv(L.P.EXPORT / "dune_source_rows.csv")
    d1 = picks[picks.dune_row == 1]
    tab = pd.read_csv(L.LIDAR_DIR / "tables" / "isabel_lidar_runup_profiles.csv")
    grids, shifts = {}, {}
    for g, (pre, post) in L.surveys("isabel").items():
        if not np.isfinite(pre).any() or not np.isfinite(post).any():
            continue
        toes = d1[d1.domain == g].set_index("alongshore_profile").full_source_row_zero_based
        back = np.zeros_like(pre, bool)
        for j, toe in toes.items():
            back[j, int(toe) + L.DATUM_FROM:] = True
        both = back & np.isfinite(pre) & np.isfinite(post)
        shifts[g] = float(np.median((post - pre)[both])) if both.sum() >= L.DATUM_MIN_CELLS else np.nan
        grids[g] = (pre, post, toes)
    island = float(np.nanmedian(list(shifts.values())))
    return {g: (pre, post - (shifts[g] if np.isfinite(shifts[g]) else island), toes)
            for g, (pre, post, toes) in grids.items()}, tab


def clean_crest(grids, gis, j):
    """The crest sits inside the search band and nothing higher lies just beyond it."""
    pre, _, toes = grids[int(gis)]
    toe = int(toes[int(j)])
    seg = pre[int(j), toe:toe + L.CREST_CELLS + 1]
    beyond = pre[int(j), toe + L.CREST_CELLS + 1:toe + L.CREST_CELLS + 5]
    return int(np.argmax(seg)) <= L.CREST_CELLS - 2 and not (np.nanmax(beyond) > seg.max() - 0.3)


def pick_examples(tab, R, grids):
    t = tab.copy()
    t["D"] = t.crest_m - L.MHW
    t = t[t.D > 0.5]
    t["rnorm"] = (R - L.MHW) / t.D
    t["loss"] = (-t.crest_change_m / t.D).clip(0, 1)
    t0 = t.copy()
    t = t[[clean_crest(grids, r.gis, r.profile) for r in t.itertuples()]]
    a = t[(t.rnorm.between(1.05, 1.6)) & t.loss.between(0.10, 0.35)]
    a = a.iloc[(a.loss - 0.18).abs().argsort()].iloc[0]
    b = t[(t.rnorm.between(1.1, 1.6)) & (t.loss == 0) & (t.crest_change_m.abs() < 0.15)]
    b = b.iloc[(b.rnorm - 1.3).abs().argsort()].iloc[0]
    n = np.array([L.crest_cells(grids[int(r.gis)][0][int(r.profile)], int(grids[int(r.gis)][2][int(r.profile)]))
                  for r in t0.itertuples()])
    c = t0[(n >= 10) & (n <= 13) & t0.rnorm.between(1.0, 1.4).to_numpy()]
    c = c.iloc[(c.loss - 0.12).abs().argsort()].iloc[0]
    return a, b, c


def profile_panel(ax, i, pre, post, toe, R, head):
    n = L.crest_cells(pre, toe)
    r0, r1 = max(toe - 6, 0), min(toe + max(n, 12) + 4, len(pre))
    x = (np.arange(r0, r1) - toe) * H.CELL_M
    seg = np.arange(toe, toe + n + 1)
    c = toe + int(np.argmax(pre[seg]))
    cp = toe + int(np.argmax(post[seg]))
    D, Dpost = pre[c], post[cp]
    dD = max(D - Dpost, 0.0)
    ax.axvspan(0, L.CREST_CELLS * H.CELL_M, color="0.93", zorder=0)
    ax.text(L.CREST_CELLS * H.CELL_M / 2, 0.98, "crest search\n(toe to 80 m)", ha="center",
            va="top", fontsize=6, color=H.INK_MUTED, transform=ax.get_xaxis_transform())
    if n > L.CREST_CELLS:
        ax.axvspan(L.CREST_CELLS * H.CELL_M, n * H.CELL_M, facecolor="none", edgecolor="0.7", hatch="////",
                   lw=0, zorder=0)
        ax.text(n * H.CELL_M + 17, 0.76, "climbed:\nstill rising\nat 80 m", ha="left", va="top", fontsize=6,
                color=H.INK_MUTED, transform=ax.get_xaxis_transform())
    ax.axhline(0, color=H.INK_MUTED, lw=0.6)
    ax.text(x[-1], 0.05, "MHW", ha="right", va="bottom", fontsize=7, color=H.INK_MUTED)
    ax.axhline(R, color=COL["C"], lw=1.0, ls="--")
    ax.text(x[-1], R + 0.06, f"Rhigh {R:.2f} m", fontsize=6.5, color=COL["C"], va="bottom", ha="right")
    ax.plot(x, pre[r0:r1], "-o", color=H.INK, lw=1.4, ms=2.5, label="Pre-storm, 16 Sep 2003")
    ax.plot(x, post[r0:r1], "-o", color="#f4a582", lw=1.4, ms=2.5, label="Post-storm, 21 Sep 2003")
    ax.plot(0, pre[toe], "v", color=H.INK_MUTED, ms=6)
    ax.annotate("dune toe", (0, pre[toe]), xytext=(-4, -14), textcoords="offset points", fontsize=6.5,
                ha="right", color=H.INK_MUTED)
    xc, xcp = (c - toe) * H.CELL_M, (cp - toe) * H.CELL_M
    ax.plot(xc, D, "o", mfc="white", mec=H.INK, ms=7, mew=1.2, zorder=5)
    ax.plot(xcp, Dpost, "o", mfc="white", mec="#d6604d", ms=7, mew=1.2, zorder=5)
    xb = xc - 9
    ax.annotate("", (xb, 0), (xb, D), arrowprops=dict(arrowstyle="<->", lw=0.8, color=H.INK))
    ax.text(xb - 2, D / 2, f"D = {D:.2f} m", rotation=90, ha="right", va="center", fontsize=6.5)
    if dD > 0.02:
        xd = xc + 9
        ax.annotate("", (xd, Dpost), (xd, D), arrowprops=dict(arrowstyle="<->", lw=0.8, color="#d6604d"))
        ax.text(xd + 2, (D + Dpost) / 2, f"ΔD\n{dD:.2f} m", ha="left", va="center", fontsize=6.5, color=H.INK)
    loss, rn = dD / D, R / D
    ax.text(0.98, 0.03, f"loss = ΔD / D = {loss:.2f}\nRnorm = Rhigh / D = {rn:.2f}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5,
            bbox=dict(fc="white", ec="0.8", lw=0.5, boxstyle="round,pad=0.35"))
    title(ax, i, head)
    ax.grid(axis="y")
    ax.set_xlim(x[0] - 3, x[-1] + 3)
    return loss, rn


def fig_profile():
    R = F.rhigh(F.EVENTS["Isabel 2003"][1]) - L.MHW
    grids, tab = isabel_profiles()
    a, b, c = pick_examples(tab, R + L.MHW, grids)
    fig, axs = plt.subplots(1, 3, figsize=H.figsize("double", height=3.3), sharey=True,
                            gridspec_kw=dict(wspace=0.08))
    res = []
    for i, (ax, row, t) in enumerate(zip(axs, (a, b, c), ("Lowered", "Not lowered", "Crest past 80 m"))):
        pre, post, toes = grids[int(row.gis)]
        j = int(row.profile)
        res.append(profile_panel(ax, i, pre[j], post[j], int(toes[j]), R, f"{t} (GIS {int(row.gis)}, no. {j})"))
        ax.set_xlabel("Landward of the dune toe (m)" if i == 1 else "")
    axs[0].set_ylabel("Elevation (m above MHW)")
    axs[0].set_ylim(-0.8, max(R + 1.0, axs[0].get_ylim()[1]))
    fig.legend(*axs[0].get_legend_handles_labels(), loc="lower center", ncol=2, fontsize=7.5,
               bbox_to_anchor=(0.5, -0.12))
    H.caption(fig, "How each lidar profile gives one data point for the fit, shown on two Hurricane Isabel profiles "
                   "(USGS EAARL bare earth, 16 and 21 Sep 2003, binned to the model's 10 m cells; the post-storm "
                   "survey shifted to match the pre-storm one on the back barrier, which removes its ~0.45 m datum "
                   "bias). The dune toe is the 1996 front-row pick; the crest is the highest pre-storm cell within 80 "
                   "m landward of it (grey band) or, when the ground is still rising at 80 m, the peak reached by "
                   "following it landward (hatched; the climb rule, adopted 2026-12-11), with height D above MHW "
                   "(open black circle). The lowering ΔD is the "
                   "pre-storm crest minus the highest post-storm cell in the same band (open red circle), so a crest "
                   "that shifts landward is not counted as lost. Loss = ΔD / D, a gain counts as zero; Rnorm = Rhigh / "
                   f"D, with Rhigh the largest event of the storm series in Isabel's window ({R:.2f} m above MHW, "
                   f"dashed). (a) An overtopped dune that lost {res[0][0]:.2f} of its height at Rnorm {res[0][1]:.2f}. "
                   f"(b) A dune the same Rhigh overtops (Rnorm {res[1][1]:.2f}) that lost nothing: the island-wide "
                   "Rhigh tops many crests the local water did not reach, which is why the fitted loss is small "
                   "and why the scatter in 2-lidar-fit/1_fit.png is wide. "
                   f"(c) A dune wider than 80 m: the ground still rises at the band's edge, so the crest is read at "
                   f"the peak beyond it (loss {res[2][0]:.2f}, Rnorm {res[2][1]:.2f}); with the 80 m band alone it "
                   "would have been read on the dune face, too low.")
    H.save(fig, out("2_profile.png"), bbox_inches="tight", close=True)


# ----------------------------------------------------------------------------- 3. Rhigh and Rnorm
def fig_rhigh(u):
    s = pd.read_csv(sorted((F.SERIES / f"b{F.SLOPE:.2f}").glob("*_summary.csv"))[0],
                    parse_dates=["StartTime", "EndTime"])
    fig, axs = plt.subplots(2, 3, figsize=H.figsize("double", height=5.0),
                            gridspec_kw=dict(height_ratios=[1, 1.15], hspace=0.55, wspace=0.28))
    for k, name in enumerate(FITTED):
        w0, w1 = (pd.Timestamp(t) for t in F.EVENTS[name][1])
        R = F.rhigh(F.EVENTS[name][1]) - L.MHW
        ax = axs[0, k]
        near = s[(s.EndTime >= w0 - pd.Timedelta(days=20)) & (s.StartTime <= w1 + pd.Timedelta(days=20))]
        inw = (near.EndTime >= w0) & (near.StartTime <= w1)
        ax.axvspan(w0, w1, color="0.94", zorder=0)
        ax.vlines(near.StartTime, 0, near.Rhigh * 10, color=np.where(inw, "0.45", "0.75"), lw=1.2)
        top = near[inw].Rhigh.idxmax()
        ax.plot(near.StartTime[top], near.Rhigh[top] * 10, "o", color=STORM_C[name], ms=6, zorder=5)
        ax.annotate(f"Rhigh {R:.2f} m", (near.StartTime[top], R), xytext=(5, 2), textcoords="offset points",
                    fontsize=7, va="bottom")
        ax.set_ylim(0, 6)
        ax.set_xlim(w0 - pd.Timedelta(days=20), w1 + pd.Timedelta(days=20))
        ax.xaxis.set_major_locator(matplotlib.dates.DayLocator(bymonthday=[1]))
        ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("1 %b\n%Y"))
        ax.text(0.02, 0.97, "storm window", transform=ax.transAxes, fontsize=6.5, color=H.INK_MUTED, va="top")
        title(ax, k, name)
        if k == 0:
            ax.set_ylabel("Event Rhigh\n(m above MHW)")
        ax.grid(axis="y")

        ax = axs[1, k]
        e = u[u.event == name]
        D = e.crest_m - L.MHW
        bins = np.arange(0.5, 8.01, 0.25)
        ax.hist(D[D >= R], bins, color="0.78", label="crest above Rhigh: Rnorm < 1")
        ax.hist(D[D < R], bins, color=STORM_C[name], label="crest below Rhigh: Rnorm > 1, overtopped")
        ax.axvline(R, color=H.INK, lw=0.9, ls="--")
        ax.text(R, 0.97, f" Rhigh {R:.2f} m", transform=ax.get_xaxis_transform(), fontsize=7, va="top")
        ax.text(0.97, 0.62, f"{len(e):,} profiles\n{(D < R).sum():,} overtopped\n({(D < R).mean():.1%})", transform=ax.transAxes,
                ha="right", va="top", fontsize=7)
        ax.set_xlim(0.5, 8)
        title(ax, k + 3, "Pre-storm crests")
        ax.set_xlabel("Crest height D (m above MHW)")
        if k == 0:
            ax.set_ylabel("Profiles")
        ax.grid(axis="y")
    h = [plt.Rectangle((0, 0), 1, 1, color="0.78"), plt.Rectangle((0, 0), 1, 1, color="0.45")]
    fig.legend(h, ["Crest above Rhigh (Rnorm < 1): Barrier3D lowers nothing",
                   "Crest below Rhigh (Rnorm > 1): overtopped, lowered by the curve (bar colour = storm)"],
               loc="lower center", ncol=2, fontsize=7, bbox_to_anchor=(0.5, -0.04))
    H.caption(fig, "Where Rnorm comes from. (a-c) The model's storm series at beach slope 0.06 (Duck gauge still water "
                   "plus Stockdon run-up from WIS waves), one stem per storm event, 20 days either side of each "
                   "storm's window (shaded). The storm's Rhigh is the largest event in the window (coloured dot); it "
                   "is one number for the whole island, the same value Barrier3D sees in the hindcast. (d-f) The "
                   "pre-storm dune crest heights of every profile (crest more than 0.5 m above MHW) with that Rhigh "
                   "(dashed). Crests lower than Rhigh have Rnorm = Rhigh / D > 1 and are lowered by Barrier3D's "
                   "curve; crests higher than Rhigh have Rnorm < 1 and Barrier3D leaves them alone. Isabel overtops "
                   "a large share of the profiles; Floyd and Dorian almost none, so the fit's Rnorm > 1 part rests "
                   "mainly on Isabel.")
    H.save(fig, out("3_rhigh_rnorm.png"), bbox_inches="tight", close=True)


# ----------------------------------------------------------------------------- 4. fit
def fig_fit(u, p, boot):
    fb = np.array([curve(RS, b) for b in boot])
    lo, hi = np.percentile(fb, 5, axis=0), np.percentile(fb, 95, axis=0)
    fig = plt.figure(figsize=H.figsize("double", height=6.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1], hspace=0.42, wspace=0.28)
    axa, axb, axc = fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

    def guides(ax, ymax, label=True, note=(0.98, 0.5, "right")):
        lab = (lambda t: t) if label else (lambda t: None)
        ax.fill_between(RS, curve(RS, GM_LOWER), np.minimum(curve(RS, GM_UPPER), 1), color=COL["env"], lw=0,
                        zorder=0, label=lab("Goldstein and Moore (2016) envelope"))
        ax.axvspan(0, 1, color="0.97", zorder=-1)
        ax.axvline(1, color=H.INK_MUTED, lw=0.6)
        ax.text(note[0], ymax * note[1], "Rnorm < 1:\nBarrier3D\nlowers nothing", ha=note[2], va="center",
                fontsize=6.5, color=H.INK_MUTED)
        ax.plot(RS, F.dloss_smooth(RS, *F.C_DEFAULT), "--", color=COL["default"], lw=1.3,
                label=lab(f"Barrier3D default (C1 {F.C_DEFAULT[0]}, C2 {F.C_DEFAULT[1]})"))
        ax.fill_between(RS, lo, hi, color=COL["C"], alpha=0.25, lw=0)
        ax.plot(RS, curve(RS, p), color=COL["C"], lw=2,
                label=lab(f"Fitted (C1 {p[0]:.1f}, C2 {p[1]:.2f}; 5-95% band)"))
        ax.set_xlim(0, 2.6)
        ax.set_ylim(-0.01, ymax)
        ax.set_xlabel("Rnorm = Rhigh / crest height (both above MHW)")
        ax.grid(True)

    # (a) every profile
    hb = axa.hexbin(u.rnorm, u.f_obs, gridsize=(70, 24), extent=(0, 2.6, 0, 0.8), bins="log", mincnt=1,
                    cmap="Greys", linewidths=0.1, zorder=1)
    guides(axa, 0.8)
    axa.plot(F.ANCHORS, np.zeros(len(F.ANCHORS)), "x", color="#d6604d", ms=6, mew=1.5, zorder=6,
             label="Zero-loss points added near Rnorm 0")
    zero = (u.f_obs == 0).mean()
    axa.text(1.03, 0.45, f"{len(u):,} profiles, 3 storms\n{zero:.0%} lost nothing (row at 0)",
             fontsize=7, va="top")
    cb = fig.colorbar(hb, ax=axa, pad=0.01, fraction=0.03)
    cb.set_label("Profiles per cell", fontsize=7)
    axa.set_ylabel("Loss = ΔD / D")
    axa.legend(loc="upper left", fontsize=6.8, ncol=2)
    title(axa, 0, "Every profile the curve was fitted to")

    # (b) bin means: what a least-squares fit follows
    guides(axb, 0.2, label=False, note=(0.04, 0.9, "left"))
    cut = pd.cut(u.rnorm, BINS)
    for name, g in u.groupby("event"):
        gb = g.groupby(pd.cut(g.rnorm, BINS), observed=True)
        rows = [(iv.mid, x.f_obs.mean(), *boot_mean(x.f_obs), len(x)) for iv, x in gb if len(x) >= 5]
        if rows:
            r = np.array(rows, float)
            off = {"Isabel 2003": 0, "Floyd 1999": -0.03, "Dorian 2019": 0.03}[name]
            axb.errorbar(r[:, 0] + off, r[:, 1], yerr=[r[:, 1] - r[:, 2], r[:, 3] - r[:, 1]], fmt="o", ms=3.5,
                         color=STORM_C[name], lw=0.8, capsize=1.5, label=f"{name} mean, 95% CI", zorder=5)
    allb = u.groupby(cut, observed=True).f_obs.agg(["mean", "size"])
    axb.plot([iv.mid for iv in allb.index], allb["mean"], "s", mfc="white", mec=H.INK, ms=5, mew=1.0, zorder=6,
             label="All three storms, mean")
    axb.set_ylabel("Mean loss per Rnorm bin")
    axb.legend(loc="upper left", fontsize=6.2, handlelength=1.2, bbox_to_anchor=(0.36, 1.0))
    title(axb, 1, "Bin means, the trend the fit follows")

    # (c) bootstrap
    axc.scatter(boot[:, 0], boot[:, 1], s=7, color=COL["C"], alpha=0.45, lw=0, label="200 bootstrap fits")
    axc.plot(*p, "o", color=COL["C"], mec="white", ms=8, mew=1.2, label="Fit to all profiles")
    for c, t, xy in ((F.C_DEFAULT, "Barrier3D default", (6, 4)), (GM_UPPER, "G&M most erosion", (0, -12)),
                     (GM_LOWER, "G&M least erosion", (-6, -12))):
        axc.plot(*c, "D", color=COL["default"], ms=5)
        axc.annotate(t, c, xytext=xy, textcoords="offset points", fontsize=6.5,
                     ha="right" if xy[0] < 0 else ("center" if xy[0] == 0 else "left"))
    c1lo, c1hi = np.percentile(boot[:, 0], [5, 95])
    c2lo, c2hi = np.percentile(boot[:, 1], [5, 95])
    axc.text(0.03, 0.04, f"5-95%: C1 {c1lo:.1f} to {c1hi:.1f}\n         C2 {c2lo:.2f} to {c2hi:.2f}",
             transform=axc.transAxes, fontsize=7, va="bottom")
    axc.set_xlabel("C1")
    axc.set_ylabel("C2")
    axc.set_xlim(0, 36)
    axc.set_ylim(-2, 8)
    axc.grid(True)
    axc.legend(loc="upper left", fontsize=6.5, bbox_to_anchor=(0.0, 0.88))
    title(axc, 2, "Bootstrap spread of C1 and C2")
    H.caption(fig, "The least-squares fit of Barrier3D's dune-loss formula, Dloss = Rnorm / (C1 + Rnorm (Rnorm − C2)), "
                   f"to the three storm lidar pairs (Isabel 2003, Floyd 1999, Dorian 2019). (a) All {len(u):,} "
                   "profiles (log-scaled density), loss against Rnorm, both as in 1-methods/2_profile.png; the five "
                   "zero-loss points near Rnorm 0 (red crosses) follow Goldstein and Moore (2016), who added them so "
                   "loss goes to zero as Rnorm goes to zero. The fit uses every profile, Rnorm < 1 included, although "
                   "Barrier3D applies the curve only above 1 (light band). (b) Mean loss per Rnorm bin (bins with at "
                   "least five profiles; 95% bootstrap intervals), per storm and pooled: a least-squares fit follows "
                   "these means, not the medians, which are zero in most bins. (c) The fit repeated on 200 bootstrap "
                   "resamples of the profiles, against Barrier3D's default and Goldstein and Moore's two envelope "
                   "curves (grey band in a and b; C1 6 / C2 4 for most erosion, 32 / 7 for least). The blue band in "
                   "a and b is the 5-95% range of the bootstrap curves. The fitted curve lies at the low-loss edge of "
                   "the envelope up to Rnorm about 1.5 and below it beyond; the few profiles above 1.5 (almost all "
                   "Isabel) lost less than the envelope's lower edge.")
    H.save(fig, out("1_fit.png"), bbox_inches="tight", close=True)


# ----------------------------------------------------------------------------- 5. lidar test
def fig_test(u, p):
    a = pd.read_csv(PAIRS)
    a = a[a.rnorm > 1]
    rows = []
    for name, g in a.groupby("event"):
        lo, hi = boot_mean(g.f_obs)
        rows.append(dict(event=name, group=g.group.iloc[0], n=len(g), obs=g.f_obs.mean(), lo=lo, hi=hi,
                         C=curve(g.rnorm, p).mean(), default=F.dloss_smooth(g.rnorm, *F.C_DEFAULT).mean(),
                         gml=curve(g.rnorm, GM_LOWER).mean()))
    t = pd.DataFrame(rows)
    t["fitted"] = t.event.isin(FITTED)
    t = t.sort_values(["group", "obs"], ascending=[True, True]).reset_index(drop=True)   # long pairs low, tight on top

    held = []
    for name in FITTED:
        ph = fit_c(u[u.event != name])
        g = a[a.event == name]
        lo, hi = boot_mean(g.f_obs)
        held.append(dict(event=name, n=len(g), obs=g.f_obs.mean(), lo=lo, hi=hi, C=curve(g.rnorm, p).mean(),
                         held=curve(g.rnorm, ph).mean(), c1=ph[0], c2=ph[1],
                         default=F.dloss_smooth(g.rnorm, *F.C_DEFAULT).mean()))
    hd = pd.DataFrame(held)

    fig, (axa, axb) = plt.subplots(1, 2, figsize=H.figsize("double", height=3.8),
                                   gridspec_kw=dict(width_ratios=[1.45, 1], wspace=0.5))
    y = np.arange(len(t))
    axa.errorbar(t.obs, y, xerr=[t.obs - t.lo, t.hi - t.obs], fmt="o", color=COL["obs"], ms=5, capsize=2,
                 lw=0.9, label="Lidar, mean and 95% CI", zorder=5)
    axa.plot(t.C, y, "|", color=COL["C"], ms=11, mew=2.2, label=f"Fitted C ({p[0]:.1f}, {p[1]:.2f}), all three storms")
    axa.plot(t.gml, y, "|", color="#9e9ac8", ms=9, mew=1.6, label="G&M least erosion (32, 7)")
    axa.plot(t.default, y, "|", color=COL["default"], ms=11, mew=2.2, label="Barrier3D default (8.8, 4.6)")
    lab = [f"{e}{'  (fitted)' if f else ''}  n={n}" for e, f, n in zip(t.event, t.fitted, t.n)]
    axa.set_yticks(y, lab, fontsize=7)
    for tick, f in zip(axa.get_yticklabels(), t.fitted):
        tick.set_fontweight("bold" if f else "normal")
    split = (t.group == "long").sum() - 0.5
    axa.axhline(split, color=H.INK_MUTED, lw=0.6)
    axa.text(0.36, split + 0.12, "surveys days to months apart", transform=axa.get_yaxis_transform(),
             ha="center", va="bottom", fontsize=6.5, color=H.INK_MUTED)
    axa.text(0.36, split - 0.12, "surveys 1-3 years apart", transform=axa.get_yaxis_transform(), ha="center",
             va="top", fontsize=6.5, color=H.INK_MUTED)
    axa.set_xlim(0, 0.36)
    axa.set_xlabel("Mean loss, profiles with Rnorm > 1")
    axa.grid(axis="x")
    title(axa, 0, "All ten lidar pairs")

    yb = np.arange(len(hd))
    axb.errorbar(hd.obs, yb, xerr=[hd.obs - hd.lo, hd.hi - hd.obs], fmt="o", color=COL["obs"], ms=5, capsize=2,
                 lw=0.9, zorder=5)
    axb.plot(hd.held, yb, "|", color=COL["held"], ms=11, mew=2.2, label="Refitted without this storm")
    axb.plot(hd.C, yb, "|", color=COL["C"], ms=11, mew=2.2)
    axb.plot(hd.default, yb, "|", color=COL["default"], ms=11, mew=2.2)
    axb.set_yticks(yb, [f"{e}  n={n}" for e, n in zip(hd.event, hd.n)], fontsize=7)
    axb.set_ylim(-0.6, len(hd) - 0.4)
    axb.set_xlim(0, 0.36)
    axb.set_xlabel("Mean loss, profiles with Rnorm > 1")
    axb.grid(axis="x")
    h = axa.get_legend_handles_labels()
    hb_, lb_ = axb.get_legend_handles_labels()
    fig.legend(h[0] + hb_, h[1] + lb_, loc="lower center", ncol=3, fontsize=7, bbox_to_anchor=(0.5, -0.1))
    title(axb, 1, "Each fitted storm held out")
    H.caption(fig, "The fitted curve tested on the lidar. (a) For each of the ten lidar or DEM pairs (bold: the three "
                   "the curve was fitted to), the observed mean loss of the profiles the storm series overtops "
                   "(Rnorm > 1; n profiles, 95% bootstrap interval) against the mean the curve predicts for the same "
                   "profiles: the fitted curve C, Goldstein and Moore's least-erosion envelope (C1 32, C2 7) and "
                   "Barrier3D's default. Pairs above the line bracket one storm by days to months; those below span "
                   "1-3 years of storms and dune regrowth, so their losses are lower bounds (the 2011 survey behind "
                   "Irene and Sandy reads ~0.75 m high and is corrected per domain: low confidence). The default "
                   "over-predicts every pair, about 3.5 to 15 times. (b) Each fitted storm left out: the curve refitted "
                   "the same way on the other two storms, then used to predict the held-out storm; Floyd and Dorian "
                   "have few overtopped profiles (wide intervals). "
                   + "; ".join(f"without {r.event}: C1 {r.c1:.1f}, C2 {r.c2:.2f}" for r in hd.itertuples()) + ".")
    H.save(fig, out("2_lidar_test.png"), bbox_inches="tight", close=True)
    return t, hd


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--only", default="1,2,3,4,5")
    which = {int(k) for k in ap.parse_args().only.split(",")}
    H.apply_style()
    u = fitted_profiles()
    p, boot, _ = F.fit_all(F.load(F.SLOPE))
    print(f"{len(u)} profiles; fit C1 {p[0]:.2f}, C2 {p[1]:.2f}")
    if 1 in which:
        fig_workflow(u, p)
    if 2 in which:
        fig_profile()
    if 3 in which:
        fig_rhigh(u)
    if 4 in which:
        fig_fit(u, p, boot)
    if 5 in which:
        t, hd = fig_test(u, p)
        print(t.round(3).to_string(index=False))
        print(hd.round(3).to_string(index=False))
    print("figures in", DOC)


if __name__ == "__main__":
    main()
