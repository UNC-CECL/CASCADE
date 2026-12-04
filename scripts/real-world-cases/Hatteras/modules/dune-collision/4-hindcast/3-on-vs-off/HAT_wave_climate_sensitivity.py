"""
Wave-climate sensitivity on the storms at Hatteras's measured beach slope 0.085, groin off (2026-11-23).

    python scripts/real-world-cases/Hatteras/modules/dune-collision/4-hindcast/3-on-vs-off/HAT_wave_climate_sensitivity.py
    python .../HAT_wave_climate_sensitivity.py grid     # the Hs x asymmetry grid (WAVE_GRID), into ../3-grid/

Drawn as the sweep figures in sensitivity_analysis/plot_sensitivity.py are: one line per value on a warm ramp (with
a colour bar of the values), the current setting thick magenta dashed, CoastSat's 7-domain LOWESS (dark blue) and its
transects south of GIS 11; here also the old approach, the 0.06 storms at the current waves (thin black dashed).
Shoreline position change 1996-2009, the model LOWESS-smoothed as the run figures are. Runs: HAT_dune_collision.py
WAVE_SENS (no collision, road relocated + 2001 ridge, groin off in every run). The edgeBE ends (GIS 1, 90) are not
re-solved: grey bands mark GIS 1-5 and 85-90; read the fit on GIS 6-84.

Writes (D:, data/wave-climate/slope-0p085/sensitivity-groin-off/): wave_<axis>_sensitivity.png, one per wave
setting, and wave_sensitivity_panels.png, the four together; supporting/wave_sensitivity_fit.csv, each run's
mean and RMS difference from CoastSat on GIS 6-84 (reported, not used to choose). Captions in CAPTIONS.md.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
"""
import sys
from pathlib import Path

_HERE = Path(__file__).resolve()
sys.path.insert(0, str(_HERE.parent))

import numpy as np
import pandas as pd
import HAT_collision_on_off_position as P  # noqa: E402  (puts the Hatteras packages on the path)
import HAT_collision_row_mode_sweep as R  # noqa: E402

H = R.H
OUT = Path(H.PROJECT_ROOT) / "data" / "wave-climate" / "slope-0p085" / "sensitivity-groin-off"
FIT_GIS = (6, 84)
# The search is scored on GIS 9-84 (2026-11-23): with the groin off, GIS 6-8 next to it swing by up to 50 m with
# asymmetry and high-angle fraction, an artefact of the missing groin that otherwise decides the ranking
SEARCH_FIT_GIS = (9, 84)
END_BANDS = ((0.5, 5.5), (84.5, 90.5))
MAGENTA = "#C51B8A"
AXES = {"HS": ("Wave height Hs", "m", 3.0), "WAVE_PERIOD_S": ("Wave period", "s", 7.5),
        "WAVE_ASYMMETRY": ("Wave asymmetry", "", 0.6), "WAVE_ANGLE_HIGH_FRACTION": ("Wave angle high fraction", "", 0.5)}
FILE_TAG = {"HS": "hs", "WAVE_PERIOD_S": "period", "WAVE_ASYMMETRY": "asymmetry",
            "WAVE_ANGLE_HIGH_FRACTION": "high_angle"}


def change(variant):
    """The model's position change 1996-2009 per GIS domain (m), LOWESS-smoothed as the run figures."""
    from cascade_pipeline.plotting.net_change_comparison import smooth_model
    from cascade_pipeline.run_layout import resolve
    from cascade_pipeline.shoreline import compute_change_rate
    from site_layer.hatteras_site_config import HATTERAS_DOMAINS
    rd = H.run_dir(variant)
    if rd is None:
        return None
    ch = smooth_model(compute_change_rate(np.load(resolve(rd, "matrix", rd.name)), span_years=1, flip_sign=True))
    g = HATTERAS_DOMAINS.for_total(len(ch))
    return np.asarray(ch)[g.start_real_index:g.end_real_index]


def coastsat():
    from cascade_pipeline.coastsat_lowess import CoastSatDataset, build_coastsat_series
    from cascade_pipeline.plotting.net_change_comparison import LOWESS_CONFIG
    from site_layer.hat_observed_rates import net_change_dir
    from site_layer.hatteras_site_config import HATTERAS_DOMAINS
    cs = build_coastsat_series(
        [CoastSatDataset(label="CoastSat", period_start=1996, rate_col="net_change_m",
                         csv_path=str(net_change_dir(1996, 2009) / "transect_net_change_1996_2009.csv"))],
        active_period_start=1996, lowess_config=LOWESS_CONFIG, domains=HATTERAS_DOMAINS)[0]
    w = cs["windows"][0]
    x = (np.asarray(cs["transect_along_coast"]) / HATTERAS_DOMAINS.domain_spacing_m
         + HATTERAS_DOMAINS.first_gis_id)
    south = np.asarray(cs["transect_domains"]) <= LOWESS_CONFIG.skip_southern_domains
    return (np.asarray(w["gis_x"]), np.asarray(w["smoothed"]), x[south], np.asarray(cs["transect_rates"])[south],
            LOWESS_CONFIG.skip_southern_domains)


def draw(ax, axis, gis, obs, cur, old, fig=None, colorbar=True):
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    label, unit, current = AXES[axis]
    values = sorted(set(H.WAVE_SENS[axis]) | {current})
    ramp = plt.get_cmap("YlOrRd")
    cols = ramp(np.linspace(0.30, 0.92, len(values)))
    gx, gy, tx, ty, skip = obs
    for a, b in END_BANDS:
        ax.axvspan(a, b, color="0.88", lw=0, zorder=0)
    ax.axhline(0, color="#666666", lw=0.7, ls="--", zorder=1)
    ax.scatter(tx, ty, color="#6BAED6", s=6, alpha=0.6, lw=0, zorder=2)
    ax.plot(gx, gy, color="#08306B", lw=1.8, zorder=5)
    failed = []
    for v, c in zip(values, cols):
        y = cur if v == current else change(H.WAVE_SENS_RUNS[(axis, v)])
        if y is None:
            failed.append(v)
            continue
        ax.plot(gis, y, color=c, lw=1.3, zorder=6)
    ax.plot(gis, cur, color=MAGENTA, lw=2.6, ls=(0, (5, 2)), zorder=7)
    ax.plot(gis, old, color="#111111", lw=1.1, ls=(0, (3, 2)), zorder=7)
    ax.set_xlim(0.5, 90.5)
    ax.set_xlabel("Alongshore position (GIS domain, south → north)")
    ax.set_ylabel("Shoreline position change (m)")
    if colorbar:
        cmap = mpl.colors.ListedColormap(cols)
        norm = mpl.colors.BoundaryNorm(np.arange(len(values) + 1), cmap.N)
        cb = (fig or ax.figure).colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, pad=0.01,
                                         ticks=np.arange(len(values)) + 0.5)
        cb.ax.set_yticklabels([f"{v:g}" for v in values])
        cb.set_label(f"{label} ({unit})" if unit else label)
    return values, failed


def legend_handles():
    from matplotlib.lines import Line2D
    return [Line2D([], [], color="#08306B", lw=1.8, label="CoastSat net change, 7-domain LOWESS"),
            Line2D([], [], color="#6BAED6", marker="o", ls="none", ms=3, label="CoastSat transects, D1–10"),
            Line2D([], [], color=MAGENTA, lw=2.6, ls=(0, (5, 2)), label="Slope 0.085, current waves"),
            Line2D([], [], color="#111111", lw=1.1, ls=(0, (3, 2)), label="Old: slope 0.06, current waves")]


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from site_layer import hat_figure_style as S
    S.apply_style()
    (OUT / "supporting").mkdir(parents=True, exist_ok=True)
    gis = np.arange(1, 91)
    obs = coastsat()
    cur, old = change(H.WAVE_SENS_BASE[0.085]), change(H.WAVE_SENS_BASE[0.06])
    common = ("no collision module; NC-12 moved 20-80 m landward at GIS 9-14 in 1999 and a 20 m ridge raised just "
              "seaward of it at the start of 2001, no prescribed lowering; the Buxton groin off in every run; storms "
              "at Hatteras's measured beach slope 0.085 (long events trimmed to 200 h)")

    # The fit, reported (Hannah chooses from the plots)
    m = (gis >= FIT_GIS[0]) & (gis <= FIT_GIS[1])
    target = np.interp(gis, obs[0], obs[1])
    rows = []
    for name, y in (("old: slope 0.06, current waves", old), ("slope 0.085, current waves", cur)):
        rows.append(dict(setting="", value="", run=name, mean_m=np.mean(y[m] - target[m]),
                         rmse_m=np.sqrt(np.mean((y[m] - target[m]) ** 2))))
    for (axis, v), var in H.WAVE_SENS_RUNS.items():
        y = change(var)
        if y is not None:
            rows.append(dict(setting=AXES[axis][0], value=v, run=var, mean_m=np.mean(y[m] - target[m]),
                             rmse_m=np.sqrt(np.mean((y[m] - target[m]) ** 2))))
    fit = pd.DataFrame(rows).round(2)
    fit.to_csv(OUT / "supporting" / "wave_sensitivity_fit.csv", index=False)
    print(fit.drop(columns="run").to_string(index=False))

    for axis in AXES:
        fig, ax = plt.subplots(figsize=(S.FIG_W_DOUBLE * 1.35, 4.6), layout="constrained")
        values, failed = draw(ax, axis, gis, obs, cur, old)
        ax.set_title(f"{AXES[axis][0]} sensitivity, storms at slope 0.085, groin off, 1996–2009", loc="left")
        fig.legend(handles=legend_handles(), loc="outside lower center", ncol=2, frameon=False)
        out = OUT / f"wave_{FILE_TAG[axis]}_sensitivity.png"
        S.save(fig, out, close=True)
        S.record_caption(out, (
            f"Shoreline position change 1996-2009, {common}; the {AXES[axis][0].lower()} moved one value at a time "
            f"({', '.join(f'{v:g}' for v in values)}{' ' + AXES[axis][1] if AXES[axis][1] else ''}; colour bar), the "
            f"other wave settings at their current values (Hs 3.0 m, period 7.5 s, asymmetry 0.6, high-angle "
            f"fraction 0.5). Magenta dashed: the current setting; black dashed: the old approach (0.06 storms, "
            f"current waves, groin off); dark blue: CoastSat net change, 7-domain LOWESS, with its transects south "
            f"of GIS 11. Grey bands: GIS 1-5 and 85-90, next to the edgeBE end domains, which are not re-solved for "
            f"these runs; read the fit on GIS 6-84."
            + (f" Runs that failed: {', '.join(f'{v:g}' for v in failed)}." if failed else "")))
        print(f"wrote {out}")

    fig, axs = plt.subplots(4, 1, figsize=(S.FIG_W_DOUBLE * 1.35, 13), layout="constrained", sharex=True)
    for k, (ax, axis) in enumerate(zip(axs, AXES)):
        draw(ax, axis, gis, obs, cur, old, fig=fig)
        ax.set_title(f"({'abcd'[k]}) {AXES[axis][0]}", loc="left")
        if k < 3:
            ax.set_xlabel("")
    fig.suptitle("Wave-climate sensitivity, storms at slope 0.085, groin off, 1996–2009", x=0.02, ha="left")
    fig.legend(handles=legend_handles(), loc="outside lower center", ncol=2, frameon=False)
    out = OUT / "wave_sensitivity_panels.png"
    S.save(fig, out, close=True)
    S.record_caption(out, ("The four wave settings, one panel each, as in the single figures: " + common
                           + "; one setting moved at a time, the others at their current values. Magenta dashed: "
                           "current; black dashed: the old approach (0.06 storms); dark blue: CoastSat. Grey bands: "
                           "GIS 1-5 and 85-90, next to the unsolved end domains; read the fit on GIS 6-84."))
    print(f"wrote {out}")


def grid():
    """The Hs x asymmetry grid (HAT_dune_collision.py WAVE_GRID): one panel per Hs, one line per asymmetry; the fit
    on GIS 6-84 as a 3 x 3 table. Writes data/wave-climate/slope-0p085/3-grid/."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from site_layer import hat_figure_style as S
    S.apply_style()
    out_dir = OUT.parent / "3-grid"
    (out_dir / "supporting").mkdir(parents=True, exist_ok=True)
    gis = np.arange(1, 91)
    gx, gy, tx, ty, _ = coastsat()
    cur, old = change(H.WAVE_SENS_BASE[0.085]), change(H.WAVE_SENS_BASE[0.06])
    hs_vals = sorted({h for h, _ in H.WAVE_GRID})
    asym_vals = sorted({a for _, a in H.WAVE_GRID})
    cols = plt.get_cmap("YlOrRd")(np.linspace(0.30, 0.92, len(asym_vals)))
    m = (gis >= FIT_GIS[0]) & (gis <= FIT_GIS[1])
    target = np.interp(gis, gx, gy)
    rows = []
    fig, axs = plt.subplots(len(hs_vals), 1, figsize=(S.FIG_W_DOUBLE * 1.35, 3.3 * len(hs_vals)),
                            layout="constrained", sharex=True, sharey=True)
    for ax, h in zip(axs, hs_vals):
        for a, b in END_BANDS:
            ax.axvspan(a, b, color="0.88", lw=0, zorder=0)
        ax.axhline(0, color="#666666", lw=0.7, ls="--", zorder=1)
        ax.scatter(tx, ty, color="#6BAED6", s=6, alpha=0.6, lw=0, zorder=2)
        ax.plot(gx, gy, color="#08306B", lw=1.8, zorder=5)
        for a, c in zip(asym_vals, cols):
            y = change(H.WAVE_GRID[(h, a)])
            if y is None:
                continue
            ax.plot(gis, y, color=c, lw=1.5, zorder=6)
            rows.append(dict(hs=h, asymmetry=a, mean_m=np.mean(y[m] - target[m]),
                             rmse_m=np.sqrt(np.mean((y[m] - target[m]) ** 2))))
        ax.plot(gis, cur, color=MAGENTA, lw=2.4, ls=(0, (5, 2)), zorder=7)
        ax.plot(gis, old, color="#111111", lw=1.1, ls=(0, (3, 2)), zorder=7)
        ax.set_title(f"Hs {h:g} m", loc="left")
        ax.set_ylabel("Shoreline position change (m)")
        ax.set_xlim(0.5, 90.5)
    axs[-1].set_xlabel("Alongshore position (GIS domain, south → north)")
    cmap = mpl.colors.ListedColormap(cols)
    norm = mpl.colors.BoundaryNorm(np.arange(len(asym_vals) + 1), cmap.N)
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), ax=list(axs), pad=0.01, shrink=0.5,
                      ticks=np.arange(len(asym_vals)) + 0.5)
    cb.ax.set_yticklabels([f"{a:g}" for a in asym_vals])
    cb.set_label("Wave asymmetry")
    fig.suptitle("Wave height Hs x asymmetry, storms at slope 0.085, groin off, 1996–2009", x=0.02, ha="left")
    fig.legend(handles=legend_handles(), loc="outside lower center", ncol=2, frameon=False)
    out = out_dir / "wave_hs_asymmetry_grid.png"
    S.save(fig, out, close=True)
    S.record_caption(out, (
        "Shoreline position change 1996-2009, no collision module, NC-12 relocated in 1999 and the 2001 ridge, no "
        "prescribed lowering, the Buxton groin off, storms at beach slope 0.085 (trimmed to 200 h); one panel per "
        f"wave height Hs ({', '.join(f'{h:g}' for h in hs_vals)} m), one line per wave asymmetry ("
        f"{', '.join(f'{a:g}' for a in asym_vals)}; colour bar), period 7.5 s and high-angle fraction 0.5. Magenta "
        "dashed: Hs 3.0, asymmetry 0.6 (current); black dashed: the old approach (0.06 storms, current waves, groin "
        "off); dark blue: CoastSat net change, 7-domain LOWESS, with its transects south of GIS 11. Grey bands: GIS "
        "1-5 and 85-90, next to the edgeBE end domains (not re-solved); read the fit on GIS 6-84."))
    print(f"wrote {out}")
    t = pd.DataFrame(rows).round(2)
    t.to_csv(out_dir / "supporting" / "wave_hs_asymmetry_grid_fit.csv", index=False)
    old_fit = (np.mean(old[m] - target[m]), np.sqrt(np.mean((old[m] - target[m]) ** 2)))
    print(f"old approach: mean {old_fit[0]:.1f}, RMS {old_fit[1]:.1f}")
    print("RMS (m) on GIS 6-84, rows Hs, columns asymmetry:")
    print(t.pivot(index="hs", columns="asymmetry", values="rmse_m").to_string())
    print("mean (m):")
    print(t.pivot(index="hs", columns="asymmetry", values="mean_m").to_string())



def search():
    """The wave search (HAT_dune_collision.py WAVE_SEARCH): every combination scored on GIS 9-84 (RMS and mean
    difference from CoastSat), a ranked table, fit maps (Hs x asymmetry, one panel per high-angle fraction) and the
    top three against the current waves, the old approach and CoastSat. Writes data/wave-climate/slope-0p085/4-search/.
    For review: Hannah picks; the score is not the only criterion."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from site_layer import hat_figure_style as S
    S.apply_style()
    out_dir = OUT.parent / "4-search"
    (out_dir / "supporting").mkdir(parents=True, exist_ok=True)
    gis = np.arange(1, 91)
    gx, gy, tx, ty, _ = coastsat()
    m = (gis >= SEARCH_FIT_GIS[0]) & (gis <= SEARCH_FIT_GIS[1])
    target = np.interp(gis, gx, gy)
    cur, old = change(H.WAVE_SENS_BASE[0.085]), change(H.WAVE_SENS_BASE[0.06])

    def fit(y):
        e = y[m] - target[m]
        return float(np.mean(e)), float(np.sqrt(np.mean(e ** 2)))

    rows, curves = [], {}
    for (h, a, f), v in H.WAVE_SEARCH.items():
        y = change(v)
        if y is None:
            continue
        curves[(h, a, f)] = y
        mean, rmse = fit(y)
        rows.append(dict(hs=h, asymmetry=a, high_angle=f, rmse_m=rmse, mean_m=mean,
                         buxton_gis9_14_m=float(np.mean(y[8:14] - target[8:14])), run=v))
    t = pd.DataFrame(rows).sort_values("rmse_m").reset_index(drop=True)
    t.insert(0, "rank", t.index + 1)
    ref = pd.DataFrame([dict(rank="", hs=3.0, asymmetry=0.6, high_angle=0.5, rmse_m=fit(cur)[1], mean_m=fit(cur)[0],
                             buxton_gis9_14_m=float(np.mean(cur[8:14] - target[8:14])), run="current waves, 0.085"),
                        dict(rank="", hs=3.0, asymmetry=0.6, high_angle=0.5, rmse_m=fit(old)[1], mean_m=fit(old)[0],
                             buxton_gis9_14_m=float(np.mean(old[8:14] - target[8:14])), run="old approach, 0.06")])
    full = pd.concat([t, ref]).round(2)
    full.to_csv(out_dir / "wave_search_ranked.csv", index=False)
    print(full.drop(columns="run").to_string(index=False))

    # fit maps
    hs_vals = sorted(t.hs.unique())
    a_vals = sorted(t.asymmetry.unique())
    f_vals = sorted(t.high_angle.unique())
    fig, axs = plt.subplots(1, len(f_vals), figsize=(S.FIG_W_DOUBLE, 2.9), layout="constrained", sharey=True)
    axs = np.atleast_1d(axs)
    vmin, vmax = t.rmse_m.min(), t.rmse_m.max()
    best = t.iloc[0]
    im = None
    for ax, fval in zip(axs, f_vals):
        grid_ = np.full((len(hs_vals), len(a_vals)), np.nan)
        for _, rw in t[t.high_angle == fval].iterrows():
            grid_[hs_vals.index(rw.hs), a_vals.index(rw.asymmetry)] = rw.rmse_m
        im = ax.imshow(grid_, cmap="YlOrRd", vmin=vmin, vmax=vmax, origin="lower", aspect="auto")
        for i in range(len(hs_vals)):
            for j in range(len(a_vals)):
                if np.isfinite(grid_[i, j]):
                    bold = (hs_vals[i], a_vals[j], fval) == (best.hs, best.asymmetry, best.high_angle)
                    ax.text(j, i, f"{grid_[i, j]:.1f}", ha="center", va="center", fontsize=8,
                            fontweight="bold" if bold else "normal", color="#111111")
        ax.set_xticks(range(len(a_vals)), [f"{a:g}" for a in a_vals])
        ax.set_yticks(range(len(hs_vals)), [f"{h:g}" for h in hs_vals])
        ax.set_xlabel("Wave asymmetry")
        ax.set_title(f"High-angle fraction {fval:g}", fontsize=9)
    axs[0].set_ylabel("Wave height Hs (m)")
    cb = fig.colorbar(im, ax=list(axs), pad=0.02)
    cb.set_label("RMS difference from CoastSat, GIS 9–84 (m)")
    out = out_dir / "wave_search_fit_maps.png"
    S.save(fig, out, close=True)
    S.record_caption(out, (
        "RMS difference (m) between modelled and observed (CoastSat, 7-domain LOWESS) shoreline position change "
        "1996-2009 on GIS 9-84 (GIS 6-8, next to the groin that is off in these runs, left out), for every wave combination on the storms at beach slope 0.085 (groin off, no collision "
        "module, NC-12 relocated 1999 with the 2001 ridge), period 7.5 s; bold, the lowest. For reference: current "
        f"waves {fit(cur)[1]:.1f} m, old approach (slope 0.06) {fit(old)[1]:.1f} m."))
    print(f"wrote {out}")

    # top three on the island
    fig, ax = plt.subplots(figsize=(S.FIG_W_DOUBLE * 1.35, 4.4), layout="constrained")
    for a, b in END_BANDS:
        ax.axvspan(a, b, color="0.9", lw=0, zorder=0)
    ax.axhline(0, color="#999999", lw=0.6)
    ax.scatter(tx, ty, color="#9ECAE1", s=4, lw=0, zorder=2)
    ax.plot(gx, gy, color="#08306B", lw=1.6, zorder=5)
    ax.plot(gis, old, color="#111111", lw=1.0, ls=(0, (3, 2)), zorder=6)
    ax.plot(gis, cur, color=MAGENTA, lw=1.4, ls=(0, (5, 2)), zorder=6)
    top_cols = ("#D7301F", "#FC8D59", "#FDCC8A")
    handles = [Line2D([], [], color="#08306B", lw=1.6, label="Observed (CoastSat, 7-domain LOWESS)"),
               Line2D([], [], color="#111111", lw=1.0, ls=(0, (3, 2)),
                      label=f"Old approach: slope 0.06, current waves (RMS {fit(old)[1]:.1f} m)"),
               Line2D([], [], color=MAGENTA, lw=1.4, ls=(0, (5, 2)),
                      label=f"Slope 0.085, current waves (RMS {fit(cur)[1]:.1f} m)")]
    n = min(3, len(t))
    for k in range(n)[::-1]:
        rw = t.iloc[k]
        ax.plot(gis, curves[(rw.hs, rw.asymmetry, rw.high_angle)], color=top_cols[k], lw=2.2 - 0.4 * k,
                zorder=10 - k)
    for k in range(n):
        rw = t.iloc[k]
        handles.append(Line2D([], [], color=top_cols[k], lw=2.2 - 0.4 * k,
                              label=f"#{k + 1}: Hs {rw.hs:g} m, asymmetry {rw.asymmetry:g}, high-angle "
                                    f"{rw.high_angle:g} (RMS {rw.rmse_m:.1f} m)"))
    ax.set_xlim(0.5, 90.5)
    ax.set_xlabel("Alongshore position (GIS domain, south to north)")
    ax.set_ylabel("Shoreline position change, 1996–2009 (m)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.set_title("Best wave combinations on the storms at beach slope 0.085", loc="left", fontsize=11,
                 fontweight="bold")
    fig.legend(handles=handles, loc="outside lower center", ncol=2, frameon=False, fontsize=8)
    out = out_dir / "wave_search_top3_position.png"
    S.save(fig, out, close=True)
    S.record_caption(out, (
        "Shoreline position change 1996-2009: the three wave combinations with the lowest RMS difference from "
        "CoastSat on GIS 9-84 (red, darkest the best), the current waves on the same storms (magenta dashed), the old "
        "approach (slope 0.06, current waves; black dashed) and CoastSat (dark blue, transects south of GIS 11). Storms "
        "at beach slope 0.085, groin off, no collision module, NC-12 relocated 1999 with the 2001 ridge, period 7.5 s. "
        "Grey bands: GIS 1-5 and 85-90, next to the edgeBE end domains (not re-solved)."))
    print(f"wrote {out}")

if __name__ == "__main__":
    {"grid": grid, "search": search}.get(sys.argv[1] if sys.argv[1:] else "", main)()
