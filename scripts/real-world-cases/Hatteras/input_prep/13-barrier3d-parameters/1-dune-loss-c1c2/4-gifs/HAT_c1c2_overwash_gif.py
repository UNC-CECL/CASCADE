"""
One domain through the 1996-2009 hindcast in several runs side by side with the lidar, to see the difference in
overwash: Barrier3D's default dune lowering vs the adopted Hatteras C1/C2 (--set c1c2), or the routing and ridge tests
on the new default (--set routing).

    python scripts/real-world-cases/Hatteras/input_prep/13-barrier3d-parameters/1-dune-loss-c1c2/4-gifs/HAT_c1c2_overwash_gif.py [--gis 53]
    python .../HAT_c1c2_overwash_gif.py --set routing --gis 11
    python .../HAT_c1c2_overwash_gif.py --set c1c2_three --gis 53

Hannah, 2026-12-09: "show me an island evolution gif for one domain comparing the old C1 C2 value and the new so I
can visually see the difference in overwash"; "also add a panel of the observations and make the ocean at the
bottom" (and no new-minus-old panel); then "make the GIS 11 gif for all three runs" (the routing/ridge tests);
then "make the overwash gif comparing all three C1 C2" (--set c1c2_three: default, adopted A, and the all-Rnorm
fit C from HAT_dune_loss_fit.py --all, run as 8-dune-parameters/runs/c1c2_C_gm_all); then "make the overwash gif
for the toe runs too so I can see the difference with the crest" (--set toe_crest: A and C on the toe and crest
starts, written to 8-dune-parameters/toe/figures/).
Run sets (all committee-base settings):
    c1c2     old  7-crest-start/runs/crest_manual2       fab_crest_manual2, C1 8.8, C2 4.6
             new  8-dune-parameters/runs/c1c2_A_pooled   C1 0.5, C2 -11.3 (adopted 2026-12-09 = the new default)
    routing  the new default, and 9-routing-ridge/runs/gate (routing water-level gate + MaxUpSlope sign fix),
             measured_ridge (the 2004 lidar ridge, rebuilt yearly), gate_measured_ridge (both)
Each frame (end of a model year): each run's ground and the lidar (latest survey at or before that year), drawn as
in cascade_pipeline/plotting/model_vs_lidar_evolution.py: on the lidar's cells, as distance from each profile's 1996
front-row dune pick (the model placed by its own dune migration), ocean at the bottom, elevation in m above MHW,
NC-12 in magenta. Below: overwash per year and the mean dune crest for every run, with
the lidar surveys' mean crest (2026-12-15).
Writes c1c2: 8-dune-parameters/figures/c1c2_overwash_GIS<gis>.gif; routing: 9-routing-ridge/figures/
routing_ridge_overwash_GIS<gis>.gif; each with its last frame as PNG.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-09
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

_HAT = next(p for p in Path(__file__).resolve().parents if (p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.animation import PillowWriter  # noqa: E402

from cascade_pipeline.plotting import model_vs_lidar_evolution as E  # noqa: E402
from cascade_pipeline.plotting.dune_crest_comparison import domain_crests, survey_table  # noqa: E402
from hatteras_paths import WORKSPACE  # noqa: E402
from site_layer.hat_figure_style import apply_style  # noqa: E402

R, P = E.R, E.P
STUDY = WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-08-base-committee-questions"
NEW = STUDY / "8-dune-parameters" / "runs" / "c1c2_A_pooled"
P9 = STUDY / "9-routing-ridge"
VAL = WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-10-c1c2-validation"   # 2026-12-10: default vs C
SETS = {   # name: ({key: (title, run folder, colour)}, output file)
    "c1c2": ({"old": ("Old: default C1 8.8, C2 4.6", STUDY / "7-crest-start" / "runs" / "crest_manual2", "#d73027"),
              "new": ("New: Hatteras C1 0.5, C2 -11.3", NEW, "#4575b4")},
             STUDY / "8-dune-parameters" / "figures" / "c1c2_overwash_GIS{g}.gif"),
    "c1c2_three": ({"old": ("Default: C1 8.8, C2 4.6", STUDY / "7-crest-start" / "runs" / "crest_manual2", "#d73027"),
                    "new": ("Adopted, Rnorm > 1 fit: C1 0.5, C2 -11.3", NEW, "#4575b4"),
                    "gm": ("All-Rnorm fit (G&M style): C1 23.1, C2 1.25",
                           STUDY / "8-dune-parameters" / "runs" / "c1c2_C_gm_all", "#1a9850")},
                   STUDY / "8-dune-parameters" / "figures" / "c1c2_three_overwash_GIS{g}.gif"),
    "toe_crest": ({"toeA": ("Toe + A: C1 0.5, C2 -11.3", STUDY / "8-dune-parameters" / "runs" / "c1c2_A_toe", "#fc8d59"),
                   "new": ("Crest + A: C1 0.5, C2 -11.3", NEW, "#4575b4"),
                   "toeC": ("Toe + C: C1 23.1, C2 1.25", STUDY / "8-dune-parameters" / "runs" / "c1c2_C_toe", "#762a83"),
                   "gm": ("Crest + C: C1 23.1, C2 1.25", STUDY / "8-dune-parameters" / "runs" / "c1c2_C_gm_all",
                          "#1a9850")},
                  STUDY / "8-dune-parameters" / "toe" / "figures" / "toe_vs_crest_overwash_GIS{g}.gif"),
    "default_C_2009": ({"old": ("Default: C1 8.8, C2 4.6", VAL / "runs" / "test2009_default", "#d73027"),
                        "new": ("C (new default): C1 23.1, C2 1.25", VAL / "runs" / "test2009_C_gm_all", "#4575b4")},
                       VAL / "figures" / "default_vs_C_2009_overwash_GIS{g}.gif"),
    "default_C_1996": ({"old": ("Default: C1 8.8, C2 4.6", STUDY / "7-crest-start" / "runs" / "crest_manual2", "#d73027"),
                        "new": ("C (new default): C1 23.1, C2 1.25", VAL / "runs" / "base_C", "#4575b4")},
                       VAL / "figures" / "default_vs_C_1996_overwash_GIS{g}.gif"),
    # 2026-12-11 (Hannah: "I dont see a difference can you show me a gif comparison"): old C vs C refitted on
    # climb-rule lidar crests, both on growth 0.03-0.05
    "climb_1996": ({"old": ("Old C: C1 23.1, C2 1.25", VAL.parent / "2026-12-10-growth-on-C" / "runs" / "r0.03-0.05",
                            "#d73027"),
                    "new": ("New C (climb crests): C1 25.1, C2 3.97",
                            VAL.parent / "2026-12-11-crest-band-sensitivity" / "runs" / "base_climb", "#4575b4")},
                   VAL.parent / "2026-12-11-crest-band-sensitivity" / "figures" / "old_C_vs_climb_1996_overwash_GIS{g}.gif"),
    # 2026-12-11 (Hannah: "make a gif of one domain showing the difference between the old default C1/C2 variable,
    # the new tailored one, and with the lidar"): Barrier3D default vs the climb-rule fit, same base settings
    "default_climb_1996": ({"old": ("Barrier3D default: C1 8.8, C2 4.6",
                                    VAL.parent / "2026-12-11-crest-band-sensitivity" / "runs" / "default_c1c2", "#d73027"),
                            "new": ("Hatteras fit: C1 25.1, C2 3.97",
                                    VAL.parent / "2026-12-11-crest-band-sensitivity" / "runs" / "base_climb", "#4575b4")},
                           VAL.parent / "2026-12-11-crest-band-sensitivity" / "figures"
                           / "default_vs_climb_1996_overwash_GIS{g}.gif"),
    "routing": ({"default": ("New default", NEW, "#4575b4"),
                 "gate": ("+ routing gate", P9 / "runs" / "gate", "#fc8d59"),
                 "ridge": ("+ measured ridge", P9 / "runs" / "measured_ridge", "#1a9850"),
                 "both": ("+ gate + measured ridge", P9 / "runs" / "gate_measured_ridge", "#762a83")},
                P9 / "figures" / "routing_ridge_overwash_GIS{g}.gif"),
}
ROWS = (-5, 45)             # cells from the 1996 dune pick (ocean -, sound +), widened to fit NC-12
FPS, HOLD_LAST = 0.8, 3
# -----------------------------------------------------------------------------


def run_dir(folder):
    return sorted(Path(folder).rglob("*_run_metadata.json"))[0].parent


class Domain:
    """One run's model ground for one domain, on the lidar's cells (model_vs_lidar_evolution.area_gif, one GIS)."""

    def __init__(self, data, g, r_lo, n_rows):
        self.data, self.g, self.r_lo, self.n_rows = data, g, r_lo, n_rows
        self.d1, self.d2 = data.rows_of(g, 1), data.rows_of(g, 2)
        self.first = data.rows_of(g, 1, "interior_first_source_row")
        self.b = data.cascade.barrier3d[data.dom.gis_to_pad(g)]

    def canvas(self, per_profile):
        out = np.full((self.n_rows, 50), np.nan)
        for j, (rows, z) in per_profile.items():
            i = rows - self.d1[j] - self.r_lo
            ok = (i >= 0) & (i < self.n_rows)
            out[i[ok], j] = z[ok]
        return out

    def model(self, t):
        t_ev, n = self.data.dune_moves.get(self.g, (None, 0))
        m = n if t_ev is not None and t >= t_ev else 0
        return self.canvas(R.model_on_raw(self.b, t, self.first + m, self.d1 + m, self.d2 + m))

    def lidar(self, key):
        a = self.data.arrays[f"{key}_{self.g}"]
        return self.canvas({j: (np.arange(a.shape[1]), a[j]) for j in self.d1.index})

    def crest(self, t):
        """Mean over the 50 profiles of the dune crest, m above MHW (dune_crest_comparison.domain_crests)."""
        return float(domain_crests(self.b)[t].mean())


def lidar_crest(data, g, b):
    """Each survey's mean dune crest on the domain's surveyed cells, m above MHW, at the model state it is compared
    with (dune_crest_comparison's survey crests and matching): (state index, crest)."""
    mhw = float(b._MHW) * 10
    t = survey_table(int(data.meta["period"]["start_year"]), float(b.BermEl) * 10 + mhw)
    t = t[t.gis == g].groupby("survey").agg(state=("state_year", "first"), crest=("crest", "mean"))
    return t.state.to_numpy() - data.first_model_year, t.crest.to_numpy() - mhw


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gis", type=int, default=53)
    ap.add_argument("--set", choices=SETS, default="c1c2")
    args = ap.parse_args()
    g = args.gis
    runs, out_pattern = SETS[args.set]
    keys = list(runs)
    ref = {"c1c2": "new", "c1c2_three": "new", "toe_crest": "new", "default_C_2009": "new", "default_C_1996": "new",
           "climb_1996": "new", "default_climb_1996": "new"}.get(args.set, keys[0])
    data = {k: E.RunData(run_dir(v[1])) for k, v in runs.items()}
    lines = {v: R.road_line(g, v) for v in (1978, 2008)}
    d1 = data[ref].rows_of(g, 1)
    far = max((c[0] - d1[j] for v in (1978, 2008) for j, c in lines[v].crossings.items()
               if len(c) == 1 and j in d1.index), default=0)
    r_lo, r_hi = ROWS[0], max(ROWS[1], int(far) + 6)
    n_rows = r_hi - r_lo
    dom = {k: Domain(data[k], g, r_lo, n_rows) for k in keys}
    nt = min(len(dom[k].b.QowTS) for k in keys)
    years = [data[ref].first_model_year - 1 + t for t in range(nt)]
    states = data[ref].states
    surveys = [s for s in states if f"{s}_{g}" in data[ref].arrays]
    ow = {k: np.array([float(dom[k].b.QowTS[t]) for t in range(nt)]) for k in keys}
    crest = {k: np.array([dom[k].crest(t) for t in range(nt)]) for k in keys}
    # shoreline erosion in whole cells: Barrier3D drops the front dune row and the row behind becomes the dune line
    shift = {k: np.array([-int(dom[k].b.ShorelineChangeTS[t]) for t in range(nt)]) for k in keys}

    def survey_for(t):
        done = [sv for sv in surveys if states[sv][0] <= t]
        return max(done, key=lambda sv: states[sv][0]) if done and t > 0 else None

    apply_style()
    plt.rcParams.update({"font.family": "Arial"})
    cmap = plt.get_cmap("terrain").copy()
    cmap.set_bad("0.85")
    n = len(keys) + 1                                # the runs, then the lidar
    fig = plt.figure(figsize=(4.6 * n + .6, 9.6))
    gs = fig.add_gridspec(2, n, height_ratios=[2.4, 1], left=.06, right=.91, top=.87, bottom=.12, hspace=.34,
                          wspace=.12)
    axes = [fig.add_subplot(gs[0, i]) for i in range(n)]
    ax_ow, ax_cr = fig.add_subplot(gs[1, :n - 1]), fig.add_subplot(gs[1, n - 1])
    ext = (0, 500, r_lo * 10, r_hi * 10)
    ims = [ax.imshow(np.full((n_rows, 50), np.nan), cmap=cmap, vmin=P.VMIN, vmax=P.VMAX, origin="lower",
                     aspect="auto", interpolation="nearest", extent=ext) for ax in axes]
    heads = [ax.set_title("", loc="left", fontsize=10.5, fontweight="bold") for ax in axes]
    for ax, c in zip(axes, [runs[k][2] for k in keys] + ["0.15"]):
        ax.title.set_color(c)
        ax.axhline(5, color=R.C_PICK, lw=.9, ls=(0, (1, 1.5)), zorder=4)
        ax.set_xlabel("alongshore (m)")
        ax.set_xlim(0, 500)
        ax.set_ylim(ext[2], ext[3])
    for ax in axes[1:]:
        ax.set_yticklabels([])
    axes[0].set_ylabel("Distance from the 1996 dune pick (m)\nocean ↓   sound ↑")
    cax = fig.add_axes([.92, .43, .01, .44])
    fig.colorbar(ims[0], cax=cax, label="Elevation (m above MHW)\ngrey: no data / outside the model grid")

    yrs = np.array(years)
    w = .8 / len(keys)
    for i, k in enumerate(keys):
        name = runs[k][0].split(":")[0]
        ax_ow.bar(yrs + (i - (len(keys) - 1) / 2) * w, ow[k], width=w, color=runs[k][2],
                  label=f"{name} (total {ow[k][1:].sum():.0f} m³/m, {(ow[k][1:] > 1).sum()} years)")
        ax_cr.plot(yrs, crest[k], color=runs[k][2], lw=2, marker="o", ms=4, label=name)
        s = shift[k] > 0
        ax_cr.scatter(yrs[s], crest[k][s], marker="v", s=110, color=runs[k][2], edgecolor="black", lw=1.1, zorder=5)
    sv_t, sv_crest = lidar_crest(data[ref], g, dom[ref].b)
    ok = (sv_t >= 0) & (sv_t < nt)
    ax_cr.scatter(np.asarray(years)[sv_t[ok]], sv_crest[ok], marker="D", s=34, color="black", edgecolor="white", lw=.8,
                  zorder=6, label="Lidar surveys")
    if any((shift[k] > 0).any() for k in keys):
        ax_cr.scatter([], [], marker="v", s=80, color="white", edgecolor="black",
                      label="dune line moved landward\n(shoreline lost a cell)")
    ax_ow.set_ylabel("Model overwash (m³/m)")
    ax_ow.set_title(f"D{g}: overwash per year", loc="left", fontsize=10.5, fontweight="bold")
    ax_ow.legend(frameon=False, fontsize=9, loc="upper left")
    ax_cr.set_ylabel("Mean dune crest (m above MHW)")
    ax_cr.set_title("Dune crest, model and lidar", loc="left", fontsize=10.5, fontweight="bold")
    ax_cr.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0, -0.16), borderaxespad=0, ncol=2)
    for ax in (ax_ow, ax_cr):
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xticks(yrs[::2])
    marks = [ax.axvline(yrs[0], color="0.3", lw=1.2, ls=":") for ax in (ax_ow, ax_cr)]
    head = fig.text(.06, .945, "", fontsize=14, fontweight="bold")
    sub = fig.text(.06, .912, "", fontsize=10, color="0.3")
    road = {ax: [] for ax in axes}
    notes = [ax.annotate("", xy=(0.5, 0.11), xycoords="axes fraction", xytext=(0.5, 0.36), textcoords="axes fraction",
                         ha="center", fontsize=9, fontweight="bold", color="#b2182b", zorder=8,
                         bbox=dict(boxstyle="round,pad=.35", fc="white", ec="#b2182b", lw=1.2),
                         arrowprops=dict(arrowstyle="-|>", color="#b2182b", lw=1.6)) for ax in axes[:-1]]
    for nb in notes:
        nb.set_visible(False)
    what = {"c1c2": "dune lowering, Barrier3D default vs Hatteras fit, and the lidar",
            "default_C_1996": "dune lowering, Barrier3D default vs rule C (new default), and the lidar",
            "default_C_2009": "dune lowering, Barrier3D default vs rule C (new default), and the lidar",
            "c1c2_three": "dune lowering, three C1/C2 settings, and the lidar",
            "toe_crest": "toe vs crest start dunes, fitted C1/C2 A and C, and the lidar",
            "routing": "overwash routing and the NCDOT ridge, on the new default, and the lidar",
            "climb_1996": "dune lowering, old C vs C refitted on climb-rule crests, and the lidar",
            "default_climb_1996": "dune lowering, Barrier3D default vs Hatteras fit (climb crests), and the lidar"}[args.set]

    def draw(t):
        y = years[t]
        sv = survey_for(t)
        for im, k in zip(ims, keys):
            im.set_data(dom[k].model(t))
        ims[-1].set_data(dom[ref].lidar("start" if sv is None else sv))
        for ax in axes:                           # NC-12, the road line of that year (the survey's for the lidar)
            for a in road[ax]:
                a.remove()
            road[ax] = []
            yr = (1996 if sv is None else sv) if ax is axes[-1] else y
            for v, cur in R.roads_for(g, yr):
                for seg in lines[v].segments:
                    ok = np.isin(seg[:, 0].astype(int), d1.index)
                    if ok.any():
                        sg = seg[ok]
                        road[ax] += ax.plot((sg[:, 0] + .5) * 10, (sg[:, 1] - d1[sg[:, 0].astype(int)].values + .5)
                                            * 10, **R.road_kw(cur, 1.4))
        for h, k in zip(heads, keys):
            h.set_text(runs[k][0])
        for nb, k in zip(notes, keys):              # the dune line stepping landward, this frame and the next
            ts = [u for u in (t, t - 1) if u > 0 and shift[k][u] > 0]
            nb.set_visible(bool(ts))
            if ts:
                u = ts[0]
                d = crest[k][u] - crest[k][u - 1]
                nb.set_text(f"{y if u == t else years[u]}: shoreline lost {shift[k][u]} cell"
                            f"{'s' if shift[k][u] > 1 else ''},\nfront dune row dropped; the row behind\n"
                            f"is now the dune: crest {crest[k][u - 1]:.1f} → {crest[k][u]:.1f} m "
                            f"({'up' if d > 0 else 'down'} {abs(d):.1f})")
        heads[-1].set_text("Lidar, 1996 start" if sv is None else
                           f"Lidar, {E._months(states[sv][1])} {sv}" + ("" if states[sv][0] == t else " (latest)"))
        for m in marks:
            m.set_xdata([y, y])
        head.set_text(f"D{g}, " + ("1996, the start" if t == 0 else f"end of {y}") + f": {what}")
        if t == 0:
            sub.set_text("")
        else:
            cat = data[ref].cat
            yr = cat[cat.calendar_year == y]
            txt = (f"{len(yr)} storms in {y}; largest {R.storm_name(yr.loc[yr.rhigh_m.idxmax()])}, peak runup "
                   f"{yr.rhigh_m.max():.1f} m above MHW" if len(yr) else f"No storms in {y}")
            sub.set_text(txt + "  ·  overwash this year: "
                         + ", ".join(f"{runs[k][0].split(':')[0]} {ow[k][t]:.0f}" for k in keys) + " m³/m")

    out = Path(str(out_pattern).format(g=g))
    out.parent.mkdir(parents=True, exist_ok=True)
    writer = PillowWriter(fps=FPS)
    with writer.saving(fig, str(out), dpi=85 if n <= 3 else 75):
        for t in range(nt):
            draw(t)
            hold = 3 if any(shift[k][t] > 0 for k in keys) else 1   # linger on the dune-line step
            for _ in range(HOLD_LAST if t == nt - 1 else hold):
                writer.grab_frame()
    fig.savefig(out.with_suffix(".png"), dpi=110, facecolor="white")
    step = [t for t in range(1, nt) if any(shift[k][t] > 0 for k in keys)]
    if step:                                        # the first dune-line step as its own still
        draw(step[0])
        fig.savefig(out.with_name(out.stem + f"_dune_step_{years[step[0]]}.png"), dpi=110, facecolor="white")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
