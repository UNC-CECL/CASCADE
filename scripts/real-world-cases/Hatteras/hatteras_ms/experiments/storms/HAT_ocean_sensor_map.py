"""Where the measured water levels in panel c of storm_check_summary.png were recorded.

a: the four USGS storm-sensor sites plotted there (Rodanthe and Avon piers, Buxton motel, Frisco beach).
b-e: each site close up; the motel (Lighthouse View Motel) with its sensor and the four surveyed high-water marks.
Symbols as in panel c. Only sites plotted in panel c are shown (Hannah 2026-12-17).

Coordinates are read from data_search_2026-12-08/hatteras_stn_sensors.csv and hatteras_stn_hwm.csv (USGS STN).
Writes 3-env-forcings/3-storms/storm_checks/figures/ocean_sensor_map.png. Basemap tiles (Esri World Imagery) need the
network the first time.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Version: 2026-12-17
"""
import matplotlib
matplotlib.use("Agg")
import contextily as cx
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pyproj import Transformer

import HAT_storm_lidar_runup as L

SRC = L.OBS / "data_search_2026-12-08"
MOTEL = "NCDAR12790"
# panel: (site, title, marker, fill as in panel c, half-width of the close-up in m, tile zoom)
SITES = {"b": ("NCDAR12788", "Rodanthe Pier sensor", "o", "0.62", 200, 18),
         "c": ("NCDAR00003", "Avon Pier sensor", "o", "0.62", 200, 18),
         "d": (MOTEL, "Buxton motel", "s", "white", 110, 19),
         "e": ("NCDAR12729", "Frisco sensor (beach)", "o", "0.15", 200, 18)}
TO_M = Transformer.from_crs(4326, 3857, always_xy=True).transform
DARK = [pe.withStroke(linewidth=2, foreground="black")]   # white text readable on sand
BOX = dict(fc="white", ec="0.3", lw=.5, alpha=.93, boxstyle="round,pad=0.35")


def frame(ax, lon, lat, half_w, half_h, zoom):
    """Centre the axes on a point with imagery; extents in ground metres. Returns map metres per ground metre."""
    k = 1 / np.cos(np.deg2rad(lat))
    x, y = TO_M(lon, lat)
    ax.set(xlim=(x - half_w * k, x + half_w * k), ylim=(y - half_h * k, y + half_h * k), xticks=[], yticks=[])
    ax.set_aspect("equal")
    cx.add_basemap(ax, source=cx.providers.Esri.WorldImagery, zoom=zoom, attribution=False)
    return k


def scale_bar(ax, k, length, label, right=False):
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    xs = x1 - .06 * (x1 - x0) - length * k if right else x0 + .05 * (x1 - x0)
    ys = y0 + .05 * (y1 - y0)
    ax.plot([xs, xs + length * k], [ys, ys], color="white", lw=3, solid_capstyle="butt",
            path_effects=[pe.withStroke(linewidth=5, foreground="black")])
    ax.text(xs + length * k / 2, ys + .015 * (y1 - y0), label, color="white", ha="center", va="bottom", fontsize=8,
            path_effects=DARK)


def main():
    s = pd.read_csv(SRC / "hatteras_stn_sensors.csv").drop_duplicates("site_number").set_index("site_number")
    h = pd.read_csv(SRC / "hatteras_stn_hwm.csv")
    h = h[h.site_number == MOTEL]
    assert len(h) == 4, len(h)
    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.titlesize": 9, "mathtext.fontset": "custom",
                         "mathtext.bf": "Arial:bold", "mathtext.rm": "Arial"})
    fig, axs = plt.subplot_mosaic([["a", "b", "c"], ["a", "d", "e"]], figsize=(7.5, 5.1), layout="constrained",
                                  width_ratios=[1.13, 1, 1])
    a = axs["a"]
    k = frame(a, -75.555, 35.405, 13000, 24800, 12)
    for p, (site, lab, mk, col, half, zoom) in SITES.items():
        x, y = TO_M(s.longitude[site], s.latitude[site])
        a.plot(x, y, mk, ms=8, mfc=col, mec="black" if col == "white" else "white", mew=1.2, zorder=4)
        a.annotate(p, (x, y), xytext=(-13, 0) if p != "e" else (0, 13), textcoords="offset points", ha="center",
                   va="center", fontsize=9, fontweight="bold", bbox=dict(BOX, boxstyle="round,pad=0.2"))
        ax = axs[p]
        kz = frame(ax, s.longitude[site], s.latitude[site], half, half, zoom)
        if site == MOTEL:
            ax.plot(x, y, "s", ms=13, mfc="none", mec="white", mew=3.2, zorder=4)   # open, so the marks inside show
            ax.plot(x, y, "s", ms=13, mfc="none", mec="black", mew=1.4, zorder=4)
        else:
            ax.plot(x, y, mk, ms=9, mfc=col, mec="white", mew=1.4, zorder=4)
        scale_bar(ax, kz, 50 if half < 150 else 100, "50 m" if half < 150 else "100 m")
        ax.set_title(rf"$\mathbf{{{p}}}$   {lab}", loc="left")
    scale_bar(a, k, 10000, "10 km", right=True)
    a.set_title(r"$\mathbf{a}$   Measurement sites", loc="left")

    b = axs["d"]
    b.set_title(r"$\mathbf{d}$   Buxton motel sensor and HWMs", loc="left")
    for ev, off, ha in (("2015 Joaquin", (-12, 26), "center"), ("2016 Matthew", (0, -20), "center"),
                        ("2019 Dorian", (16, -24), "left")):
        r = h[h.event_name == ev]
        x, y = TO_M(r.longitude.iloc[0], r.latitude.iloc[0])
        b.plot(x, y, "D", ms=5.5, color="black", mec="white", mew=.6, zorder=5)
        z = ", ".join(f"{v:.2f}" for v in sorted(r.elev_m))
        b.annotate(f"{ev[5:]} HWM: {z} m", (x, y), xytext=off, textcoords="offset points", ha=ha,
                   va="bottom" if off[1] > 0 else "top", fontsize=7, bbox=dict(BOX, boxstyle="round,pad=0.25"),
                   arrowprops=dict(arrowstyle="-", color="white", lw=1), zorder=6)
    b.annotate("Sensor", TO_M(s.longitude[MOTEL], s.latitude[MOTEL]), xytext=(26, 9), textcoords="offset points",
               ha="left", va="center", fontsize=7, bbox=dict(BOX, boxstyle="round,pad=0.25"),
               arrowprops=dict(arrowstyle="-", color="white", lw=1, shrinkB=7), zorder=6)
    b.text(.02, .98, "HWM: USGS high-water mark (m NAVD88)", transform=b.transAxes, ha="left", va="top", fontsize=6.5, color="white",
           path_effects=DARK)
    a.text(.02, .985, "Imagery: Esri World Imagery", transform=a.transAxes, ha="left", va="top", fontsize=6,
           color="white", path_effects=DARK)
    out = L.CHECKS_FIGS / "ocean_sensor_map.png"
    fig.savefig(out, dpi=400, facecolor="white", bbox_inches="tight", pad_inches=.05)
    print(out)


if __name__ == "__main__":
    main()
