"""
Schematic of the three ways the 1999 Buxton road relocation was tested (testing log section 28): one idealized
Barrier3D cross-section per test, the 1998 profile dashed, the profile after the change solid, ocean on the right.
Colours as figures 2e/2f.

    python scripts/real-world-cases/Hatteras/input_prep/4-mgmt-forcings/road_relocation/dune_move_tests/HAT_dune_move_schematic.py

- (1) Road relocated, dunes left in place (`_reloc`): NC-12 moves landward by the measured displacement, nothing else
- (2) Shift as retreat (`_reloc_shift14_retreat`): after the 1999 storms N interior rows (N = displacement / 10 m)
  are removed behind the dune, so the dune, beach, shoreline and shoreface move N x 10 m landward; the back-barrier
  stays; the road stays where it was relocated to
- (3) Lowered + ridge (`_reloc_flat_ridge`): after the 1999 storms the GIS 10-12 dunes are lowered to the post-Dennis
  lidar; in 2001 a 2-cell (20 m) ridge goes up just seaward of the new road; the shoreline is not moved
Drawn for a 50 m displacement (measured 20-80 m at GIS 9-14). Heights not to scale.
Writes 2g_three_tests_schematic.png in D: dune-collision/4-hindcast/meetings/2026-11-24-laura-questions/.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-11-24
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

# --- CONFIG ------------------------------------------------------------------
OUT = Path("D:/research/UNC/ch1_hatteras/model_runs/output/modules/dune-collision/4-hindcast/meetings/"
           "2026-11-24-laura-questions/2g_three_tests_schematic.png")
TESTS = (("(1) Road relocated, dunes left in place", "#D7301F", "road",
          "NC-12 moves landward in 1999. Dunes and shoreline stay where they are."),
         ("(2) Dunes shifted, shoreline moved back with them", "#F28E2B", "shift",
          "After the 1999 storms, interior cells behind the dune are removed: dune, beach and shoreline\n"
          "move landward by the road's move. The back-barrier stays put; the island gets narrower."),
         ("(3) Old dune lowered, new ridge built in front of the road", "#1A9850", "ridge",
          "After the 1999 storms the dune is lowered to its post-Dennis height; in 2001 a 20 m ridge goes up\n"
          "in front of the new road. The shoreline is not moved; it retreats only if the model erodes it."))
SHIFT = 50.0                   # m, road displacement drawn (measured 20-80 m)
INTERIOR_Z = 1.5               # m, interior elevation
BERM_Z = 1.7                   # m, berm
DUNE_Z, DUNE_LOW_Z = 6.0, 3.2  # m, dune crest before; lowered (post-Dennis)
RIDGE_Z = 6.0                  # m, 2001 ridge
DUNE_X = 250.0                 # m from the sound shore, dune line (2 cells of 10 m)
BEACH = 30.0                   # m, berm to shoreline
ROAD_X, ROAD_W = 180.0, 20.0   # m, NC-12 before the move (left edge), width
XMIN, XMAX = -10.0, 345.0
GREY = "0.88"
ROAD_Y = 7.6                   # m, height of the road-move arrow (above the ridge)
# -----------------------------------------------------------------------------


def profile(dune_x, dune_z, ridge=None):
    """Blocky cross-section (x, z): sound, interior, optional ridge, 2 dune cells, beach to the shoreline."""
    xs, zs = [XMIN, 0, 0], [0, 0, INTERIOR_Z]
    if ridge is not None:
        rx, rz = ridge
        xs += [rx, rx, rx + 20, rx + 20]
        zs += [INTERIOR_Z, rz, rz, INTERIOR_Z]
    shore = dune_x + 20 + BEACH
    xs += [dune_x, dune_x, dune_x + 20, dune_x + 20, shore, XMAX]
    zs += [INTERIOR_Z, dune_z, dune_z, BERM_Z, 0, -0.4]
    return xs, zs, shore


def road(ax, x, solid, col="0.25"):
    ax.add_patch(Rectangle((x, INTERIOR_Z), ROAD_W, 0.45, fc=col if solid else "none", ec=col, lw=1.0,
                           ls="-" if solid else (0, (3, 2)), zorder=6))


def arrow(ax, x0, x1, y, col):
    ax.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle="-|>", mutation_scale=12, color=col, lw=1.6, zorder=7))


def main():
    fig, axes = plt.subplots(3, 1, figsize=(9, 8.2), sharex=True)
    bx, bz, shore0 = profile(DUNE_X, DUNE_Z)
    new_road = ROAD_X - SHIFT
    for ax, (title, col, kind, note) in zip(axes, TESTS):
        ax.axhspan(-1.0, 0, color="#BFD7EA", lw=0, zorder=0)
        ax.text(XMAX - 2, -0.55, "ocean", ha="right", va="center", fontsize=8, color="#2166AC")
        ax.text(XMIN + 2, -0.55, "sound", ha="left", va="center", fontsize=8, color="#2166AC")

        if kind == "road":
            x, z, shore = profile(DUNE_X, DUNE_Z)
            dunes = [(DUNE_X, DUNE_Z)]
        elif kind == "shift":
            x, z, shore = profile(DUNE_X - SHIFT, DUNE_Z)
            dunes = [(DUNE_X - SHIFT, DUNE_Z)]
        else:
            x, z, shore = profile(DUNE_X, DUNE_LOW_Z, ridge=(new_road + ROAD_W, RIDGE_Z))
            dunes = [(DUNE_X, DUNE_LOW_Z), (new_road + ROAD_W, RIDGE_Z)]

        ax.fill_between(x, -1.0, z, color=GREY, lw=0, zorder=1)
        ax.fill_between(x, z, 0, where=[v < 0 for v in z], color="#BFD7EA", lw=0, zorder=1.2)
        for dx, dz in dunes:                                      # the dune (and ridge) cells in the test colour
            ax.add_patch(Rectangle((dx, INTERIOR_Z), 20,
                                   dz - INTERIOR_Z, fc=col, ec="none", alpha=0.85, zorder=2))
        ax.plot(x, z, color="k", lw=1.2, zorder=4)
        ax.plot(bx, bz, color="0.35", lw=1.1, ls=(0, (4, 2)), zorder=5)

        road(ax, ROAD_X, solid=False)
        road(ax, new_road, solid=True)
        arrow(ax, ROAD_X + ROAD_W / 2, new_road + ROAD_W / 2, ROAD_Y, "0.25")
        ax.text((ROAD_X + new_road) / 2 + ROAD_W / 2, ROAD_Y + 0.25, "road moved 20-80 m", ha="center",
                va="bottom", fontsize=7.5, color="0.25")
        ax.text(new_road - 3, INTERIOR_Z + 0.2, "NC-12", ha="right", va="bottom", fontsize=8, color="0.25", zorder=8)

        if kind == "shift":
            arrow(ax, DUNE_X + 10, DUNE_X - SHIFT + 14, DUNE_Z + 0.7, col)
            arrow(ax, shore0, shore + 4, 0.55, col)
            ax.text(shore0 + 3, 0.95, "shoreline moved\nlandward", ha="left", va="bottom", fontsize=7.5, color=col)
            ax.text(DUNE_X - SHIFT / 2 + 12, DUNE_Z + 1.0, "dune moved landward\n(interior cells removed)",
                    ha="center", va="bottom", fontsize=7.5, color=col)
            ax.text(2, INTERIOR_Z + 0.3, "back-barrier\nstays", ha="left", va="bottom", fontsize=7.5, color="0.25")
        elif kind == "ridge":
            ax.add_patch(FancyArrowPatch((DUNE_X + 10, DUNE_Z + 0.1), (DUNE_X + 10, DUNE_LOW_Z + 0.15),
                                         arrowstyle="-|>", mutation_scale=12, color=col, lw=1.6, zorder=7))
            ax.text(DUNE_X + 24, DUNE_Z - 0.3, "lowered after\nthe 1999 storms", ha="left", va="top", fontsize=7.5,
                    color=col)
            ax.text(new_road + ROAD_W + 10, RIDGE_Z + 0.2, "new ridge, 2001", ha="center", va="bottom",
                    fontsize=7.5, color=col)
            ax.text(shore0 + 4, 0.6, "shoreline\nnot moved", ha="left", va="bottom", fontsize=7.5, color="0.25")
        else:
            ax.text(DUNE_X + 10, DUNE_Z + 0.2, "dunes unchanged", ha="center", va="bottom", fontsize=7.5, color=col)
            ax.text(shore0 + 4, 0.6, "shoreline\nnot moved", ha="left", va="bottom", fontsize=7.5, color="0.25")

        ax.set_title(title, fontsize=11.5, fontweight="bold", loc="left", color=col)
        ax.text(0.0, 1.0, note, transform=ax.transAxes, va="top", fontsize=8.5)
        ax.set_xlim(XMIN, XMAX)
        ax.set_ylim(-1.0, 10.2)
        ax.set_xticks([])
        ax.set_yticks([])
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)

    handles = [plt.Line2D([], [], color="0.35", lw=1.1, ls=(0, (4, 2)), label="Before (1998)"),
               plt.Line2D([], [], color="k", lw=1.2, label="After the change"),
               Rectangle((0, 0), 1, 1, fc="none", ec="0.25", ls=(0, (3, 2)), label="NC-12 before"),
               Rectangle((0, 0), 1, 1, fc="0.25", ec="0.25", label="NC-12 after")]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8.5)
    axes[-1].set_xlabel("sound  ←      cross-shore (one Barrier3D domain, drawn for a 50 m road move; "
                        "heights not to scale)      →  ocean", fontsize=8.5)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=200)
    print(OUT)


if __name__ == "__main__":
    main()
