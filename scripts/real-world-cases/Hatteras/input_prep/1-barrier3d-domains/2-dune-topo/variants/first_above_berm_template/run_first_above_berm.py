"""
Settings, the road, the two-row export and the base figure for the first-above-berm dune editor.

Not one of the steps (README.md, Order): 2_interactive_first_above_berm.py imports it.
The settings come from 1_site_config.py.

Two dune rows per profile: D1 (the first cell above the berm, or a hand pick) and D2, the next cell landward.
two_real_rows() turns a pick into what CASCADE loads, the two dune heights and the interior behind D2, and
checks that every exported interior cell is the elevation file's own value. road_records() says where the
road sits in that interior. plot_domain() draws the editor's map, profiles and model grid.

Original editor and method: Roya.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-02
"""
import csv
import hashlib
import importlib
from pathlib import Path
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import pyplot as plt  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.transforms import ScaledTranslation  # noqa: E402
import matplotlib.patheffects as path_effects  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
cfg = importlib.import_module("1_site_config")  # the file name starts with its step number

SITE = cfg.SITE
N_DOMAINS = cfg.N_DOMAINS
YEAR = int(cfg.DATA_YEAR)
SOURCE = Path(cfg.ELEVATION_DIR)
AERIAL_DIR = Path(cfg.AERIAL_DIR)
ROAD = Path(cfg.ROAD_FILE)
if not ROAD.is_file():  # no road: an empty mask file, so the editor draws none
    ROAD = SOURCE.parent / "road" / "no_road.npz"
    if not ROAD.is_file():
        ROAD.parent.mkdir(parents=True, exist_ok=True)
        np.savez(ROAD)
MHW_M = cfg.MHW_M                  # m NAVD88
BERM_ELEV_NAVD_M = cfg.BERM_ELEV_NAVD_M
WATER_M = cfg.WATER_M              # m above MHW
SHORELINE_M = 0.5                  # m above MHW: the shoreline contour drawn on the map and profiles
CROSS_SHORE_CELLS = cfg.CROSS_SHORE_CELLS
ALONG_COLS = cfg.ALONG_COLS
CELL_SIZE_M = cfg.CELL_SIZE_M


class InvalidDunePair(ValueError):
    """The picked D1 has no real D2 behind it."""


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_csv(path, records):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


# --- the road ---------------------------------------------------------------------------------------------------

class RoadLine:
    """The road's crossings of each profile (rows, in elevation-array cells)."""

    def __init__(self, crossings, n_cols):
        self.crossings = {c: list(v) for c, v in crossings.items() if v}
        self.n_cols = n_cols
        self.segments = self._segments()

    def _segments(self):  # neighbouring profiles with one crossing each join into a line
        segments, run = [], []
        for col in range(self.n_cols):
            rows = self.crossings.get(col, [])
            if len(rows) == 1:
                run.append((col, rows[0]))
                continue
            if run:
                segments.append(np.array(run, dtype=float))
                run = []
            segments.extend(np.array([[col, r]], dtype=float) for r in rows)
        if run:
            segments.append(np.array(run, dtype=float))
        return segments

    def intersections(self, col):
        return list(self.crossings.get(int(col), []))

    def in_interior(self, starts):  # the same line in the exported interior's rows
        starts = np.asarray(starts, dtype=float).ravel()
        return RoadLine({c: [r - starts[c] for r in rows] for c, rows in self.crossings.items() if c < len(starts)},
                        self.n_cols)


def load_road_line(path, number, shape):
    """Domain `number`'s road from the mask file: the centre of each run of road cells along a profile."""
    with np.load(Path(path)) as masks:
        key = f"domain_{int(number)}"
        if key not in masks.files:
            return RoadLine({}, int(shape[1]))
        mask = masks[key].astype(bool)
    if mask.shape != tuple(shape):
        raise ValueError(f"road mask for domain {number} is {mask.shape}, elevation is {tuple(shape)}")
    crossings = {}
    for col in range(mask.shape[1]):
        rows = np.flatnonzero(mask[:, col])
        if rows.size:
            breaks = np.flatnonzero(np.diff(rows) > 1) + 1
            crossings[col] = [float(run.mean()) for run in np.split(rows, breaks)]
    return RoadLine(crossings, mask.shape[1])


def road_records(result, road, source):
    """One record per road crossing: where it sits in the exported interior and whether its elevation is kept."""
    records = []
    for col, start in enumerate(result["starts"]):
        for crossing in road.intersections(col):
            cell = int(np.floor(crossing + 0.5))
            output_row = cell - start
            retained = 0 <= output_row < len(result["topo"])
            identical = bool(retained and result["topo"][output_row, col] == source[cell, col])
            records.append(dict(
                alongshore_profile=col, road_source_row=float(crossing),
                road_source_cell=cell, interior_first_source_row=int(start),
                road_output_cell=int(output_row),
                road_to_interior_boundary_m=float((crossing - start + 0.5) * CELL_SIZE_M),
                road_cell_retained=bool(retained), road_elevation_unchanged=identical,
            ))
    return records


# --- the export -------------------------------------------------------------------------------------------------

def two_real_rows(original, source, constant, *, allow_missing=False, berm_elevation=BERM_ELEV_NAVD_M):
    """The picked D1 and the next cell landward as the two dune rows, and the interior behind them.

    `original` is masked_original()'s one-row result. Heights are above the berm, 0.1 m where lower;
    every interior cell is checked against the source array."""
    topo, first_heights, first_rows, original_starts = original
    retained = np.flatnonzero(np.any(source != WATER_M, axis=1))
    offset, last = int(retained[0]), int(retained[-1])
    first_rows = np.asarray(first_rows, dtype=float)
    if first_rows.shape != (ALONG_COLS,) or (not allow_missing and not np.isfinite(first_rows).all()):
        raise ValueError("Every profile must have a real selected dune cell")
    valid_first = np.isfinite(first_rows)
    if not valid_first.any() or (not constant and not valid_first.all()):
        raise ValueError("No valid shared interior can be inferred for the missing dune selections")
    rows = first_rows[:, None] + offset + np.arange(2)
    if valid_first.all():
        rows = rows.astype(int)
    selected = np.full((ALONG_COLS, 2), WATER_M)
    selected[valid_first] = source[rows[valid_first].astype(int), np.flatnonzero(valid_first)[:, None]]
    missing = selected <= WATER_M
    if np.any(missing) and not allow_missing:
        raise InvalidDunePair("A selected second dune cell is sentinel water")
    heights = selected - (berm_elevation - MHW_M)
    heights = np.where(heights < 0, 0.1, heights)
    heights[missing] = WATER_M
    np.testing.assert_allclose(heights[:, 0], first_heights, rtol=0, atol=1e-12)
    original_starts = np.asarray(original_starts).ravel().astype(int) + offset
    for col, start in enumerate(original_starts):  # the one-row interior starts at the recorded cells
        end = last + 1 if constant else last
        values = source[start:end, col]
        copied = min(len(values), len(topo))
        np.testing.assert_array_equal(topo[:copied, col], values[:copied])
        assert np.all(values[copied:] == WATER_M)
        assert np.all(topo[copied:, col] == WATER_M)
    result_topo = topo[1:].copy()  # its first cell is now D2
    starts = original_starts + 1
    keep = np.flatnonzero(np.any(result_topo != WATER_M, axis=1))
    if not keep.size:
        raise ValueError("No interior remains after the two real dune rows")
    result_topo = result_topo[keep[0]:keep[-1] + 1]
    starts += int(keep[0])
    assert np.all(starts[valid_first, None] > rows[valid_first])
    for col, start in enumerate(starts):
        end = last + 1 if constant else last
        values = source[start:end, col]
        copied = min(len(values), len(result_topo))
        np.testing.assert_array_equal(result_topo[:copied, col], values[:copied])
        assert np.all(values[copied:] == WATER_M)
        assert np.all(result_topo[copied:, col] == WATER_M)
    return dict(topo=result_topo, dunes=heights, rows=rows, starts=starts)


# --- drawing ----------------------------------------------------------------------------------------------------

def map_colors(limits):
    """One elevation colour scale (m MHW) for every domain and panel."""
    cmap = plt.get_cmap("terrain").copy()
    cmap.set_under(cmap(0.0))
    return cmap, Normalize(vmin=limits[0], vmax=limits[1], clip=True)


def land_limits(source):
    rows = np.flatnonzero(np.any(source > 0, axis=1))
    if not rows.size:
        rows = np.flatnonzero(np.any(source > WATER_M, axis=1))
    return float(rows[0]) - 0.5, float(rows[-1]) + 0.5


def draw_source(ax, source, result, road, cmap, norm, *, zoom=False, show_interior_start=False):
    ax.imshow(source, origin="upper", aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")
    for segment in road.segments:
        ax.plot(segment[:, 0], segment[:, 1], color="black", lw=1.5, zorder=5)
    if show_interior_start:
        ax.plot(np.arange(ALONG_COLS), result["starts"] - 0.5, color="#ab00bd", ls="--", lw=1.6, zorder=7,
                path_effects=[path_effects.Stroke(linewidth=3.5, foreground="white"), path_effects.Normal()])
    low, high = land_limits(source)
    if zoom:
        low = max(-0.5, float(np.nanmin(result["rows"])) - 4.5)
        high = min(len(source) - 0.5, float(max(np.nanmax(result["rows"]), result["starts"].max())) + 6.5)
        contour = ax.contour(source, levels=[SHORELINE_M], colors=["#ffb000"], linewidths=1.7, zorder=6)
        contour.set_path_effects([path_effects.Stroke(linewidth=3.2, foreground="#222222"), path_effects.Normal()])
        ax.scatter(np.arange(ALONG_COLS), result["rows"][:, 0], color="red", marker="*", s=70,
                   edgecolors="white", linewidths=0.35, zorder=8)
        ax.scatter(np.arange(ALONG_COLS), result["rows"][:, 1], facecolors="none",
                   edgecolors="red", s=28, linewidths=0.9, zorder=8)
    ax.set(xlim=(-0.5, ALONG_COLS - 0.5), ylim=(high, low),
           xlabel="Alongshore cell (10 m)", ylabel="Cross-shore cell (ocean at top)")


def draw_cascade(ax, result, road, cmap, norm, *, berm_elevation=BERM_ELEV_NAVD_M, show_interior_start=False):
    dune_elevations = np.where(result["dunes"].T > WATER_M, result["dunes"].T + berm_elevation - MHW_M, np.nan)
    image = ax.imshow(np.vstack([dune_elevations, result["topo"]]), origin="upper", aspect="auto",
                      cmap=cmap, norm=norm, interpolation="nearest")
    for segment in road.in_interior(result["starts"]).segments:
        ax.plot(segment[:, 0], segment[:, 1] + 2, color="black", lw=1.5)
    if show_interior_start:
        ax.axhline(1.5, color="#ab00bd", ls="--", lw=1.6)
    ax.set(title="CASCADE: two dune rows + interior", xlabel="Alongshore cell (10 m)",
           ylabel="CASCADE cross-shore cell (ocean at top)", xlim=(-0.5, ALONG_COLS - 0.5))
    return image


def plot_domain(number, source, result, road, constant, *, figure, color_limits, profile_columns,
                manual_picks=None, berm_elevation=BERM_ELEV_NAVD_M, show_interior_start=False,
                show_chosen_interior_start=False):
    """The editor's base figure: the dune map, three profiles and the CASCADE grid (the editor redraws the
    profiles and adds its own panels)."""
    fig = figure
    fig.clear()
    grid = fig.add_gridspec(3, 4, width_ratios=[1.9, 1.35, 1.0, 0.045])
    zoom_ax = fig.add_subplot(grid[:, 0])
    profile_axes = [fig.add_subplot(grid[i, 1]) for i in range(3)]
    cascade_ax = fig.add_subplot(grid[:, 2])
    color_ax = fig.add_subplot(grid[:, 3])
    cmap, norm = map_colors(color_limits)
    draw_source(zoom_ax, source, result, road, cmap, norm, zoom=True,
                show_interior_start=show_interior_start or show_chosen_interior_start)
    zoom_ax.set_aspect("equal")  # square 10 m cells
    zoom_ax.set_title("Chosen dune cells")
    if manual_picks:
        columns = np.array(sorted(manual_picks))
        zoom_ax.scatter(columns, [manual_picks[int(c)] for c in columns], marker="*", s=110, color="red",
                        edgecolors="black", linewidths=.7, zorder=12)
    image = draw_cascade(cascade_ax, result, road, cmap, norm, berm_elevation=berm_elevation,
                         show_interior_start=show_interior_start)
    fig.colorbar(image, cax=color_ax, label="Elevation (m above MHW; shared scale)")
    full_low, full_high = land_limits(source)
    for ax, col, color in zip(profile_axes, profile_columns, ["#e57a00", "#006db5", "#269543"]):
        values = source[:, col]
        start = int(result["starts"][col])
        selected = result["rows"][col]
        crossings = np.flatnonzero(values > berm_elevation - MHW_M)
        beach = int(crossings[0]) if crossings.size else 0
        ax.plot(np.arange(len(values)), np.where(values > WATER_M, values, np.nan), color="#444444", lw=1.2,
                label="Original profile")
        exported = np.r_[np.where(result["dunes"][col] > WATER_M, result["dunes"][col] + berm_elevation - MHW_M,
                                  np.nan), result["topo"][:, col]]
        ax.plot(start - 2 + np.arange(len(exported)), np.where(exported > WATER_M + 1e-10, exported, np.nan),
                color=color, ls="--", lw=1.5, label="Saved CASCADE profile")
        if np.isfinite(selected[0]):
            ax.scatter(selected[0], values[int(selected[0])], color="red", marker="*", s=90,
                       edgecolors="white", linewidths=0.5, zorder=8)
        if np.isfinite(selected[1]):
            ax.scatter(selected[1], values[int(selected[1])], facecolors="none", edgecolors="red",
                       s=48, linewidths=1.3, zorder=8)
        if manual_picks and col in manual_picks:
            ax.scatter(manual_picks[col], values[manual_picks[col]], marker="*", s=110, color="red",
                       edgecolors="black", linewidths=.7, zorder=12)
        if show_interior_start:
            ax.axvline(start - 0.5, color="#ab00bd", ls="--", lw=1.3, label="Interior starts")
        for crossing in road.intersections(col):
            ax.axvline(crossing, color="black", ls=":", lw=1.2)
        ax.axhline(berm_elevation - MHW_M, color="#666666", ls="-.", lw=1.3,
                   label=f"Berm {berm_elevation - MHW_M:g} m MHW ({berm_elevation:g} m NAVD88)")
        ax.axhline(SHORELINE_M, color="#888888", ls=":", lw=0.8)
        ax.set(xlim=(max(-0.5, min(full_low, beach - 2)), min(len(source) - 0.5, full_high + 2)),
               ylabel="Elevation (m MHW)", title=f"Alongshore profile {col}")
        ax.grid(alpha=0.18)
        ax.legend(fontsize=7.5, loc="upper right")
        d1 = str(int(selected[0])) if np.isfinite(selected[0]) else "missing"
        d2 = str(int(selected[1])) if np.isfinite(selected[1]) else "missing"
        ax.annotate(f"D1 {d1} | D2 {d2} | interior {start}", xy=(0.01, 0.97), xycoords="axes fraction",
                    va="top", fontsize=8)
        zoom_ax.axvline(col, color=color, ls=":", lw=1.2, alpha=0.9)
        cascade_ax.axvline(col, color=color, ls=":", lw=1.2, alpha=0.9)
    profile_axes[-1].set_xlabel("Original cross-shore cell → landward (10 m per cell)")
    legend = [
        Line2D([], [], marker="*", color="red", ls="none", markersize=7, label="D1: chosen source cell"),
        Line2D([], [], marker="o", markeredgecolor="red", markerfacecolor="none", ls="none",
               markersize=5, label="D2: next real source cell"),
        Line2D([], [], color="#ffb000", lw=1.7, label=f"{SHORELINE_M:g} m above MHW contour"),
        Line2D([], [], color="black", lw=1.5, label="Supplied road"),
    ]
    if show_interior_start or show_chosen_interior_start:
        legend.append(Line2D([], [], color="#ab00bd", ls="--", lw=1.6, label="Interior starts"))
    if manual_picks:
        legend.append(Line2D([], [], marker="*", color="red", markeredgecolor="black", ls="none", markersize=9,
                             label="Manual D1 pick (overrides automatic selection)"))
    zoom_ax.legend(handles=legend, fontsize=7.5, loc="upper left", bbox_to_anchor=(0, 0),
                   bbox_transform=zoom_ax.transAxes + ScaledTranslation(0, -40 / 72, fig.dpi_scale_trans),
                   ncol=2, borderaxespad=0, framealpha=0.96)
    fig.suptitle(f"{SITE} domain {number} | chosen dunes, profiles, and CASCADE\n"
                 f"First cell above berm {berm_elevation:g} m NAVD88 | use_const_interior={constant}", fontsize=15)
    fig.supxlabel("Profile overlay: CASCADE interior starts at its recorded cell; the two exported dunes occupy "
                  "the preceding cells. D1 star: first cell above berm; D2 circle: next landward cell; manual picks "
                  "override D1.", fontsize=9)
    return fig


def plot_domain_comparison(number, source, result, road, constant, *, color_limits,
                           berm_elevation=BERM_ELEV_NAVD_M):
    """The whole elevation domain beside the CASCADE grid it becomes (the editor's comparison button)."""
    fig = plt.figure(figsize=(12, 9), layout="constrained")
    grid = fig.add_gridspec(1, 3, width_ratios=[1, 1, 0.045])
    original_ax, cascade_ax, color_ax = [fig.add_subplot(grid[0, i]) for i in range(3)]
    cmap, norm = map_colors(color_limits)
    draw_source(original_ax, source, result, road, cmap, norm)
    original_ax.set_title("Original domain · water margins cropped")
    image = draw_cascade(cascade_ax, result, road, cmap, norm, berm_elevation=berm_elevation)
    original_ax.set_aspect("equal")
    cascade_ax.set_aspect("equal")
    fig.colorbar(image, cax=color_ax, label="Elevation (m above MHW; shared scale)")
    fig.suptitle(f"{SITE} domain {number} | original vs CASCADE\n"
                 f"First cell above berm {berm_elevation:g} m NAVD88 | use_const_interior={constant}"
                 + (" | INCOMPLETE PREVIEW" if np.any(result["dunes"] <= WATER_M) else ""), fontsize=14)
    fig.supxlabel("Black: supplied road | terrain colours share the same elevation scale", fontsize=9)
    return fig
