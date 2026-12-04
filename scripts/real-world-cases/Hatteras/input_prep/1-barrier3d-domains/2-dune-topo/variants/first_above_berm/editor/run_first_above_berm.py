"""Plotting and export helpers for the separate first-above-berm dune editor.

The Nov11 file and its Masonboro batch are not edited or executed. Its exact
function definitions select the first dune cell. A separate export step samples
the next real landward cell and moves the interior forward by one cell. The
original one-row outputs are also saved for inspection.
"""

import argparse
import ast
import contextlib
import csv
from datetime import datetime
from functools import lru_cache
import hashlib
import io
import json
import os
from pathlib import Path
import pickle
import sys
from tempfile import TemporaryDirectory

import tempfile  # HAT: was the Mac path /private/tmp/pea_nov11_matplotlib
os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "pea_nov11_matplotlib"))
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.transforms import ScaledTranslation
import matplotlib.patheffects as path_effects
import numpy as np

# HAT: the road comes from the Hatteras NC-12 masks (hat_road_masks.py, beside this file), not road_geojson.py
sys.path.insert(0, str(Path(__file__).resolve().parent))
from hat_road_masks import load_road_line

# HAT: Hatteras settings (2026-11-30). Her Pea Island values are kept in original/run_first_above_berm.py.
# Which start: HAT_FAB_START=1996-start (default) or 2009-start, set before running the editor.
SITE = "Hatteras"
N_DOMAINS = 90                                    # HAT: was 40, hard-coded in every domain loop
START = os.environ.get("HAT_FAB_START", "1996-start")
_SCRIPTS = next(p for p in Path(__file__).resolve().parents if (p / "site_layer").is_dir())
sys.path.insert(0, str(_SCRIPTS))
from site_layer.hat_topo_version import dune_topo_variant_dir, year_for_product, ROAD_LINE_FOR_YEAR  # noqa: E402
# HAT: her Nov11 extractor (dune_topo_extractor_v4_Nov11.py) is used only by the window_max rule; the
# first_above_berm rule never calls it. If it is not here, the checksum guards this file instead.
EXTRACTOR = Path(__file__).with_name("dune_topo_extractor_v4_Nov11.py")
if not EXTRACTOR.is_file():
    EXTRACTOR = Path(__file__).resolve()
BASE = dune_topo_variant_dir(START, "first_above_berm")  # HAT: 1-dune-topo/variants/ since 2026-12-01; HAT_first_above_berm_inputs.py writes it
SOURCE = BASE / "elevation"
YEAR = year_for_product(START)                    # HAT: was 2011; names the output files only
ROAD = BASE / "road" / f"nc12_{ROAD_LINE_FOR_YEAR[YEAR]}_masks.npz"   # HAT: NC-12 masks, not a GeoJSON
POLYGONS = ROAD                                   # HAT: the masks are per domain already; no polygons
MHW_M = 0.36                                      # m NAVD88; same as HAT_dune_topo_extractor.py
BEACH_START_THR_M = 0.5                           # m above MHW; same; not used by first_above_berm
BERM_ELEV_NAVD_M = 1.7  # HAT: was 2.0 (her Nov11 batch); 1.7 is her editor's default and the Hatteras berm
WATER_M = -3.0                                    # m above MHW; same as SENTINEL_WATER_M
ALONG_COLS = 50
CELL_SIZE_M = 10


class InvalidDunePair(ValueError):
    """The selected crest has no real next-landward dune cell."""


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_processor():
    if EXTRACTOR == Path(__file__).resolve():  # HAT: no Nov11 extractor here; first_above_berm needs none
        return None
    tree = ast.parse(EXTRACTOR.read_text(), filename=str(EXTRACTOR))
    definitions = ast.Module(
        body=[node for node in tree.body if isinstance(node, ast.FunctionDef)],
        type_ignores=[],
    )
    namespace = {"np": np, "Path": Path}
    exec(compile(definitions, str(EXTRACTOR), "exec"), namespace)
    return namespace["process_domain_file"]


def beach_threshold_for_domain(settings, number):
    thresholds = settings.get("beach_start_thr_m", {})
    return float(thresholds.get(str(number), thresholds.get(
        int(number), settings.get("BEACH_START_THR_M", BEACH_START_THR_M))))


def manual_picks_for_domain(settings, number):
    return {int(col): int(row) for col, row in settings.get("direct_dune_picks", {}).get(str(number), {}).items()}


def source_path_from_settings(settings, number):
    """Use the source file recorded by this export, including year-first names."""
    recorded = settings.get("source_files", {}).get(str(number))
    return Path(recorded) if recorded else Path(settings["source_directory"]) / f"Elevation_domain_{number}.npy"


def extract(process, path, width, constant, directory, *, beach_threshold=BEACH_START_THR_M,
            excluded_cells=None, allow_missing_selection=False, dune_picks=None,
            berm_elevation=BERM_ELEV_NAVD_M):
    """Call the exact Nov11 function; all differences are argument settings."""
    topo_dir, dune_dir = directory / "topography", directory / "dunes"
    topo_dir.mkdir(parents=True, exist_ok=True)
    dune_dir.mkdir(parents=True, exist_ok=True)
    if excluded_cells or dune_picks:
        from interactive_first_above_berm import masked_original
        source = np.maximum(np.load(path).astype(float) - MHW_M, WATER_M)
        original = masked_original(source, width, constant, excluded_cells,
                                   beach_threshold=beach_threshold, allow_missing=allow_missing_selection,
                                   dune_picks=dune_picks, berm_elevation=berm_elevation)
        np.save(topo_dir / f"{path.stem}_interior_{YEAR}.npy", original[0] * .1)
        np.save(dune_dir / f"{path.stem}_dunes_{YEAR}.npy", original[1] * .1)
        return original
    with contextlib.redirect_stdout(io.StringIO()):
        topo, dunes, locations, starts = process(
            path, topo_dir, dune_dir,
            MHW_M=MHW_M, BERM_ELEV_NAVD_M=berm_elevation,
            BEACH_START_THR_M=beach_threshold, DUNE_WINDOW_PX=width,
            SENTINEL_WATER_M=WATER_M, TOPO_ROWS=200, ALONG_COLS=ALONG_COLS,
            OCEAN_LOC="top", use_const_interior=constant, year=YEAR,
            dune_loc_dict={}, interior_loc_dict={},
            set_dune_row_start=False, dune_row_start=0,
        )
    return topo, dunes, locations[path.stem], starts[path.stem]


def two_real_rows(original, source, constant, *, allow_missing=False, berm_elevation=BERM_ELEV_NAVD_M):
    """Export the chosen dune plus its neighbor without duplicating heights."""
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
    heights = np.where(heights < 0, 0.1, heights)  # Exact Nov11 height rule.
    heights[missing] = WATER_M  # Diagnostic previews keep missing cells missing.
    np.testing.assert_allclose(heights[:, 0], first_heights, rtol=0, atol=1e-12)
    original_starts = np.asarray(original_starts).ravel().astype(int) + offset
    # Confirm that the original output begins at the recorded source cells.
    for col, start in enumerate(original_starts):
        end = last + 1 if constant else last  # Preserve Nov11 prof[start:-1].
        values = source[start:end, col]
        copied = min(len(values), len(topo))
        np.testing.assert_array_equal(topo[:copied, col], values[:copied])
        assert np.all(values[copied:] == WATER_M)
        assert np.all(topo[copied:, col] == WATER_M)
    # The first original interior cell is now the second real dune row.
    result_topo = topo[1:].copy()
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


def road_records(result, road, source):
    """Check every profile crossing, including the original road pixel value."""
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


def road_preserved(result, road, source):
    records = road_records(result, road, source)
    if not records or not all(r["road_elevation_unchanged"] for r in records):
        return False
    # Between profiles, extrema occur at road vertices or profile crossings.
    # Check vertices too, including where the line enters each domain edge.
    points = np.vstack(road.segments)
    starts = np.interp(points[:, 0], np.arange(ALONG_COLS), result["starts"])
    positions = points[:, 1] - starts
    return bool(np.all(positions >= -0.5) and
                np.all(positions <= len(result["topo"]) - 0.5))


def choose_run(process, path, source, road, working):
    """Choose Pea Island settings independently of the Masonboro filename rules."""
    number = int(path.stem.rsplit("_", 1)[1])
    beach = np.argmax(source > BEACH_START_THR_M, axis=0)
    if not np.all(np.any(source > BEACH_START_THR_M, axis=0)):
        raise ValueError(f"{path.name}: a profile never crosses the beach threshold")
    crossings = [road.intersections(col) for col in range(ALONG_COLS)]
    if any(len(rows) == 0 for rows in crossings):
        raise ValueError(f"{path.name}: road must cross every profile for window selection")
    # Keep the whole search and its extra real dune cell seaward of road cells.
    limit = int(min(np.floor(rows + 0.5).min() - start - 1
                    for rows, start in zip(crossings, beach)))
    if number >= 34:
        limit = min(limit, 3)
    if limit < 1:
        raise ValueError(f"{path.name}: two dunes cannot fit before the road at this threshold")
    # Largest valid width, checking the actual extracted interior at every crossing.
    for constant in ([True, False] if number < 35 else [False]):
        for width in range(limit, 0, -1):
            try:
                result = two_real_rows(extract(process, path, width, constant, working), source, constant)
            except InvalidDunePair:
                continue
            if road_preserved(result, road, source):
                reason = ("shared interior" if constant else
                          "requested profile-dependent interior for domains 35-40" if number >= 35 else
                          "no shared boundary preserves the Pea Island road with two real dune rows")
                return width, constant, reason, limit, result
    raise ValueError(f"{path.name}: no window preserves all road cells")


def write_csv(path, records):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


@lru_cache(maxsize=4)
def shared_color_limits(source_directory=SOURCE):
    """Use all N_DOMAINS original DEMs for one stable, global normalization."""
    minimum, maximum = np.inf, -np.inf
    for number in range(1, N_DOMAINS + 1):
        raw = np.load(Path(source_directory) / f"Elevation_domain_{number}.npy").astype(float)
        if not np.isfinite(raw).all():
            raise ValueError(f"Nonfinite GIS values in domain {number}")
        values = np.maximum(raw - MHW_M, WATER_M)
        minimum = min(minimum, float(values.min()))
        maximum = max(maximum, float(values.max()))
    if maximum <= minimum:
        raise ValueError("Global color scale requires a nonzero elevation range")
    return minimum, maximum


def map_colors(source=None, *, limits=None):
    """Map elevations to 0–1 using the same bounds for every domain and panel."""
    cmap = plt.get_cmap("terrain").copy()
    cmap.set_under(cmap(0.0))
    minimum, maximum = shared_color_limits() if limits is None else limits
    return cmap, Normalize(vmin=minimum, vmax=maximum, clip=True)


def write_color_settings(output, *, source_directory=None, limits=None):
    source_directory = Path(source_directory) if source_directory is not None else SOURCE
    minimum, maximum = shared_color_limits(source_directory) if limits is None else limits
    (output / "plots/color_scale.json").write_text(json.dumps(dict(
        colormap="terrain", normalization=f"Shared global min-max across original domains 1-{N_DOMAINS}",
        normalized_range=[0, 1], minimum_m_MHW=minimum, maximum_m_MHW=maximum,
        formula="clip((elevation_m_MHW - minimum) / (maximum - minimum), 0, 1)",
        colorbar="Elevation in meters above MHW; identical scale across all domains",
        source_directory=str(source_directory), MHW_M=MHW_M,
        exclusions_change_color_limits=False, elevation_arrays_modified=False,
    ), indent=2) + "\n")


def land_limits(source):
    rows = np.flatnonzero(np.any(source > 0, axis=1))
    if not rows.size:
        rows = np.flatnonzero(np.any(source > WATER_M, axis=1))
    return float(rows[0]) - 0.5, float(rows[-1]) + 0.5


def draw_source(ax, source, result, road, cmap, norm, *, zoom=False,
                beach_threshold=BEACH_START_THR_M, show_interior_start=False, d1_marker="o"):
    ax.imshow(source, origin="upper", aspect="auto", cmap=cmap, norm=norm,
              interpolation="nearest")
    for segment in road.segments:
        ax.plot(segment[:, 0], segment[:, 1], color="black", lw=1.5, zorder=5)
    if show_interior_start:
        ax.plot(np.arange(ALONG_COLS), result["starts"] - 0.5, color="#ab00bd",
                ls="--", lw=1.6, zorder=7,
                path_effects=[path_effects.Stroke(linewidth=3.5, foreground="white"),
                              path_effects.Normal()])
    low, high = land_limits(source)
    if zoom:
        low = max(-0.5, float(np.nanmin(result["rows"])) - 4.5)
        high = min(len(source) - 0.5,
                   float(max(np.nanmax(result["rows"]), result["starts"].max())) + 6.5)
        threshold_contour = ax.contour(
            source, levels=[BEACH_START_THR_M], colors=["#ffb000"],
            linewidths=1.7, linestyles="-", zorder=6,
        )
        threshold_contour.set_path_effects([
            path_effects.Stroke(linewidth=3.2, foreground="#222222"),
            path_effects.Normal(),
        ])
        if beach_threshold != BEACH_START_THR_M:
            active_contour = ax.contour(
                source, levels=[beach_threshold], colors=["#f05a00"],
                linewidths=1.7, linestyles="--", zorder=6)
            active_contour.set_path_effects([
                path_effects.Stroke(linewidth=3.2, foreground="white"), path_effects.Normal()])
        ax.scatter(np.arange(ALONG_COLS), result["rows"][:, 0], color="red", marker=d1_marker,
                   s=70 if d1_marker == "*" else 28,
                   edgecolors="white", linewidths=0.35, zorder=8)
        ax.scatter(np.arange(ALONG_COLS), result["rows"][:, 1], facecolors="none",
                   edgecolors="red", s=28, linewidths=0.9, zorder=8)
    ax.set(xlim=(-0.5, ALONG_COLS - 0.5), ylim=(high, low),
           xlabel="Alongshore cell (10 m)", ylabel="Original GIS cross-shore cell (ocean at top)")


def draw_cascade(ax, result, road, cmap, norm, *, berm_elevation=BERM_ELEV_NAVD_M,
                 show_interior_start=False):
    dune_elevations = np.where(result["dunes"].T > WATER_M,
                               result["dunes"].T + berm_elevation - MHW_M, np.nan)
    combined = np.vstack([dune_elevations, result["topo"]])
    image = ax.imshow(combined, origin="upper", aspect="auto", cmap=cmap, norm=norm,
                       interpolation="nearest")
    shifted = road.in_interior(result["starts"], len(result["topo"]), ALONG_COLS)
    for segment in shifted.segments:
        ax.plot(segment[:, 0], segment[:, 1] + 2, color="black", lw=1.5)
    if show_interior_start:
        ax.axhline(1.5, color="#ab00bd", ls="--", lw=1.6)
    ax.set(title="CASCADE: two dune rows + interior", xlabel="Alongshore cell (10 m)",
           ylabel="CASCADE cross-shore cell (ocean at top)", xlim=(-0.5, ALONG_COLS - 0.5))
    return image


def plot_domain(number, source, result, road, width, constant, *, figure=None, profile_columns=None,
                color_limits=None, beach_threshold=BEACH_START_THR_M, manual_picks=None,
                berm_elevation=BERM_ELEV_NAVD_M, show_interior_start=False,
                show_chosen_interior_start=False, selection_rule="window_max"):
    """Chosen dune map, three source/export profiles, and CASCADE map."""
    fig = figure if figure is not None else plt.figure(figsize=(24, 10), layout="constrained")
    if figure is not None:
        fig.clear()
    grid = fig.add_gridspec(3, 4, width_ratios=[1.9, 1.35, 1.0, 0.045])
    zoom_ax = fig.add_subplot(grid[:, 0])
    profile_axes = [fig.add_subplot(grid[i, 1]) for i in range(3)]
    cascade_ax = fig.add_subplot(grid[:, 2])
    color_ax = fig.add_subplot(grid[:, 3])
    cmap, norm = map_colors(source, limits=color_limits)
    berm_rule = selection_rule == "first_above_berm"
    d1_marker = "*" if berm_rule else "o"
    draw_source(zoom_ax, source, result, road, cmap, norm, zoom=True,
                beach_threshold=BEACH_START_THR_M if berm_rule else beach_threshold,
                show_interior_start=show_interior_start or show_chosen_interior_start,
                d1_marker=d1_marker)
    zoom_ax.set_aspect("equal")  # Both axes use 10 m cells; preserve the GIS shape.
    zoom_ax.set_title("Chosen dune cells")
    if manual_picks:
        columns = np.array(sorted(manual_picks))
        picked_rows = np.array([manual_picks[int(col)] for col in columns])
        zoom_ax.scatter(columns, picked_rows, marker="*", s=110, color="red",
                         edgecolors="black", linewidths=.7, zorder=12)
    image = draw_cascade(cascade_ax, result, road, cmap, norm, berm_elevation=berm_elevation,
                         show_interior_start=show_interior_start)
    fig.colorbar(image, cax=color_ax, label="Elevation (m above MHW; shared scale)")
    profile_colors = ["#e57a00", "#006db5", "#269543"]
    full_low, full_high = land_limits(source)
    missing_profiles = np.flatnonzero(np.any(result["dunes"] <= WATER_M, axis=1))
    profiles = profile_columns if profile_columns is not None else (
        list(dict.fromkeys([0, *missing_profiles[:2], 25, 49]))[:3] if missing_profiles.size else [0, 25, 49])
    for ax, col, color in zip(profile_axes, profiles, profile_colors):
        values = source[:, col]
        source_rows = np.arange(len(values))
        start = int(result["starts"][col])
        selected = result["rows"][col]
        threshold = berm_elevation - MHW_M if berm_rule else beach_threshold
        crossings = np.flatnonzero(values > threshold)
        beach = int(crossings[0]) if crossings.size else 0
        if not berm_rule:
            ax.axvspan(beach - 0.5, beach + width - 0.5, color="#efc464", alpha=0.25, zorder=0)
        ax.plot(source_rows, np.where(values > WATER_M, values, np.nan), color="#444444",
                lw=1.2, label="Original GIS profile")
        exported = np.r_[np.where(result["dunes"][col] > WATER_M,
                                  result["dunes"][col] + berm_elevation - MHW_M, np.nan),
                          result["topo"][:, col]]
        export_rows = start - 2 + np.arange(len(exported))
        ax.plot(export_rows, np.where(exported > WATER_M + 1e-10, exported, np.nan),
                color=color, ls="--", lw=1.5, label="Saved CASCADE profile")
        if np.isfinite(selected[0]):
            ax.scatter(selected[0], values[int(selected[0])], color="red", marker=d1_marker,
                       s=90 if berm_rule else 48,
                       edgecolors="white", linewidths=0.5, zorder=8)
        if np.isfinite(selected[1]):
            ax.scatter(selected[1], values[int(selected[1])], facecolors="none", edgecolors="red",
                       s=48, linewidths=1.3, zorder=8)
        if manual_picks and col in manual_picks:
            picked = manual_picks[col]
            ax.scatter(picked, values[picked], marker="*", s=110, color="red",
                        edgecolors="black", linewidths=.7, zorder=12)
        if show_interior_start:
            ax.axvline(start - 0.5, color="#ab00bd", ls="--", lw=1.3, label="Interior starts")
        for crossing in road.intersections(col):
            ax.axvline(crossing, color="black", ls=":", lw=1.2)
        ax.axhline(berm_elevation - MHW_M, color="#666666", ls="-.", lw=1.3,
                   label=f"Berm {berm_elevation - MHW_M:g} m MHW ({berm_elevation:g} m NAVD88)")
        ax.axhline(BEACH_START_THR_M, color="#888888", ls=":", lw=0.8)
        if not berm_rule and beach_threshold != BEACH_START_THR_M:
            ax.axhline(beach_threshold, color="#f05a00", ls=":", lw=1,
                       label=f"Beach threshold {beach_threshold:g} m MHW")
        ax.set(xlim=(max(-0.5, min(full_low, beach - 2)), min(len(source) - 0.5, full_high + 2)),
               ylabel="Elevation (m MHW)", title=f"Alongshore profile {col}")
        ax.grid(alpha=0.18)
        ax.legend(fontsize=7.5, loc="upper right")
        d1 = str(int(selected[0])) if np.isfinite(selected[0]) else "missing"
        d2 = str(int(selected[1])) if np.isfinite(selected[1]) else "missing"
        ax.annotate(f"D1 {d1} | D2 {d2} | interior {start}",
                    xy=(0.01, 0.97), xycoords="axes fraction", va="top", fontsize=8)
        zoom_ax.axvline(col, color=color, ls=":", lw=1.2, alpha=0.9)
        cascade_ax.axvline(col, color=color, ls=":", lw=1.2, alpha=0.9)
    profile_axes[-1].set_xlabel("Original GIS cross-shore cell → landward (10 m per cell)")
    legend = [
        Line2D([], [], marker=d1_marker, color="red", ls="none", markersize=7 if berm_rule else 5,
               label="D1: chosen source cell"),
        Line2D([], [], marker="o", markeredgecolor="red", markerfacecolor="none", ls="none",
               markersize=5, label="D2: next real source cell"),
        Line2D([], [], color="#ffb000", lw=1.7, label="0.5 m above MHW contour"),
        Line2D([], [], color="black", lw=1.5, label="Supplied N.C. 12 road"),
    ]
    if show_interior_start or show_chosen_interior_start:
        legend.append(Line2D([], [], color="#ab00bd", ls="--", lw=1.6, label="Interior starts"))
    if not berm_rule and beach_threshold != BEACH_START_THR_M:
        legend.append(Line2D([], [], color="#f05a00", ls="--", lw=1.7,
                             label=f"{beach_threshold:g} m beach search threshold"))
    if manual_picks:
        legend.append(Line2D([], [], marker="*", color="red", markeredgecolor="black",
                             ls="none", markersize=9, label="Manual D1 pick (overrides automatic selection)"))
    zoom_ax.legend(handles=legend, fontsize=7.5, loc="upper left",
                   bbox_to_anchor=(0, 0),
                   bbox_transform=zoom_ax.transAxes + ScaledTranslation(0, -40 / 72, fig.dpi_scale_trans),
                   ncol=2, borderaxespad=0,
                   framealpha=0.96)
    selection_label = (f"First cell above berm {berm_elevation:g} m NAVD88 | use_const_interior={constant}; MHW {MHW_M:g} m NAVD88"
                       if berm_rule else
                       f"Window {width} cells ({width * 10} m) | use_const_interior={constant} | "
                       f"beach {beach_threshold:g} m above MHW; MHW {MHW_M:g} m NAVD88")
    fig.suptitle(f"{SITE} domain {number} | chosen dunes, profiles, and CASCADE\n" + selection_label
                 + (f" | {len(manual_picks)} manual profile picks" if manual_picks else "")
                 + (f"\nINCOMPLETE PREVIEW: missing real dune cells at profiles {missing_profiles.tolist()}"
                    if missing_profiles.size else ""), fontsize=15)
    fig.supxlabel("Profile overlay: CASCADE interior starts at its recorded GIS cell; "
                   "the two exported dunes occupy the preceding cells. "
                   + ("D1 star: first cell above berm; D2 circle: next landward cell; manual picks override D1."
                      if berm_rule else "Yellow shading: search window."),
                   fontsize=9)
    return fig


def plot_domain_comparison(number, source, result, road, width, constant, *, color_limits=None,
                           beach_threshold=BEACH_START_THR_M, berm_elevation=BERM_ELEV_NAVD_M,
                           show_interior_start=False, selection_rule="window_max"):
    """A separate comparison of the complete cropped GIS and CASCADE maps."""
    fig = plt.figure(figsize=(12, 9), layout="constrained")
    grid = fig.add_gridspec(1, 3, width_ratios=[1, 1, 0.045])
    original_ax, cascade_ax, color_ax = [fig.add_subplot(grid[0, i]) for i in range(3)]
    cmap, norm = map_colors(source, limits=color_limits)
    draw_source(original_ax, source, result, road, cmap, norm, show_interior_start=show_interior_start)
    original_ax.set_title("Original GIS domain · water margins cropped")
    image = draw_cascade(cascade_ax, result, road, cmap, norm, berm_elevation=berm_elevation,
                         show_interior_start=show_interior_start)
    # Square 10 m cells preserve the actual map shape in this comparison.
    original_ax.set_aspect("equal")
    cascade_ax.set_aspect("equal")
    fig.colorbar(image, cax=color_ax, label="Elevation (m above MHW; shared scale)")
    selection_label = (f"First cell above berm {berm_elevation:g} m NAVD88 | use_const_interior={constant}"
                       if selection_rule == "first_above_berm" else
                       f"Window {width} cells | use_const_interior={constant} | beach {beach_threshold:g} m MHW")
    fig.suptitle(f"{SITE} domain {number} | original GIS vs CASCADE\n" + selection_label
                 + (" | INCOMPLETE PREVIEW" if np.any(result["dunes"] <= WATER_M) else ""), fontsize=14)
    fig.supxlabel("Black: supplied road | "
                   + ("Purple dashed: interior starts | " if show_interior_start else "") +
                   "terrain colors share the same elevation scale", fontsize=9)
    return fig


def save_domain_figures(output, values, profiles_pdf, comparison_pdf, *, beach_threshold=BEACH_START_THR_M,
                         manual_picks=None, berm_elevation=BERM_ELEV_NAVD_M, show_interior_start=False,
                         selection_rule="window_max", color_limits=None, data_year=None):
    fig = plot_domain(*values, beach_threshold=beach_threshold, manual_picks=manual_picks,
                      berm_elevation=berm_elevation, show_interior_start=show_interior_start,
                      selection_rule=selection_rule, color_limits=color_limits)
    if data_year is not None:
        fig._suptitle.set_text(f"{data_year} · " + fig._suptitle.get_text())
    fig.savefig(output / "plots" / f"domain_{values[0]:02d}.png", dpi=160)
    editor_snapshot = output / "plots" / f"domain_{values[0]:02d}_editor.png"
    if editor_snapshot.exists():
        # Refresh an earlier export preview from the same saved arrays too.
        fig.savefig(editor_snapshot, dpi=160)
    profiles_pdf.savefig(fig)
    plt.close(fig)
    fig = plot_domain_comparison(*values, beach_threshold=beach_threshold, berm_elevation=berm_elevation,
                                 show_interior_start=show_interior_start, selection_rule=selection_rule,
                                 color_limits=color_limits)
    if data_year is not None:
        fig._suptitle.set_text(f"{data_year} · " + fig._suptitle.get_text())
    fig.savefig(output / "plots/original_vs_cascade" / f"domain_{values[0]:02d}.png", dpi=160)
    comparison_pdf.savefig(fig)
    plt.close(fig)


def replot_saved(output, *, show_interior_start=False):
    """Read existing arrays and locations; update plots without extraction."""
    settings = json.loads((output / "settings.json").read_text())
    for key, value in [("MHW_M", MHW_M), ("BEACH_START_THR_M", BEACH_START_THR_M), ("year", YEAR)]:
        if settings[key] != value:
            raise ValueError(f"Saved {key} differs from this plotting configuration")
    files = [p for p in output.rglob("*") if p.is_file() and "plots" not in p.relative_to(output).parts]
    before = {p: sha256(p) for p in files}
    for path, digest in settings["input_sha256"].items():
        if sha256(Path(path)) != digest:
            raise ValueError(f"Original input changed: {path}")
    raw_arrays, source_arrays = {}, {}
    for number in range(1, N_DOMAINS + 1):
        path = source_path_from_settings(settings, number)
        raw = np.load(path, allow_pickle=False).astype(float)
        if raw.shape != (200, ALONG_COLS) or not np.isfinite(raw).all():
            raise ValueError(f"Invalid saved source array: {path}")
        raw_arrays[number] = raw
        source_arrays[number] = np.maximum(raw - MHW_M, WATER_M)
    color_limits = (min(float(source.min()) for source in source_arrays.values()),
                    max(float(source.max()) for source in source_arrays.values()))
    with (output / "locations" / f"dune_source_rows_{YEAR}.pkl").open("rb") as stream:
        dune_rows = pickle.load(stream)
    with (output / "locations" / f"interior_source_rows_{YEAR}.pkl").open("rb") as stream:
        interior_rows = pickle.load(stream)
    (output / "plots/original_vs_cascade").mkdir(parents=True, exist_ok=True)
    write_color_settings(output, source_directory=settings["source_directory"], limits=color_limits)
    with (PdfPages(output / "plots/all_domains.pdf") as pdf,
          PdfPages(output / "plots/original_vs_cascade/all_domains.pdf") as comparison_pdf):
        for number in range(1, N_DOMAINS + 1):
            stem = f"Elevation_domain_{number}"
            raw, source = raw_arrays[number], source_arrays[number]
            result = dict(
                topo=np.load((output / "incomplete" / f"domain_{number}" if number in settings.get("incomplete_domains", []) else output)
                             / "topography" / f"{stem}_interior_{YEAR}.npy") * 10,
                dunes=np.load((output / "incomplete" / f"domain_{number}" if number in settings.get("incomplete_domains", []) else output)
                              / "dunes" / f"{stem}_dunes_{YEAR}.npy").reshape(2, ALONG_COLS).T * 10,
                rows=dune_rows[stem], starts=interior_rows[stem],
            )
            road = load_road_line(settings["road_geometry"], settings["domain_polygons"],
                                  number, raw.shape, cell_size=CELL_SIZE_M, ocean_location="top")
            values = (number, source, result, road,
                      settings["dune_window_px"][str(number)],
                      settings["use_const_interior"][str(number)])
            save_domain_figures(output, values, pdf, comparison_pdf,
                                 beach_threshold=beach_threshold_for_domain(settings, number),
                                 manual_picks=manual_picks_for_domain(settings, number),
                                 berm_elevation=settings["BERM_ELEV_NAVD_M"],
                                 show_interior_start=show_interior_start,
                                 selection_rule=settings.get("dune_selection_rule", "window_max"),
                                 color_limits=color_limits, data_year=settings.get("dataset_year", settings["year"]))
            print(f"[plot] domain {number:02d}: dune/profiles/CASCADE + separate GIS comparison", flush=True)
    for path, digest in before.items():
        assert sha256(path) == digest, f"Non-plot file changed: {path}"
    for path, digest in settings["input_sha256"].items():
        assert sha256(Path(path)) == digest, f"Original input changed: {path}"
    print(f"[verified] Updated 80 plots and two PDFs; extraction arrays and settings unchanged: {output / 'plots'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--settings", type=Path,
                        help="JSON with base_run and per-domain window/interior overrides")
    parser.add_argument("--replot", type=Path, metavar="RUN_DIRECTORY",
                        help="Update only the plots from an existing saved extraction")
    parser.add_argument("--show-interior-start", action="store_true",
                        help="Mark the saved interior starts with purple dashed lines in plots")
    args = parser.parse_args()
    if args.replot:
        replot_saved(args.replot, show_interior_start=args.show_interior_start)
        return
    overrides, base_settings = None, None
    if args.settings:
        overrides = json.loads(args.settings.read_text())
        base_path = Path(overrides["base_run"]) / "settings.json"
        base_settings = json.loads(base_path.read_text())
        for key, value in [("MHW_M", MHW_M), ("BEACH_START_THR_M", BEACH_START_THR_M),
                           ("BERM_ELEV_NAVD_M", BERM_ELEV_NAVD_M), ("year", YEAR)]:
            if base_settings[key] != value:
                parser.error(f"Base run {key} differs from this configuration")
        configured_windows = dict(base_settings["dune_window_px"])
        configured_interiors = dict(base_settings["use_const_interior"])
        configured_thresholds = {str(n): beach_threshold_for_domain(base_settings, n) for n in range(1, N_DOMAINS + 1)}
        configured_windows.update(overrides.get("dune_window_px", {}))
        configured_interiors.update(overrides.get("use_const_interior", {}))
        configured_thresholds.update(overrides.get("beach_start_thr_m", {}))
        expected_domains = {str(n) for n in range(1, N_DOMAINS + 1)}
        if any(set(values) != expected_domains for values in (
            configured_windows, configured_interiors, configured_thresholds)):
            parser.error(f"Run settings must cover exactly domains 1-{N_DOMAINS}")
        if any(type(w) is not int or w < 1 for w in configured_windows.values()):
            parser.error("All window widths must be positive integers")
        if any(type(c) is not bool for c in configured_interiors.values()):
            parser.error("All interior settings must be true or false")
        if any(not isinstance(t, (int, float)) or isinstance(t, bool) or not np.isfinite(t)
               for t in configured_thresholds.values()):
            parser.error("All beach thresholds must be finite numbers")
    output = args.output or SOURCE.parent / "nov11_runs" / datetime.now().strftime("%Y%m%d_%H%M%S")
    if output.exists() and any(output.iterdir()):
        parser.error("Choose an empty output directory")
    paths = [SOURCE / f"Elevation_domain_{n}.npy" for n in range(1, N_DOMAINS + 1)]
    hashes = {str(p): sha256(p) for p in [EXTRACTOR, ROAD, POLYGONS, *paths]}
    excluded_by_domain = {n: set() for n in range(1, N_DOMAINS + 1)}
    exclusion_document = None
    if overrides and overrides.get("exclusions_file"):
        exclusion_document = json.loads(Path(overrides["exclusions_file"]).read_text())
        if exclusion_document["source_sha256"] != {str(p): hashes[str(p)] for p in paths}:
            parser.error("Saved exclusions refer to different GIS arrays")
        for domain, cells in exclusion_document["excluded_cells"].items():
            number = int(domain)
            if number not in excluded_by_domain:
                parser.error(f"Invalid exclusion domain {domain}")
            for cell in cells:
                row, col = cell["row"], cell["column"]
                if type(row) is not int or type(col) is not int or not (0 <= row < 200 and 0 <= col < ALONG_COLS):
                    parser.error(f"Invalid exclusion cell in domain {domain}")
                excluded_by_domain[number].add((row, col))
    process = load_processor()
    output.mkdir(parents=True, exist_ok=True)
    for name in ["topography", "dunes", "locations", "plots"]:
        (output / name).mkdir()
    summary, dune_records, roads, results = [], [], [], []
    dune_locations, interior_locations = {}, {}
    with TemporaryDirectory(prefix="pea_nov11_") as temporary:
        for number, path in enumerate(paths, 1):
            raw = np.load(path).astype(float)
            if raw.shape != (200, ALONG_COLS) or not np.isfinite(raw).all():
                raise ValueError(f"Invalid source array: {path}")
            source = np.maximum(raw - MHW_M, WATER_M)
            road = load_road_line(ROAD, POLYGONS, number, raw.shape,
                                  cell_size=CELL_SIZE_M, ocean_location="top")
            if overrides is None:
                threshold = BEACH_START_THR_M
                width, constant, reason, limit, result = choose_run(
                    process, path, source, road, Path(temporary))
            else:
                width = configured_windows[str(number)]
                constant = configured_interiors[str(number)]
                threshold = float(configured_thresholds[str(number)])
                reason = ("user interior override" if str(number) in overrides.get("use_const_interior", {})
                          else "preserved from base run")
                limit = base_settings.get("dune_window_px", {}).get(str(number), "")
                allow_missing = number in overrides.get("allow_incomplete_domains", [])
                result = two_real_rows(extract(process, path, width, constant, Path(temporary),
                                               beach_threshold=threshold, excluded_cells=excluded_by_domain[number],
                                               allow_missing_selection=allow_missing),
                                       source, constant, allow_missing=allow_missing)
            original = extract(process, path, width, constant, output / "single_row_reference",
                               beach_threshold=threshold, excluded_cells=excluded_by_domain[number],
                               allow_missing_selection=overrides is not None and number in overrides.get("allow_incomplete_domains", []))
            final = two_real_rows(original, source, constant,
                                  allow_missing=overrides is not None and number in overrides.get("allow_incomplete_domains", []))
            for key in result:
                np.testing.assert_array_equal(final[key], result[key])
            result = final
            missing_profiles = np.flatnonzero(np.any(result["dunes"] <= WATER_M, axis=1))
            complete = not missing_profiles.size
            domain_output = output if complete else output / "incomplete" / f"domain_{number}"
            for name in ("topography", "dunes"):
                (domain_output / name).mkdir(parents=True, exist_ok=True)
            topo_path = domain_output / "topography" / f"{path.stem}_interior_{YEAR}.npy"
            dune_path = domain_output / "dunes" / f"{path.stem}_dunes_{YEAR}.npy"
            np.save(topo_path, result["topo"] * 0.1)
            np.save(dune_path, result["dunes"].T.reshape(-1) * 0.1)
            np.testing.assert_allclose(np.load(topo_path) * 10, result["topo"], atol=1e-12, rtol=0)
            np.testing.assert_allclose(np.load(dune_path).reshape(2, 50).T * 10,
                                       result["dunes"], atol=1e-12, rtol=0)
            dune_locations[path.stem] = result["rows"]
            interior_locations[path.stem] = result["starts"]
            records = road_records(result, road, source)
            road_cells_lost = sum(not r["road_elevation_unchanged"] for r in records)
            road_line_retained = road_preserved(result, road, source)
            if not complete:
                (domain_output / "status.json").write_text(json.dumps(dict(
                    domain=number, model_ready=False, DUNE_WINDOW_PX=width,
                    BEACH_START_THR_M=threshold,
                    use_const_interior=constant,
                    missing_first_dune_profiles=np.flatnonzero(result["dunes"][:, 0] <= WATER_M).tolist(),
                    missing_second_dune_profiles=missing_profiles.tolist(),
                    road_crossing_cells_omitted=road_cells_lost,
                    reason="Missing real dune cells after applying window, threshold, and exclusions; no replacement values were created",
                    export="Diagnostic preview only; excluded from model-ready arrays",
                ), indent=2) + "\n")
            if overrides is None:
                assert road_line_retained
            roads.extend(dict(domain=number, extraction_complete=complete, **r) for r in records)
            summary.append(dict(
                domain=number, DUNE_WINDOW_PX=width, window_m=width * CELL_SIZE_M,
                BEACH_START_THR_M=threshold, excluded_pixels=len(excluded_by_domain[number]),
                extraction_complete=complete,
                missing_dune_profiles=";".join(map(str, missing_profiles)),
                reference_window_px=limit, use_const_interior=constant,
                interior_setting_reason=reason, dune_rows=2, topography_rows=len(result["topo"]),
                interior_source_row_min=int(result["starts"].min()),
                interior_source_row_max=int(result["starts"].max()),
                road_crossings=len(records), all_road_cells_retained=road_cells_lost == 0,
                road_crossing_cells_omitted=road_cells_lost,
                road_line_retained=road_line_retained,
                mean_dune1_height_above_berm_m=float(np.nanmean(np.where(result["dunes"][:, 0] > WATER_M, result["dunes"][:, 0], np.nan))),
                mean_dune2_height_above_berm_m=float(np.nanmean(np.where(result["dunes"][:, 1] > WATER_M, result["dunes"][:, 1], np.nan))),
            ))
            for col in range(ALONG_COLS):
                for q, row in enumerate(result["rows"][col]):
                    dune_records.append(dict(
                        domain=number, alongshore_profile=col, dune_row=q + 1,
                        full_source_row_zero_based=int(row) if np.isfinite(row) else "",
                        source_elevation_NAVD88_m=float(raw[int(row), col]) if np.isfinite(row) else "",
                        source_elevation_MHW_m=float(source[int(row), col]) if np.isfinite(row) else "",
                        height_above_berm_m=(float(result["dunes"][col, q]) if result["dunes"][col, q] > WATER_M else ""),
                        real_source_cell=bool(result["dunes"][col, q] > WATER_M),
                        original_negative_height_floor_applied=bool(np.isfinite(row) and source[int(row), col] > WATER_M and raw[int(row), col] < BERM_ELEV_NAVD_M),
                        interior_first_source_row=int(result["starts"][col]),
                    ))
            results.append((number, source, result, road, width, constant))
            print(f"[ok] domain {number:02d}: window={width}, constant={constant}, beach={threshold:g}, "
                  f"{'two real dune rows' if complete else 'INCOMPLETE PREVIEW'}; "
                  f"{len(records) - road_cells_lost}/{len(records)} road cells retained", flush=True)
    for name, values in [("dune_source_rows", dune_locations), ("interior_source_rows", interior_locations)]:
        with (output / "locations" / f"{name}_{YEAR}.pkl").open("wb") as stream:
            pickle.dump(values, stream)
    write_csv(output / "summary.csv", summary)
    write_csv(output / "dune_source_rows.csv", dune_records)
    write_csv(output / "road_locations.csv", roads)
    settings = dict(
        extractor=str(EXTRACTOR), extractor_sha256=hashes[str(EXTRACTOR)],
        source_directory=str(SOURCE), input_sha256=hashes,
        MHW_M=MHW_M, BEACH_START_THR_M=BEACH_START_THR_M,
        BERM_ELEV_NAVD_M=BERM_ELEV_NAVD_M, year=YEAR, OCEAN_LOC="top",
        ALONG_COLS=ALONG_COLS, cell_size_m=CELL_SIZE_M, dune_rows=2,
        set_dune_row_start=False,
        dune_window_px={r["domain"]: r["DUNE_WINDOW_PX"] for r in summary},
        use_const_interior={r["domain"]: r["use_const_interior"] for r in summary},
        beach_start_thr_m={r["domain"]: r["BEACH_START_THR_M"] for r in summary},
        excluded_pixels={n: len(cells) for n, cells in excluded_by_domain.items() if cells},
        exclusions_file=str(output.resolve() / "exclusions.json") if exclusion_document else None,
        masonboro_per_domain_settings_used=False,
        window_selection=("User overrides applied exactly; unlisted domains preserved from base run"
                          if overrides is not None else
                          "Largest window before the road that retains its source cells and values; cap 3 for domains 34-40"),
        user_settings_file=str(args.settings.resolve()) if args.settings else None,
        user_overrides=overrides,
        incomplete_domains=[r["domain"] for r in summary if not r["extraction_complete"]],
        incomplete_export_policy="Incomplete arrays are diagnostic previews under incomplete/domain_<n>/; absent from model-ready topography/ and dunes/",
        road_geometry=str(ROAD), domain_polygons=str(POLYGONS),
        road_preservation="Every road crossing checked against saved interior; see road_locations.csv and summary.csv; no road width was supplied",
        all_road_cells_retained=all(r["road_elevation_unchanged"] for r in roads),
        all_model_ready_road_cells_retained=all(r["road_elevation_unchanged"] for r in roads if r["extraction_complete"]),
        road_crossing_cells_omitted=sum(not r["road_elevation_unchanged"] for r in roads),
        dune_selection="Nov11 selection rules plus saved manual exclusions, followed by the real next landward DEM cell",
        interior_export="Remove first row from original one-row interior and crop sentinel-only end rows; retain Nov11 profile-dependent or shared behavior",
        dune_height_rule="Source minus berm, negative heights become 0.1 m, exactly as in Nov11",
        dune_file_format="100 values in decameters: dune row 1 profiles 0-49, then row 2 profiles 0-49",
        single_row_reference="One-row outputs under single_row_reference/; exclusions are applied where recorded",
        original_script_and_inputs_unchanged=True,
    )
    (output / "settings.json").write_text(json.dumps(settings, indent=2) + "\n")
    if exclusion_document is not None:
        (output / "exclusions.json").write_text(json.dumps(exclusion_document, indent=2) + "\n")
        editor_marks = dict(exclusion_document, base_run=str(output.resolve()))
        (output / "outlier_review").mkdir()
        (output / "outlier_review/exclusions.json").write_text(json.dumps(editor_marks, indent=2) + "\n")
    (output / "plots/original_vs_cascade").mkdir(exist_ok=True)
    write_color_settings(output)
    with (PdfPages(output / "plots/all_domains.pdf") as pdf,
          PdfPages(output / "plots/original_vs_cascade/all_domains.pdf") as comparison_pdf):
        for values in results:
            save_domain_figures(output, values, pdf, comparison_pdf,
                                 beach_threshold=beach_threshold_for_domain(settings, values[0]))
    fig, axes = plt.subplots(2, 1, figsize=(13, 7), sharex=True, layout="constrained")
    numbers = [r["domain"] for r in summary]
    axes[0].bar(numbers, [r["DUNE_WINDOW_PX"] for r in summary], color="#2779a7")
    axes[0].set(ylabel="Window (cells)", title="Pea Island dune search windows; road checks recorded in summary.csv")
    for r in summary:
        axes[1].plot([r["domain"], r["domain"]],
                     [r["interior_source_row_min"], r["interior_source_row_max"]], color="#d84a00", lw=3)
        axes[1].scatter(r["domain"], r["interior_source_row_min"],
                         color="#2779a7" if r["use_const_interior"] else "#d84a00", s=22)
    axes[1].set(xlabel="Domain", ylabel="Interior source row", title="Orange: profile-dependent boundary range; blue: shared boundary")
    fig.savefig(output / "plots/overview.png", dpi=160)
    plt.close(fig)
    for path, expected in hashes.items():
        assert sha256(Path(path)) == expected, f"Input changed: {path}"
    print(f"[verified] {sum(r['extraction_complete'] for r in summary)} complete domains, "
          f"{sum(r['real_source_cell'] for r in dune_records)} real dune samples, "
          f"{sum(r['road_elevation_unchanged'] for r in roads)}/{len(roads)} retained road crossings")
    print(f"[output] {output}")


if __name__ == "__main__":
    main()
