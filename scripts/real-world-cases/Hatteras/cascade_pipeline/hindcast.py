#!/usr/bin/env python3
"""
Shared machinery for the Hatteras hindcast: loaders, diagnostics, build and run.

    from cascade_pipeline.hindcast import build_cascade, run_cascade_simulation

Defined once for the notebook, its .py mirror and the groin-sweep worker, which each
keep only what describes the study. Details: scripts/cascade_pipeline/README.md.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-09-30
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

# Which Cascade class: the package (obx-cascade has the GroinManager module) unless CASCADE_USE_SANDBOX
# asks for the old cascade_groin sandbox, which only the hannahaline/hatteras-cascade branch has
USE_SANDBOX_CASCADE = os.environ.get(
    "CASCADE_USE_SANDBOX", "0").strip().lower() not in (
        "0", "false", "no", "off")
if USE_SANDBOX_CASCADE:
    from cascade.cascade_groin import Cascade
else:
    from cascade.cascade import Cascade

# scripts/ is this package's parent, so the topography resolver imports without a path hack
from site_layer.hat_topo_version import domain_arrays, dune_line_for_year
from cascade.groin import strength_in_year

from cascade_pipeline import nourishment as nourishment_module
from cascade_pipeline import roadway as roadway_module
from cascade_pipeline.coastsat_lowess import compute_domain_means
from cascade_pipeline.run_layout import write_path

__all__ = [
    "USE_SANDBOX_CASCADE", "Cascade",
    "DAM_TO_M", "WATER_CLAMP_DAM", "MAX_PLAUSIBLE_DAM",
    "STORM_COLUMNS", "RAW_OFFSET_COLUMNS",
    "build_domain_file_paths", "load_barrier3d_contract", "check_domain_units",
    "load_island_offset_dam", "build_island_offset",
    "close_offset_ring", "pad_offset_ring",
    "island_offset_tilts", "load_storm_series", "build_background_erosion",
    "groin_trapping_schedule",
    "build_target_table", "groin_differential", "scenario_run_name",
    "load_absolute_dune_distance", "build_shoreline_target", "build_coastsat_target",
    "build_cascade", "run_cascade_simulation", "brie_r_ipl",
    "measure_groin_extent",
]

# Unit and file-format constants

# Fixed by Barrier3D's input contract, the same for every run and period
DAM_TO_M = 10.0          # Barrier3D works in decameters
WATER_CLAMP_DAM = -0.3   # SENTINEL_WATER_M / WATER_CLAMP_M from RUN_MANIFEST.txt
MAX_PLAUSIBLE_DAM = 2.0  # 20 m; a barrier island in metres would blow past this

STORM_COLUMNS = ("time", "Rhigh", "Rlow", "period", "duration")
RAW_OFFSET_COLUMNS = dict(domain="domain_id", distance="ORIG_LEN",
                          transect="LineID")


# Input files and the units contract

def build_domain_file_paths(geometry, product=None, override=None):
    """Builds one elevation and one dune file path per padded domain.

    Delegates to hat_topo_version.domain_arrays(), which owns BOTH the
    directory and the filename. This function used to spell the names itself -
    f"domain_{gis_id}_topography_{init_year}.npy" - and that body was copied
    verbatim into the groin sweep worker and the notebook, each with its own
    `init_year`. On 2026-08-26 the year was dropped from the names entirely and
    the three copies collapsed into one call; see the note at the top of
    hat_topo_version.py for why a per-period tag was tried and reverted.

    Args:
        geometry: DomainGeometry describing the padded domain array.
        product: topography product, e.g. "1984-start". None resolves the
            resolver's DEFAULT_PRODUCT.
        override: pin a 2-dune-topo version instead of resolving it.

    Returns:
        An (elevation_paths, dune_paths) tuple of string lists. Each list is
        geometry.total_domains long and index-aligned with the padded array.
    """
    return domain_arrays(
        product=product,
        override=override,
        first_gis=geometry.first_gis_id,
        last_gis=geometry.last_gis_id,
        n_buffer=geometry.num_buffer_domains,
    )


def load_barrier3d_contract(parameter_path):
    """Reads the unit-relevant Barrier3D parameters from the CASCADE YAML.

    Mirrors the conversions in barrier3d/load_input.py so the values can be
    compared against the raw arrays on disk.

    Args:
        parameter_path: Path to the CASCADE parameter YAML.

    Returns:
        A dict with barrier_length_cells, mhw_dam and berm_el_dam.
    """
    with open(parameter_path, encoding="utf-8") as handle:
        params = yaml.safe_load(handle)

    mhw_dam = params["MHW"] / 10.0
    return {
        "barrier_length_cells": int(params["BarrierLength"] / 10.0),
        "mhw_dam": mhw_dam,
        "berm_el_dam": params["BermEl"] / 10.0 - mhw_dam,
    }


def check_domain_units(elevation_dam, dune_dam, contract):
    """Checks one domain's raw arrays against the Barrier3D input contract.

    Args:
        elevation_dam: Raw elevation array as stored on disk.
        dune_dam: Raw dune array as stored on disk.
        contract: Mapping from load_barrier3d_contract.

    Returns:
        A dict of check name -> bool, True when the array satisfies the check.
    """
    alongshore_cells = (elevation_dam.shape[1] if elevation_dam.ndim == 2
                        else None)
    return {
        "elevation is 2-D (cross_shore, alongshore)": elevation_dam.ndim == 2,
        "dune is 1-D (one crest per alongshore cell)": dune_dam.ndim == 1,
        "alongshore cells match dune length":
            alongshore_cells == dune_dam.size,
        f"alongshore >= BarrierLength ({contract['barrier_length_cells']})":
            alongshore_cells is not None
            and alongshore_cells >= contract["barrier_length_cells"],
        "dtype is floating point":
            np.issubdtype(elevation_dam.dtype, np.floating)
            and np.issubdtype(dune_dam.dtype, np.floating),
        "magnitudes are decameters, not metres":
            np.abs(elevation_dam).max() <= MAX_PLAUSIBLE_DAM,
        f"seaward floor at water clamp ({WATER_CLAMP_DAM} dam)":
            np.isclose(elevation_dam.min(), WATER_CLAMP_DAM),
        "dune heights positive (above berm)": dune_dam.min() > 0,
    }


# Period forcings

def load_island_offset_dam(offset_path, geometry):
    """Loads a padded BRIE island-offset file and converts it to decameters.

    Args:
        offset_path: Path to a single-column padded offset CSV, in meters.
        geometry: DomainGeometry the file must match in length.

    Returns:
        A 1-D array of offsets in decameters, one per padded domain, ready to
        pass to Cascade() as shoreline_offset.

    Raises:
        ValueError: If the file is not one value per padded domain.
    """
    offset_m = np.loadtxt(offset_path, skiprows=1, delimiter=",")
    if offset_m.ndim != 1 or offset_m.size != geometry.total_domains:
        raise ValueError(f"{offset_path.name}: expected "
                         f"{geometry.total_domains} values, got shape "
                         f"{offset_m.shape}")
    return offset_m / DAM_TO_M


def close_offset_ring(real_m, buffers, slope_steps=3):
    """Buffer values carrying the shoreline from real_m[-1] back to real_m[0].

    BRIE's alongshore domain is PERIODIC -- `x_s[np.r_[1:ny, 0]]` makes the
    last padded domain a neighbour of the first -- so the padded offset has to
    come back to where it started. Hatteras does not: it runs 5.4 km across
    the shore from Cape Point to Oregon Inlet and keeps going. The buffers are
    the invented coast that closes the loop.

    A quintic Hermite is used (since 2026-10-21; a cubic before): at each join
    the slope matches the mean of the island's last `slope_steps` steps and the
    curvature is zero, so the coast leaves the island straight and does its
    turning inside the buffer, away from GIS 1 and 90. The path runs real[-1] ->
    right buffer -> (wrap) -> left buffer -> real[0], which is 2 * buffers + 1
    steps. The cubic bent most at the joins (up to 4.1 deg a domain against the
    real coast's 1.1), and BRIE's straightening of that bend drained GIS 88-90
    (-35 / -44 m over 1996-2009 / 2009-2025 with no source/sink); with this
    closure over 30 buffers the bends are at most 1.4 deg and GIS 88-90 loses
    6 / 2 m (experiments/source-sink/2026-10-21-buffer-closure).

    Why it matters that this be smooth: BRIE's diffusivity term
    `(1.2 sin^2 - cos^2)` changes SIGN near 42 degrees. Below that a shoreline
    smooths itself; above it, bumps GROW (high-angle instability). The original
    linear-bridge padding leaves a 1154 m step at the seam, which is 66.6
    degrees once the offset is in its correct unit -- unstable. It went
    unnoticed because the decameter bug divided it to a harmless 13 degrees.

    Args:
        real_m: The real-domain offsets, in meters.
        buffers: Buffer domains per side.
        slope_steps: Real steps averaged for each join's slope.

    Returns:
        A (right_buffer, left_buffer) tuple of arrays, each `buffers` long.
    """
    n = 2 * buffers + 1
    p0, p1 = real_m[-1], real_m[0]
    m0 = np.mean(np.diff(real_m[-(slope_steps + 1):])) * n
    m1 = np.mean(np.diff(real_m[:slope_steps + 1])) * n
    t = np.arange(1, n) / n
    # Quintic Hermite basis with the second-derivative terms zero (curvature 0 at both joins)
    path = ((1 - 10 * t ** 3 + 15 * t ** 4 - 6 * t ** 5) * p0
            + (t - 6 * t ** 3 + 8 * t ** 4 - 3 * t ** 5) * m0
            + (10 * t ** 3 - 15 * t ** 4 + 6 * t ** 5) * p1
            + (-4 * t ** 3 + 7 * t ** 4 - 3 * t ** 5) * m1)
    return path[:buffers], path[buffers:]


def pad_offset_ring(real_m, buffers):
    """The padded island offset: buffers, real domains, buffers, closed smoothly.

    The one definition of the padding. step2_raw_offsets_to_island_offset.py writes the
    offset files with it (every v1 since 2026-09-24), and build_island_offset
    re-closes with it, so a file built by it is exactly what build_island_offset
    hands Cascade.

    Args:
        real_m: The real-domain offsets, in metres, south to north.
        buffers: Buffer domains per side.

    Returns:
        A 1-D array of len(real_m) + 2 * buffers values, in metres.
    """
    real_m = np.asarray(real_m, dtype=float)
    right, left = close_offset_ring(real_m, buffers)
    return np.concatenate([left, real_m, right])


def build_island_offset(offset_path, geometry):
    """Builds the `shoreline_offset` array Cascade is handed.

    UNITS. `Cascade(shoreline_offset=...)` must be in METRES.
    `brie_coupler.offset_shoreline` adds the values straight onto
    `brie.x_t` / `brie.x_s` with no conversion, and those are metres -- see
    `brie_coupler.py`, update_brie_for_human_modifications ("convert from dam to
    meters") and update_ast (`barrier3d.x_s = brie.x_s / 10`). The measurement file is already metres,
    so it needs no conversion at all.

    The measurement goes in as-is, with the ring re-closed, carrying the
    island's full planform including its ~7 degree lean. A file built since
    2026-09-24 (the current v1) holds this closure, so it comes back unchanged;
    an older file's slope-and-bridge buffers are replaced. Always metres since
    2026-10-23: the "asrun" (offset / 10, the pre-2026-09-24 units error) and
    "detrended" modes were removed.

    Args:
        offset_path: Padded offset CSV, one value per padded domain, meters.
        geometry: DomainGeometry the file must match in length.

    Returns:
        A 1-D array, one value per padded domain, ready to pass to Cascade.

    Raises:
        ValueError: If the file cannot hold the geometry's real domains.
    """
    offset_m = np.loadtxt(offset_path, skiprows=1, delimiter=",")

    # The file's own buffers are dropped and the ring re-closed, so a file padded for another buffer count
    # (the 120-value files, 15 a side, under the 30-buffer geometry of 2026-10-21) serves as long as its real
    # domains sit symmetrically between them
    extra = offset_m.size - geometry.num_real_domains
    if offset_m.ndim != 1 or extra < 0 or extra % 2:
        raise ValueError(f"{offset_path.name}: {offset_m.shape} values cannot hold "
                         f"{geometry.num_real_domains} real domains between equal buffers")
    real_m = offset_m[extra // 2:extra // 2 + geometry.num_real_domains]

    return pad_offset_ring(real_m, geometry.num_buffer_domains)


def island_offset_tilts(offset, geometry):
    """Local shoreline tilts BRIE will read from an offset array, in degrees.

    Reproduces `brie.py:820`, `theta = atan2(diff(x_s), dy)`, including the
    periodic wrap, so a run can report the angles it is about to impose rather
    than leaving them to be discovered in the output.

    Args:
        offset: The padded array passed to Cascade, meters.
        geometry: DomainGeometry.

    Returns:
        A dict with island_max_deg, buffer_max_deg, seam_deg and unstable.
    """
    theta = np.degrees(np.arctan2(np.diff(np.r_[offset, offset[0]]),
                                  geometry.domain_spacing_m))
    lo, hi = geometry.start_real_index, geometry.end_real_index
    island = float(np.abs(theta[lo:hi - 1]).max())
    buffer_max = float(np.abs(np.r_[theta[:lo], theta[hi - 1:]]).max())
    return {"island_max_deg": island, "buffer_max_deg": buffer_max,
            "seam_deg": float(theta[-1]),
            # Above this angle BRIE's (1.2 sin^2 - cos^2) changes sign: the shoreline is anti-diffusive
            "unstable": bool(max(island, buffer_max) > 42.0)}


def load_storm_series(storm_path):
    """Loads a Barrier3D storm series into a DataFrame.

    Args:
        storm_path: Path to the storm .npy file.

    Returns:
        A DataFrame with the raw columns plus Rhigh_m and Rlow_m in meters.

    Raises:
        ValueError: If the file does not have the expected column count.
    """
    storms = np.load(storm_path)
    if storms.ndim != 2 or storms.shape[1] != len(STORM_COLUMNS):
        raise ValueError(f"{storm_path.name}: expected "
                         f"(n, {len(STORM_COLUMNS)}), got {storms.shape}")

    series = pd.DataFrame(storms, columns=STORM_COLUMNS)
    series["Rhigh_m"] = series["Rhigh"] * DAM_TO_M
    series["Rlow_m"] = series["Rlow"] * DAM_TO_M
    return series


def build_background_erosion(be_rates, geometry):
    """Expands sparse per-GIS background-erosion rates onto the padded array.

    Args:
        be_rates: Mapping of GIS domain ID to rate in m/yr. Domains absent
            from the mapping get 0.0.
        geometry: DomainGeometry describing the padded array.

    Returns:
        A list of geometry.total_domains rates, ready to pass to Cascade().

    Raises:
        ValueError: If a GIS ID falls outside the padded array.
    """
    rates = [0.0] * geometry.total_domains
    for gis_id, rate in be_rates.items():
        pad_index = geometry.gis_to_pad(gis_id)
        if not 0 <= pad_index < geometry.total_domains:
            raise ValueError(f"GIS {gis_id} -> pad index {pad_index}, outside "
                             f"0-{geometry.total_domains - 1}")
        rates[pad_index] = float(rate)
    return rates


# Groin diagnostics

def groin_trapping_schedule(strength_history, start_year, end_year):
    """The groin's strength for every model year of a period.

    Reads the strength history the GroinManager is built with, so it can be
    reported before the Cascade (and its GroinManager) exists.

    Args:
        strength_history: (from_year, strength) pairs, as passed to
            Cascade(groin_strength_history=...).
        start_year: First model year.
        end_year: Last model year, exclusive.

    Returns:
        A (years, strength) tuple of 1-D arrays.
    """
    years = np.arange(start_year, end_year)
    history = sorted((int(year), float(strength)) for year, strength in strength_history)
    m_eff = np.array([strength_in_year(history, int(y)) for y in years])
    return years, m_eff


def measure_groin_extent(shoreline_m, baseline_m, geometry, updrift_gis,
                         downdrift_gis, threshold_frac):
    """Alongshore extent of the groin's effect, from a paired baseline run.

    The effect is this run's final shoreline minus the no-groin baseline's,
    sign-flipped so positive means seaward of the baseline. Extent is the
    contiguous run of domains, outward from the groin, where the effect holds
    at or above `threshold_frac` of its own peak magnitude.

    Args:
        shoreline_m: [time x domain] matrix from this run.
        baseline_m: [time x domain] matrix from the no-groin run.
        geometry: DomainGeometry describing the padded array.
        updrift_gis, downdrift_gis: The groin's flanking domains.
        threshold_frac: Fraction of the peak effect defining the edge.

    Returns:
        A dict with effect (padded array, m), peak_m, threshold_m, and the
        updrift/downdrift extents in domains and meters.
    """
    effect = -(np.asarray(shoreline_m)[-1] - np.asarray(baseline_m)[-1])
    peak = float(np.nanmax(np.abs(effect))) if effect.size else 0.0
    threshold = threshold_frac * peak

    def span(start_gis, step):
        # A zero peak means identical runs; stop, or the walk reports the whole island as fillet
        if not np.isfinite(peak) or peak <= 0.0:
            return 0
        count, gis = 0, start_gis
        while geometry.first_gis_id <= gis <= geometry.last_gis_id:
            value = effect[geometry.gis_to_pad(gis)]
            if not np.isfinite(value) or abs(value) < threshold:
                break
            count += 1
            gis += step
        return count

    up = span(updrift_gis, +1)
    down = span(downdrift_gis, -1)
    return dict(
        effect=effect, peak_m=peak, threshold_m=threshold,
        updrift_domains=up, updrift_m=up * geometry.domain_spacing_m,
        downdrift_domains=down, downdrift_m=down * geometry.domain_spacing_m,
    )


# CoastSat targets and the surveyed end position

def build_target_table(cs, lowess_config, geometry, window):
    """Per-domain target rate, labelled with where each value came from.

    The target is not one curve: GIS 1..skip_southern_domains are raw
    per-domain means (LOWESS is suppressed there), and the rest is the
    LOWESS-smoothed reference window. Every row records which.

    Args:
        cs: One entry from build_coastsat_series.
        lowess_config: LowessConfig used to build it.
        geometry: DomainGeometry describing the real-domain span.
        window: Reference window width, in domains.

    Returns:
        A DataFrame with gis_domain, target_lrr_m_yr, source, n_transects.

    Raises:
        ValueError: If `window` was not computed for this dataset.
    """
    match = [w for w in cs["windows"] if w["window"] == window]
    if not match:
        raise ValueError(
            f"window {window} not in {[w['window'] for w in cs['windows']]}")
    smoothed = dict(zip(match[0]["gis_x"], match[0]["smoothed"]))

    skip = lowess_config.skip_southern_domains
    raw_x, raw_y = compute_domain_means(
        cs["transect_domains"], cs["transect_rates"],
        geometry.first_gis_id, skip)
    raw = dict(zip(raw_x, raw_y))
    counts = pd.Series(cs["transect_domains"]).value_counts()

    rows = []
    for gis in range(geometry.first_gis_id, geometry.last_gis_id + 1):
        if gis <= skip:
            value, source = raw.get(gis, np.nan), f"raw mean (D1-{skip})"
        else:
            value, source = smoothed.get(gis, np.nan), f"LOWESS {window}-dom"
        rows.append(dict(gis_domain=gis, target_lrr_m_yr=value, source=source,
                         n_transects=int(counts.get(gis, 0))))
    return pd.DataFrame(rows)


def groin_differential(cs, updrift_gis, downdrift_gis):
    """Observed updrift-minus-downdrift mean LRR for one CoastSat period.

    The observational check on the dipole section 7 imposes: a positive
    differential means the updrift domain is retreating more slowly (or
    advancing faster) than the downdrift one, which is the signature a
    functioning groin should leave.

    Args:
        cs: One entry from build_coastsat_series.
        updrift_gis: GIS domain on the updrift side.
        downdrift_gis: GIS domain on the downdrift side.

    Returns:
        A dict of label, updrift, downdrift, differential, and per-domain
        transect counts. Rates are NaN where a domain has no transects.
    """
    lo, hi = min(updrift_gis, downdrift_gis), max(updrift_gis, downdrift_gis)
    gis_x, means = compute_domain_means(
        cs["transect_domains"], cs["transect_rates"], lo, hi)
    by_domain = dict(zip(gis_x, means))
    counts = pd.Series(cs["transect_domains"]).value_counts()
    up = by_domain.get(updrift_gis, np.nan)
    down = by_domain.get(downdrift_gis, np.nan)
    return dict(
        label=cs["label"], period_start=cs["period_start"],
        active=cs["active"], updrift=up, downdrift=down,
        differential=up - down,
        n_updrift=int(counts.get(updrift_gis, 0)),
        n_downdrift=int(counts.get(downdrift_gis, 0)),
    )


def load_absolute_dune_distance(year, geometry, raw_dir,
                                columns=RAW_OFFSET_COLUMNS):
    """Mean distance from the offshore datum to the dune line, per GIS domain.

    The absolute quantity the padded offset files are built from, BEFORE
    step2_raw_offsets_to_island_offset.py subtracts that year's own minimum. Absolute
    distances share a fixed datum across years, so differencing two of them is
    a real shoreline change; differencing the padded files is not.

    One row per transect (`LineID`) is kept before averaging, mirroring
    step2_raw_offsets_to_island_offset.py:108-113, so a transect sampled at many points does
    not outweigh one sampled at few.

    Args:
        year: Period year (a start or an end). The file read is
            <raw_dir>/<vintage>_duneline_offset_raw.csv, where the vintage
            is hat_topo_version.DUNE_LINE_FOR_YEAR[year] -- the imagery
            year of the digitised line that stands for this period year
            (1996 reads the 1997 line). Since 2026-09-15; before that a
            period year with no line of its own read a copy filed under
            its name.
        geometry: DomainGeometry supplying the real-domain GIS range.
        raw_dir: Directory holding the raw per-vintage CSVs.
        columns: Mapping with "domain", "distance" and "transect" keys.

    Returns:
        1-D array of length geometry.num_real_domains, in meters, increasing
        LANDWARD, indexed by GIS domain. NaN where a domain has no transects.

    Raises:
        FileNotFoundError: If that year has no raw file.
        KeyError: If an expected column is missing.
    """
    path = Path(raw_dir) / f"{dune_line_for_year(year)}_duneline_offset_raw.csv"
    raw = pd.read_csv(path)
    # An extended geometry reads its extra domains from raw_offsets/ext/, only when it needs them
    from site_layer.hat_extension_domains import SURVEYED_GIS
    if (geometry.first_gis_id < SURVEYED_GIS[0]
            or geometry.last_gis_id > SURVEYED_GIS[1]):
        ext = Path(raw_dir) / "ext" / (path.stem + "_ext.csv")
        if ext.is_file():
            raw = pd.concat([raw, pd.read_csv(ext)], ignore_index=True)
    missing = [c for c in columns.values() if c not in raw.columns]
    if missing:
        raise KeyError(f"{path.name}: missing column(s) {missing}; "
                       f"have {list(raw.columns)[:12]}...")

    per_transect = raw.drop_duplicates(
        subset=[columns["domain"], columns["transect"]])
    means = per_transect.groupby(columns["domain"])[columns["distance"]].mean()

    gis_ids = np.arange(geometry.first_gis_id, geometry.last_gis_id + 1)
    return means.reindex(gis_ids).to_numpy(dtype=float)


def build_shoreline_target(model_year0_m, start_year, end_year, geometry,
                           raw_dir):
    """Surveyed end-year shoreline position, in the model's own x_s frame.

    Takes the model's year-0 position and adds the OBSERVED start->end change,
    so the two share a base and the gap between them is the model's misfit.
    Returns positions rather than a change because that is what
    make_shoreline_gif's `target_m` expects.

    Args:
        model_year0_m: shoreline_m[0], the run's year-0 position (raw x_s_TS
            convention, meters, increasing landward), one value per PADDED
            domain.
        start_year: Run start year; must have a raw offset file.
        end_year: Run end year; returns None if it has no raw offset file.
        geometry: DomainGeometry.

    Returns:
        (target_m, observed_change_m):
            target_m: padded array of target positions, NaN in the buffers.
            observed_change_m: real-domain change, + = landward.
        Both None if the end year was never surveyed.
    """
    end_vintage = dune_line_for_year(end_year, strict=False)
    if end_vintage is None or not (
            Path(raw_dir) / f"{end_vintage}_duneline_offset_raw.csv").exists():
        return None, None

    start_dist = load_absolute_dune_distance(start_year, geometry, raw_dir)
    end_dist = load_absolute_dune_distance(end_year, geometry, raw_dir)
    observed_change_m = end_dist - start_dist   # + = landward, as x_s_TS is

    target_m = np.full(geometry.total_domains, np.nan)
    real = slice(geometry.start_real_index, geometry.end_real_index)
    target_m[real] = np.asarray(model_year0_m)[real] + observed_change_m
    return target_m, observed_change_m


def build_coastsat_target(model_year0_m, cs_series, lowess_config, geometry,
                          window, span_years):
    """CoastSat end-year shoreline position, in the model's own x_s frame.

    The run's scoring target (build_target_table: LOWESS, GIS 1..skip raw)
    times the run's span, added to the model's year-0 position, so the gap
    between it and the run is the misfit the skill numbers grade. Same
    return shape as build_shoreline_target.

    Args:
        model_year0_m: shoreline_m[0], the run's year-0 position (raw x_s_TS
            convention, meters, increasing landward), one value per PADDED
            domain.
        cs_series: build_coastsat_series output; its active entry is used.
        lowess_config: LowessConfig the series was built with.
        geometry: DomainGeometry.
        window: Reference LOWESS window, in domains.
        span_years: Years the LRR is projected over (end - start).

    Returns:
        (target_m, observed_change_m):
            target_m: padded array of target positions, NaN in the buffers.
            observed_change_m: real-domain change, + = landward.
        Both None if no CoastSat window is active for the run.
    """
    cs = next((c for c in cs_series if c["active"]), None)
    if cs is None:
        return None, None
    geometry = geometry.for_total(len(model_year0_m))     # the run's own buffers
    table = build_target_table(cs, lowess_config, geometry, window)
    # CoastSat LRR is + seaward; x_s_TS is + landward
    observed_change_m = -table["target_lrr_m_yr"].to_numpy(dtype=float) * span_years

    target_m = np.full(geometry.total_domains, np.nan)
    real = slice(geometry.start_real_index, geometry.end_real_index)
    target_m[real] = np.asarray(model_year0_m)[real] + observed_change_m
    return target_m, observed_change_m


# Run identity

def scenario_run_name(switches, stem, **overrides):
    """Run name for a variant of the current scenario.

    Rebuilds the name from the same switch tokens section 7.5 used, with named
    switches overridden. Built from the token list rather than by editing the
    name string, so flipping "groin" cannot accidentally match inside "nogroin".

    Args:
        switches: SCENARIO_SWITCHES, as (label, value, token) triples.
        stem: RUN_NAME_STEM, the period prefix.
        **overrides: label -> replacement token. A token of None or "" drops
            that switch from the name, matching how 7.5 omits default states.

    Returns:
        The run name for that variant.

    Raises:
        KeyError: If an override names a switch that does not exist -- a typo
            would otherwise silently produce the unmodified name.
    """
    labels = {label for label, _, _ in switches}
    unknown = set(overrides) - labels
    if unknown:
        raise KeyError(f"no such switch: {sorted(unknown)}; have {sorted(labels)}")
    tokens = [overrides.get(label, token) for label, _, token in switches]
    return f"{stem}_{'_'.join(t for t in tokens if t)}"


# Sensitivity name tokens

# Forcing tokens: emitted only off the calibration default, so a sensitivity cell never takes the matrix name

# Field name -> its abbreviation in the run name
_WAVE_TOKEN_FIELDS = (
    ("hs", "Hs"),
    ("wave_period_s", "Tp"),
    ("wave_asymmetry", "asym"),
    ("wave_angle_high_fraction", "ahf"),
)


def _number_token(value):
    """A number, spelled so it can live in a directory name.

    "." becomes "p" and a leading "-" becomes "m", because a name is split on
    "_" and read by eye: 1.2 -> "1p2", 8.0 -> "8". %g drops the trailing zero
    so 8.0 and 8 produce one token, not two names for one model.
    """
    return f"{float(value):g}".replace(".", "p").replace("-", "m")


def wave_climate_token(values, defaults):
    """The run-name token for a wave climate, or None if it is the default one.

    Args:
        values: field name -> value this run is using, for the four fields in
            _WAVE_TOKEN_FIELDS.
        defaults: the same keys -> the calibration default, from
            HAT_hindcast_config.field_default.

    Returns:
        e.g. "waveHs1p2", or "waveHs1p2Tp10" if two moved, or None when every
        value is at its default.
    """
    moved = [f"{abbrev}{_number_token(values[field])}"
             for field, abbrev in _WAVE_TOKEN_FIELDS
             if float(values[field]) != float(defaults[field])]
    return "wave" + "".join(moved) if moved else None


def relocation_setback_token(value, default):
    """The run-name token for the relocation target, or None if default.

    Spelled `rset`, not `reloc`: `reloc` is already the token for whether the
    historical 1989/1999 events fire at all, and the two are independent -- a
    run can have the events off and still relocate emergently.

    Args:
        value: relocation_setback_m for this run; None means "each domain
            relocates to its own measured offset".
        default: the calibration value, from field_default.

    Returns:
        e.g. "rset40", or "rsetmeasured" for the None case, or None when the
        value is the default.
    """
    if value == default:
        return None
    return "rsetmeasured" if value is None else f"rset{_number_token(value)}"


# Build and run

# Build and run are split so the caller holds a built, unstepped model; run_years counts transitions

def build_cascade(
    run_years, name, storm_file, alongshore_section_count, num_cores,
    rmin, rmax, elevation_file, dune_file,
    dune_design_elevation, dune_minimum_elevation,
    road_ele, road_width, road_setback,
    overwash_filter, overwash_to_dune,
    nourishment_volume, background_erosion,
    roadway_management_on, beach_dune_manager_on,
    sea_level_rise_rate, sea_level_constant,
    sandbag_management_on, sandbag_elevation,
    enable_shoreline_offset, shoreline_offset,
    wave_height, wave_period, wave_asymmetry, wave_angle_high_fraction,
    berm_elevation, MHW, data_base, parameter_file,
    relocation_setback_m=None, beta=0.04, road_dune_rebuild_trigger_m=20.0,
    village_dune_cap_navd88_m=None, village_dune_migration_until_nourished=True,
    groin_module=False, groin_updrift_pad=None, groin_downdrift_pad=None,
    groin_strength_history=None, groin_start_year=1,
    groin_spread_weights=(1.0, 0.0, 0.0),
    groin_mode="drift", groin_barrier_length_m=400.0, groin_barrier_ramp_m=300.0, groin_barrier_faces=1, groin_barrier_trap=True,
    groin_trap_weights=(1.0, 0.0, 0.0), groin_sand_fix=False, groin_face_block=0.0,
    dune_collision_module=False, dune_collision_toe_elevation=None, dune_collision_cs=None,
    dune_collision_rows="proportional",
):
    """Constructs a Cascade, with its GroinManager if groin_module and its
    DuneCollisionManagers if dune_collision_module, without stepping it.

    Separate from run_cascade_simulation so section 11 can inspect the model
    before any time step runs: BRIE's diffusivity and the shoreface depth are
    only meaningful as initial conditions, and the fillet prediction they feed
    is only a prediction if it is printed before the run.

    Args:
        run_years: Annual transitions the run will simulate. The model is built
            with time_step_count = run_years + 1, giving run_years + 1 annual
            states. See the section 10 comment on why this is not run_years.
        name: Run name, passed to Cascade.
        storm_file, elevation_file, dune_file: Barrier3D input paths.
        alongshore_section_count: Padded domain count.
        num_cores: Cores for the parallel Barrier3D step.
        rmin, rmax: Dune growth rate bounds, per domain.
        dune_design_elevation: Rebuild target, m MHW. roadway_manager raises
            this to berm + 1.0 m on the first step if it is lower.
        dune_minimum_elevation: Rebuild trigger, m MHW. roadway_manager raises
            this to berm + 0.3 m on the first step if it is lower.
        road_ele, road_width, road_setback: Padded roadway forcing.
        overwash_filter, overwash_to_dune: beach_dune_manager forcing.
        nourishment_volume: Per-domain init volume. Every scheduled year
            overwrites it via the schedule; see section 6.
        background_erosion: Padded source/sink rates.
        roadway_management_on, beach_dune_manager_on: Per-domain module flags.
        sea_level_rise_rate, sea_level_constant: RSLR forcing.
        sandbag_management_on, sandbag_elevation: Sandbag forcing.
        enable_shoreline_offset, shoreline_offset: Island orientation, in
            METRES: brie_coupler.offset_shoreline adds it to brie.x_s with
            no conversion (build_island_offset).
        wave_height, wave_period, wave_asymmetry, wave_angle_high_fraction:
            Wave climate. wave_height also sets BRIE's shoreface depth,
            d_sf = 8.9 * Hs (brie.py:270).
        berm_elevation, MHW: Barrier3D datums.
        beta: Beach slope. CASCADE writes it into the parameter yaml;
            it sets the managed domains' starting beach width.
        data_base: Datadir handed to Cascade -- the directory the
            parameter file and the padded input files are resolved
            against.
        parameter_file: Barrier3D parameter yaml name, resolved by
            CASCADE inside data_base.
        groin_module: Whether Cascade builds its GroinManager.
        groin_updrift_pad, groin_downdrift_pad: Padded indices of the two
            domains sharing the groin face.
        groin_strength_history: (from_year, strength) pairs, calendar years.
        groin_start_year: Calendar year of the first update, so the
            GroinManager counts in the same years as the history.
        groin_spread_weights: Shares of the updrift pad's loss across the
            face kept on it and moved to the two pads beyond it.
        groin_mode, groin_barrier_length_m, groin_barrier_ramp_m: "drift" or
            "barrier" (blocks BRIE's diffusion across the face; cascade.groin).
        dune_collision_module: Whether Cascade builds its DuneCollisionManagers
            (collision-regime dune erosion, storm by storm; cascade/dune_collision.py).
        dune_collision_toe_elevation: Per padded domain, the dune toe per dune
            cell, m MHW; None leaves the domain out.
        dune_collision_cs: Larson et al. (2004) impact coefficient.
        dune_collision_rows: Which dune rows lose the eroded volume: "proportional"
            (default), "front", "equal" or "lateral" (cascade/dune_collision.py).
        road_dune_rebuild_trigger_m: obx-cascade's
            dune_mgmt_road_setback_trigger: where the road sits farther than
            this behind the dune, RoadwayManager leaves the dunes to
            Barrier3D's natural growth instead of rebuilding them. 20 m is
            obx-cascade's default.
        village_dune_migration_until_nourished: Village dune lines migrate
            with the shoreline until their domain is first nourished, then
            CASCADE's fixed line (cascade_pipeline/village_migration.py).
            False keeps CASCADE's fixed village dune line throughout (the
            behaviour of every run before 2026-11-12).
        village_dune_cap_navd88_m: The beach/dune manager's dune cap, m
            NAVD88, which it clips the whole village dune cell to every
            year. None keeps obx-cascade's 4 m above the berm (Nags Head).
        relocation_setback_m: Standard distance behind the dune line, in
            metres, that a relocated roadway is rebuilt at. None leaves every
            domain relocating to its own measured setback, which is CASCADE's
            built-in behaviour. See the block below for why the two are
            separable and why they were not.

    Returns:
        The constructed Cascade, before any update().
    """
    cascade = Cascade(
        data_base,
        name,
        storm_file=storm_file,
        elevation_file=elevation_file,
        dune_file=dune_file,
        parameter_file=parameter_file,

        berm_elevation=berm_elevation,
        MHW=MHW,
        beta=beta,

        wave_height=wave_height,
        wave_period=wave_period,
        wave_asymmetry=wave_asymmetry,
        wave_angle_high_fraction=wave_angle_high_fraction,

        sea_level_rise_rate=sea_level_rise_rate,
        sea_level_rise_constant=sea_level_constant,

        background_erosion=background_erosion,
        alongshore_section_count=alongshore_section_count,

        # run_years transitions need run_years + 1 states (TMAX is set from this)
        time_step_count=run_years + 1,

        min_dune_growth_rate=rmin,
        max_dune_growth_rate=rmax,
        num_cores=num_cores,

        roadway_management_module=roadway_management_on,
        beach_nourishment_module=beach_dune_manager_on,
        sandbag_management_on=sandbag_management_on,
        alongshore_transport_module=True,
        community_economics_module=False,
        # obx-cascade turns its Outwasher (forced bay-side surge) on by default; the Hatteras model never had it
        outwash_module=False,

        road_ele=road_ele,
        road_width=road_width,
        road_setback=road_setback,
        road_relocation_setback=relocation_setback_m,
        dune_mgmt_road_setback_trigger=road_dune_rebuild_trigger_m,


        dune_design_elevation=dune_design_elevation,
        dune_minimum_elevation=dune_minimum_elevation,
        sandbag_elevation=sandbag_elevation,

        overwash_filter=overwash_filter,
        overwash_to_dune=overwash_to_dune,

        enable_shoreline_offset=enable_shoreline_offset,
        shoreline_offset=shoreline_offset,

        nourishment_volume=nourishment_volume,
        nourishment_interval=None,

        groin_module=groin_module,
        groin_updrift_pad=groin_updrift_pad,
        groin_downdrift_pad=groin_downdrift_pad,
        groin_strength_history=groin_strength_history,
        groin_start_year=groin_start_year,
        groin_spread_weights=groin_spread_weights,
        groin_mode=groin_mode,
        groin_barrier_length_m=groin_barrier_length_m,
        groin_barrier_ramp_m=groin_barrier_ramp_m,
        groin_barrier_faces=groin_barrier_faces,
        groin_barrier_trap=groin_barrier_trap,
        groin_trap_weights=groin_trap_weights,
        groin_sand_fix=groin_sand_fix,
        groin_face_block=groin_face_block,

        dune_collision_module=dune_collision_module,
        dune_collision_toe_elevation=dune_collision_toe_elevation,
        dune_collision_cs=dune_collision_cs,
        dune_collision_rows=dune_collision_rows,
    )

    # The cap is set in BeachDuneManager.__init__, not an argument, so it goes onto each manager here
    if village_dune_cap_navd88_m is not None:
        for manager in cascade.nourishments:
            manager._artificial_maximum_dune_height = village_dune_cap_navd88_m - berm_elevation

    # Village dune lines follow the shoreline until the first nourishment (cascade_pipeline/village_migration.py;
    # the default since 2026-11-12, the lidar's 1996-2009 dune lines moving with the shoreline in the villages too)
    if village_dune_migration_until_nourished:
        from cascade_pipeline.village_migration import migrate_until_nourished
        migrate_until_nourished(cascade)

    # The relocation target is an argument (road_relocation_setback); None relocates to the measured offset

    return cascade


def run_cascade_simulation(
    cascade, run_years, name, run_dir, start_year, geometry,
    alongshore_section_count,
    historical_road_events=(), relocations_enabled=True, setback_check=None,
    nourishment_schedule=None, progress=None,
    save_model_state=True, dune_events=(),
):
    """Steps a built Cascade through its period and writes the run artifacts.

    Args:
        cascade: A Cascade from build_cascade, not yet stepped.
        run_years: Annual transitions to simulate; the loop runs exactly this
            many updates.
        name: Run name, used for output filenames.
        run_dir: Directory for the saved model and logs.
        start_year: Calendar year of the run's first state.
        geometry: DomainGeometry, for GIS <-> pad translation.
        alongshore_section_count: Padded domain count.
        historical_road_events: RelocationEvent / BridgeEvent sequence.
        relocations_enabled: Global toggle for relocation events.
        setback_check: {gis: measured_setback_m} reported beside relocations.
        nourishment_schedule: A NourishmentSchedule, or None for no fills.
        progress: Optional tqdm-like object with update() and write().
            When given, the year counter advances the bar and every event
            message is written through it, so the messages scroll above a
            live bar instead of shredding it. None falls back to a plain
            carriage-return counter, so callers without tqdm still work.
        save_model_state: Whether to write the ~160 MB model pickle.
            The caller passes RUN_CONFIG.save_model_state; everything
            else is written either way.
        dune_events: DuneRelocationEvent / DuneLoweringEvent /
            InteriorRidgeEvent sequence (prescribed dune changes around a
            relocated road); () for none. Applied after the year's road
            events, before its storms.

    Returns:
        The same Cascade, after the run.
    """
    nourishment_log = []
    dune_banked = {}       # pad -> (gis, beach width before a dune move): the moved dunes' banked beach
    # One emitter for everything the loop says: tqdm's write, or print
    emit = progress.write if progress is not None else print

    for time_step in range(run_years):
        current_year = start_year + time_step

        # Historical beach nourishment

        # The schedule rewrites nourish_now and nourishment_volume in full every year
        if nourishment_schedule is not None:
            applied = nourishment_schedule.apply_to_cascade(
                cascade, current_year)
            if applied:
                print(f"\n  -> nourishment {current_year}:")
                for _row in applied:
                    print(f"       GIS {_row['gis']:>3} (pad {_row['pad']:>3})  "
                          f"{_row['volume_m3_per_m']:.1f} m^3/m")
                    nourishment_log.append(dict(
                        run_name=name, time_step=time_step, **_row))
        else:
            cascade.nourish_now = np.zeros(alongshore_section_count)

        # Historical roadway events
        for _event in historical_road_events or ():
            if current_year != _event.year:
                continue
            rows = roadway_module.apply_historical_event(
                cascade, _event, geometry,
                relocations_enabled=relocations_enabled,
                setback_check=setback_check)
            if not rows:
                print(f"\n  -> {current_year} event skipped: {_event.note}")
                continue
            print(f"\n  -> {current_year}: {_event.note}")
            for _row in rows:
                if _row["kind"] == "bridge":
                    emit(f"       GIS {_row['gis']:>3} (pad {_row['pad']:>3})  "
                         f"roadway management OFF")
                    continue
                _chk = (f" | 2004 measured {_row['check_m']:.0f} m"
                        if _row["check_m"] is not None else "")
                emit(f"       GIS {_row['gis']:>3} (pad {_row['pad']:>3})  "
                     f"setback {_row['old_setback_m']:.1f} + "
                     f"{_row['displacement_m']:.0f} -> "
                     f"{_row['new_setback_m']:.1f} m{_chk}")
                for _warn in _row["warnings"]:
                    emit(f"                   [warn] {_warn}")
                if _row["warnings"]:
                    emit(f"                   -> applied anyway "
                         f"(prescribed historical event)")

        # Dune lines moved with a relocated road (management action, 2026-12-07)
        for _event in dune_events or ():
            if current_year != _event.year:
                continue
            emit(f"\n  -> {current_year}: {_event.note}")
            if isinstance(_event, roadway_module.DuneLoweringEvent):
                for _row in roadway_module.apply_dune_lowering(cascade, _event, geometry):
                    emit(f"       GIS {_row['gis']:>3} (pad {_row['pad']:>3})  {_row['cells']} dune cells lowered, "
                         f"crest {_row['crest_before_m']:.2f} -> {_row['crest_after_m']:.2f} m MHW")
                continue
            if isinstance(_event, roadway_module.RoadRidgeEvent):
                for _row in roadway_module.apply_road_ridge(cascade, _event, geometry):
                    emit(f"       GIS {_row['gis']:>3} (pad {_row['pad']:>3})  road ridge: interior rows {_row['lo']}-"
                         f"{_row['hi']} (setback {_row['setback_m']:g} m) raised from median {_row['before_m']:.2f} "
                         f"to {_row['crest_m']:.2f} m MHW")
                continue
            if isinstance(_event, roadway_module.InteriorRidgeEvent):
                for _row in roadway_module.apply_interior_ridge(cascade, _event, geometry):
                    emit(f"       GIS {_row['gis']:>3} (pad {_row['pad']:>3})  ridge: {_row['cells']} interior cells "
                         f"raised, crest {_row['crest_m']:.2f} m MHW ({_row['skipped']} cells at/behind the road or "
                         f"off the grid skipped; road row {_row['road_row']}, {_row['shift']} rows migrated)")
                continue
            for _row in roadway_module.apply_dune_relocation(cascade, _event, geometry, dune_banked):
                if _row["rows"]:
                    emit(f"       GIS {_row['gis']:>3} (pad {_row['pad']:>3})  dune {_row['rows'] * 10} m "
                         f"landward ({_row['migrated']} rows migrated since the start), crest "
                         f"{_row['crest_before_m']:.2f} -> {_row['crest_after_m']:.2f} m MHW, setback "
                         f"{_row['setback_before_m']:.0f} -> {_row['setback_after_m']:.0f} m, beach "
                         f"{_row['beach_before_m']:.0f} -> {_row['beach_after_m']:.0f} m")
                for _warn in _row["warnings"]:
                    emit(f"       GIS {_row['gis']:>3}  [warn] {_warn}")

        cascade.update()

        for _row in roadway_module.update_banked_beaches(cascade, dune_banked):
            emit(f"\n  -> {current_year}: GIS {_row['gis']:>3} (pad {_row['pad']:>3})  moved dune's banked beach "
                 f"eroded (width {_row['beach_m']:.1f} m); native dune migration resumes")

        # One manager per domain on obx-cascade: a drowned road's domain goes to BeachDuneManager, so later fills land
        for _row in nourishment_module.hand_drowned_roads_to_beach_dune(cascade, geometry):
            emit(f"\n  -> {current_year}: GIS {_row['gis']:>3} (pad {_row['pad']:>3})  "
                 f"road drowned; beach/dune manager takes over")

        if progress is not None:
            progress.update(1)
        else:
            print(f"\rYear {time_step + 1}/{run_years}", end="", flush=True)

        if getattr(cascade, "b3d_break", False):
            print(f"\nModel stopped at year {time_step + 1} (b3d_break)")
            break

    # Did the run do what it was configured to do?
    _states = len(cascade.barrier3d[0].x_s_TS)
    if _states != run_years + 1:
        print(f"\n  NOTE: {_states} annual states for {run_years} run_years "
              f"(expected {run_years + 1}) -- the run ended early")
    if cascade.groin is not None and len(cascade.groin.record) == 0:
        print("\n" + "!" * 74)
        print("WARNING: the GroinManager was never updated, so this run is")
        print("identical to a no-groin run despite GROIN_ENABLED being True.")
        print("!" * 74)

    # Artifacts
    os.makedirs(run_dir, exist_ok=True)
    # The ~160 MB model state is optional; every other output is written regardless
    if save_model_state:
        cascade.save(run_dir)
        print(f"\n  saved: {run_dir}")
    else:
        print(f"\n  model state NOT saved (HAT_SAVE_MODEL_STATE=false)")

    if nourishment_log:
        _bn_csv = str(write_path(run_dir, "nourishment_csv", name))
        pd.DataFrame(nourishment_log).to_csv(_bn_csv, index=False)
        print(f"  nourishment log ({len(nourishment_log)} events): {_bn_csv}")

    if cascade.groin is not None and cascade.groin.record:
        _groin_csv = str(write_path(run_dir, "groin_csv", name))
        pd.DataFrame(cascade.groin.diagnostics_frame()).to_csv(
            _groin_csv, index=False)
        print(f"  groin diagnostics ({len(cascade.groin.record)} yrs): "
              f"{_groin_csv}")

    return cascade


def brie_r_ipl(cascade, theta_deg=0.0):
    """BRIE's diffusion number at the freshly built model's initial state.

    Reproduces `brie.py:1294`, which computes r_ipl as a local variable inside
    update() and never stores it:

        r_ipl = coast_diff[clip(round(90 - theta))] * dt / 2 / dy**2

    `_coast_diff` is the wave-climate-averaged shoreline diffusivity, built once
    in BRIE's __init__ and deleted by its finalize(). Nothing in CASCADE calls
    finalize, but the angle-dependent index changes as the shoreline evolves, so
    this is only the initial-condition value.

    Args:
        cascade: A built Cascade.
        theta_deg: Shoreline angle to evaluate at. 0 is shore-normal, the
            reference used for the fillet scaling.

    Returns:
        The dimensionless diffusion number.
    """
    brie = cascade._brie_coupler._brie
    index = int(np.clip(round(90 - theta_deg), 1, brie._wave_climl))
    return float(brie._coast_diff[index] * brie._dt / 2.0 / brie._dy ** 2)
