"""
Roadway forcing for a CASCADE run: setbacks, elevations, events, drowning.

    from cascade_pipeline import roadway

Prepared before the run and checked against the interior it is spent on; setbacks in
metres, road elevation in metres MHW. Details: scripts/cascade_pipeline/README.md.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-09-14
"""

import dataclasses

import numpy as np


@dataclasses.dataclass(frozen=True)
class RoadwayConfig:
    """Unit and threshold settings matching CASCADE's roadway_manager.

    Attributes:
        road_width_m: Roadway width in meters, as passed to Cascade.
        cell_size_m: Grid cell size in meters (Barrier3D's dx/dy).
        dam_to_m: Decameters-to-meters factor for the stored arrays.
        drown_threshold_m: Elevation at or below which a cell counts as water.
            roadway_manager passes 0 and calls it "m MSL", but compares it
            against MHW-relative elevations, so it is effectively 0 m MHW.
        percent_water: Fraction of flanking cells that may be water before the
            road drowns (roadway_manager's percent_water_cells_touching_road).
        sea_level_dam: Barrier3D's SL. Fixed at 0 in the Lagrangian frame --
            sea-level rise lowers the domain rather than raising SL.
        elevation_fallback_m: road_ele for domains with no measured value.
    """

    road_width_m: float = 20.0
    cell_size_m: float = 10.0
    dam_to_m: float = 10.0
    drown_threshold_m: float = 0.0
    percent_water: float = 0.2
    sea_level_dam: float = 0.0
    elevation_fallback_m: float = 1.45


DEFAULT_ROADWAY = RoadwayConfig()


@dataclasses.dataclass(frozen=True)
class RelocationEvent:
    """A historical roadway relocation, as a DISPLACEMENT.

    The road is moved landward by a measured distance; the resulting setback is
    that displacement added to whatever setback the model is carrying at the
    time. It is deliberately not an absolute setback: an absolute value
    referenced to an older dune line double-counts the shoreline retreat
    between that line and the topography's own dune line, which is what put
    NC-12 into the sound in earlier versions of this pipeline.

    Attributes:
        year: Calendar year the relocation happened.
        displacement_m: Landward displacement per GIS domain, in meters.
        note: Human-readable description for run metadata.
        enabled: Whether to apply this event.
    """

    year: int
    displacement_m: dict
    note: str = ""
    enabled: bool = True


@dataclasses.dataclass(frozen=True)
class BridgeEvent:
    """A bridge or alternate route replacing the road surface.

    Roadway management stops for the listed domains from this year on, with no
    setback change -- the road is gone, not moved.

    Attributes:
        year: Calendar year the bridge opened.
        gis_domains: GIS domains whose road is removed.
        note: Human-readable description for run metadata.
        enabled: Whether to apply this event.
    """

    year: int
    gis_domains: tuple
    note: str = ""
    enabled: bool = True


@dataclasses.dataclass(frozen=True)
class DuneRelocationEvent:
    """A primary dune line rebuilt landward beside a relocated road: a management action.

    Applied at the start of `year`, before that year's storms (as the road events). For each
    domain the model's two dune rows move landward to a measured new dune line; the interior
    rows between the old and new dune are removed and their width banked as beach (the
    shoreline does not move); both dune rows take the new dune's measured heights; the road
    setback, measured from the dune line, is cut by the same distance so the road stays where
    it is. CASCADE's beach-width control (Barrier3D dune migration off) holds the banked beach
    until the shoreline has eroded through it; then native dune migration resumes
    (`update_banked_beaches`). Written for the 1999 Buxton relocation (2026-12-07, study
    experiments/2026-12-07-road-buxton-dune-move); the same steps as the November test
    `dune_shift` in HAT_dune_collision.py, on measured rows and heights.

    Attributes:
        year: Calendar year whose storms first meet the new dune.
        move_rows: {gis: cells} from the start topography's dune pick to the new dune (one
            number per domain: Barrier3D removes whole rows). Rows the model's dune has
            already migrated landward by then are subtracted.
        heights_m: {gis: (n_alongshore, 2) m MHW} the new front and back dune rows, per
            alongshore cell in the model's order.
        note: Human-readable description for run metadata.
        enabled: Whether to apply this event.
    """

    year: int
    move_rows: dict
    heights_m: dict
    note: str = ""
    enabled: bool = True


@dataclasses.dataclass(frozen=True)
class DuneLoweringEvent:
    """A dune lowered to a measured post-storm height (prescribed storm damage, e.g. Dennis 1999).

    Applied at the start of `year`, before its storms. Each model dune cell is lowered to its
    target where it is taller (never raised); the dune stays where it is.

    Attributes:
        year: Calendar year whose storms first meet the lowered dune.
        target_m: {gis: (n_alongshore, 2) m MHW} front and back row targets, in the model's
            alongshore order.
        note: Human-readable description for run metadata.
        enabled: Whether to apply this event.
        scale: If True, a cell taller than its target has both rows scaled
            together so its crest equals the target (November's flatten,
            HAT_dune_collision.flatten_and_ridge); target_m is then the crest
            target per cell, (n_alongshore,), NaN for cells left alone.
    """

    year: int
    target_m: dict
    note: str = ""
    enabled: bool = True
    scale: bool = False


@dataclasses.dataclass(frozen=True)
class RoadRidgeEvent:
    """A ridge raised in the interior just seaward of the road, one crest per domain
    (November's ridge, HAT_dune_collision.flatten_and_ridge).

    Attributes:
        year: Calendar year whose storms first meet the ridge.
        crest_m: {gis: m MHW}.
        cells: Interior rows raised, ending at the road's first row.
        note: Human-readable description for run metadata.
        enabled: Whether to apply this event.
    """

    year: int
    crest_m: dict
    cells: int = 2
    note: str = ""
    enabled: bool = True


@dataclasses.dataclass(frozen=True)
class InteriorRidgeEvent:
    """A dune built in the interior behind the active dune (a management action, e.g. NCDOT's
    dune beside a relocated road), copied from a survey.

    Applied at the start of `year`. The ridge is given on the survey's cross-shore rows; it is
    placed on the model's interior rows by where the model's first interior row sat at the start
    on the same survey frame, moved with the model's dune migration since. Interior cells are
    raised to the ridge, never lowered; cells at or behind the road are left alone.

    Attributes:
        year: Calendar year whose storms first meet the ridge.
        ridge_m: {gis: (n_alongshore, n_rows) m MHW, NaN off the ridge} on the survey frame.
        first_row: {gis: (n_alongshore,) int} the survey row of the model's first interior row
            at the start.
        note: Human-readable description for run metadata.
        enabled: Whether to apply this event.
    """

    year: int
    ridge_m: dict
    first_row: dict
    note: str = ""
    enabled: bool = True


# Loading

def load_padded_series(path, geometry, first_gis, last_gis, fill=0.0):
    """Reads a 2-row CASCADE forcing file into a padded per-domain array.

    The 2-row format is (GIS IDs, values). CASCADE consumes forcings as arrays
    indexed by padded position, so the IDs are used to place values rather than
    being discarded -- reading positionally would silently shift every domain
    after a gap.

    Args:
        path: Path to the 2-row CSV.
        geometry: DomainGeometry describing the padded array.
        first_gis: First GIS domain the forcing covers.
        last_gis: Last GIS domain the forcing covers.
        fill: Value for domains the file does not cover.

    Returns:
        A (values, missing) tuple. values is a float array of length
        geometry.total_domains; missing lists GIS domains in the expected span
        that the file did not supply.

    Raises:
        ValueError: If the file is not 2 rows.
    """
    raw = np.loadtxt(path, delimiter=",")
    if raw.ndim != 2 or raw.shape[0] != 2:
        raise ValueError(
            f"{path}: expected a 2-row (IDs, values) file, got shape "
            f"{raw.shape}")

    by_gis = dict(zip(raw[0].astype(int).tolist(), raw[1].tolist()))
    values = np.full(geometry.total_domains, float(fill))
    missing = []
    for gis in range(first_gis, last_gis + 1):
        pad = geometry.gis_to_pad(gis)
        if gis in by_gis and 0 <= pad < values.size:
            values[pad] = by_gis[gis]
        else:
            missing.append(gis)
    return values, missing


def load_road_setbacks(path, geometry, first_gis, last_gis):
    """Loads road setbacks, in meters landward of the dune line.

    Args:
        path: Path to the 2-row RoadSetback_<year>.csv.
        geometry: DomainGeometry describing the padded array.
        first_gis: First GIS domain carrying road.
        last_gis: Last GIS domain carrying road.

    Returns:
        A (setbacks_m, missing) tuple; setbacks are 0.0 outside the road span.
    """
    return load_padded_series(path, geometry, first_gis, last_gis, fill=0.0)


def load_road_elevations(path, geometry, first_gis, last_gis,
                         config=DEFAULT_ROADWAY):
    """Loads per-domain road elevation, in meters MHW-relative.

    Datum: `bulldoze` writes road_ele into the interior grid after dividing by
    dz, and the extractor stores that grid MHW-relative. So road_ele must be
    MHW-relative meters -- NOT NAVD88. The file this reads is already in that
    frame; do not subtract MHW again.

    Not period-dependent. Road elevation is a property of the surveyed surface,
    and there is one topography for every period, so one elevation set serves
    all of them.

    Args:
        path: Path to the 2-row RoadElevation.csv. No year in the name --
            see the note above on why one set serves every period.
        geometry: DomainGeometry describing the padded array.
        first_gis: First GIS domain carrying road.
        last_gis: Last GIS domain carrying road.
        config: RoadwayConfig supplying the fallback elevation.

    Returns:
        A (elevations_m, missing) tuple. Domains the file omits, and every
        buffer domain, get config.elevation_fallback_m.
    """
    return load_padded_series(path, geometry, first_gis, last_gis,
                              fill=config.elevation_fallback_m)


# Management flags

def build_roadway_management_on(geometry, first_gis, last_gis,
                                community_zones=(), enabled=True):
    """Builds the per-domain roadway-management flag CASCADE consumes.

    Management runs on the road span minus the permanent community zones.
    Buffer domains are always off.

    Note CASCADE constructs a RoadwayManager for EVERY domain regardless of
    this flag ("always initialize just in case we want to add a road during the
    simulation"), so the existence of a manager says nothing about whether the
    road is managed -- only this flag does.

    Args:
        geometry: DomainGeometry describing the padded array.
        first_gis: First GIS domain carrying road.
        last_gis: Last GIS domain carrying road.
        community_zones: (first_gis, last_gis) pairs to exclude.
        enabled: Global switch; False turns management off everywhere.

    Returns:
        A list of bools, length geometry.total_domains.
    """
    flags = [False] * geometry.total_domains
    if not enabled:
        return flags

    for gis in range(first_gis, last_gis + 1):
        pad = geometry.gis_to_pad(gis)
        if 0 <= pad < len(flags):
            flags[pad] = True
    for zone_first, zone_last in community_zones:
        for gis in range(zone_first, zone_last + 1):
            pad = geometry.gis_to_pad(gis)
            if 0 <= pad < len(flags):
                flags[pad] = False
    return flags


# Drowning prediction

def interior_widths(interior_m, config=DEFAULT_ROADWAY):
    """Land run from row 0 to the first water cell, per alongshore profile.

    Transcribes barrier3d.FindWidths, including its `- 1` and its clamp at
    zero. This is the only width Barrier3D uses to decide where the island is;
    land behind a water cell is invisible to it.

    Args:
        interior_m: Interior elevations in meters MHW, (cross_shore, along).
        config: RoadwayConfig supplying the sea level.

    Returns:
        An int array of land-run lengths, one per alongshore profile.
    """
    n_rows, n_along = interior_m.shape
    sea_level_m = config.sea_level_dam * config.dam_to_m
    widths = np.empty(n_along, dtype=int)
    for along in range(n_along):
        column = interior_m[:, along]
        first_water = next(
            (row for row, value in enumerate(column) if value <= sea_level_m),
            n_rows)
        widths[along] = max(first_water - 1, 0)
    return widths


def predict_drowning(interior_m, setback_m, config=DEFAULT_ROADWAY):
    """Reproduces roadway_manager.bulldoze's drowning test at t=0.

    bulldoze checks the rows FLANKING the road -- `road_end + 1` on the bay
    side and `road_start - 1` on the sea side -- and never inspects the road's
    own cells. The row at `road_end` is skipped entirely: it supplies only the
    cell count. All three are reported so a caller can see the difference.

    Args:
        interior_m: Interior elevations in meters MHW, (cross_shore, along).
        setback_m: Road setback in meters.
        config: RoadwayConfig supplying widths and thresholds.

    Returns:
        A dict with road_start, road_end, border_row, n_rows, sea_water,
        bay_water, road_cells_water, drowns and wall. `wall` is None unless the
        setback would corrupt rather than drown the run: "NEGATIVE" (numpy
        wraps the index to the back of the barrier) or "OVERRUN" (the border
        row is past the array, which raises IndexError inside bulldoze).
    """
    n_rows, n_along = interior_m.shape
    road_start = int(setback_m / config.cell_size_m)
    road_end = road_start + int(config.road_width_m / config.cell_size_m)
    border = road_end + 1
    threshold = config.drown_threshold_m

    result = {
        "road_start": road_start, "road_end": road_end, "border_row": border,
        "n_rows": n_rows, "sea_water": np.nan, "bay_water": np.nan,
        "road_cells_water": np.nan, "drowns": False, "wall": None,
    }
    if road_start < 0:
        result["wall"] = "NEGATIVE"
        return result
    if border >= n_rows:
        result["wall"] = "OVERRUN"
        return result

    footprint = interior_m[road_start:road_end, :]
    result["road_cells_water"] = float((footprint <= threshold).mean())
    result["bay_water"] = float((interior_m[border, :] <= threshold).mean())
    result["sea_water"] = (
        float((interior_m[road_start - 1, :] <= threshold).mean())
        if road_start > 0 else 0.0)
    result["drowns"] = bool(result["sea_water"] > config.percent_water
                            or result["bay_water"] > config.percent_water)
    return result


def audit_setbacks(elevation_paths, setbacks_m, geometry, first_gis, last_gis,
                   management_on=None, config=DEFAULT_ROADWAY):
    """Predicts, before the run, which road_offset will not survive year one.

    A drowned road is not a warning: roadway_manager sets _drown_break and
    returns immediately on every later year, so the domain gets no overwash
    removal, no dune rebuilding and no relocation for the rest of the run. It
    becomes an unmanaged barrier wearing a road label, which is why these
    domains have to be named before any managed-vs-unmanaged comparison.

    Args:
        elevation_paths: Padded-order interior .npy paths, one per domain.
        setbacks_m: Padded per-domain setbacks, in meters.
        geometry: DomainGeometry describing the padded array.
        first_gis: First GIS domain carrying road.
        last_gis: Last GIS domain carrying road.
        management_on: Optional padded management flags; when given, the
            `managed` column records whether CASCADE will actually run the
            manager for that domain.
        config: RoadwayConfig supplying widths and thresholds.

    Returns:
        A list of per-domain dicts sorted by GIS id, each carrying gis, pad,
        setback_m, the predict_drowning fields, interior-width statistics and
        `managed`.
    """
    rows = []
    for gis in range(first_gis, last_gis + 1):
        pad = geometry.gis_to_pad(gis)
        if not 0 <= pad < len(elevation_paths):
            continue
        interior_m = np.load(elevation_paths[pad]) * config.dam_to_m
        prediction = predict_drowning(interior_m, float(setbacks_m[pad]),
                                      config)
        widths = interior_widths(interior_m, config)
        rows.append({
            "gis": gis, "pad": pad, "setback_m": float(setbacks_m[pad]),
            **prediction,
            "width_min": int(widths.min()),
            "width_median": int(np.median(widths)),
            "width_max": int(widths.max()),
            "managed": (True if management_on is None
                        else bool(management_on[pad])),
        })
    return rows


def summarise_audit(rows, config=DEFAULT_ROADWAY):
    """Reduces audit_setbacks output to the counts worth reporting.

    Args:
        rows: Output of audit_setbacks.
        config: RoadwayConfig supplying the water threshold, for the message.

    Returns:
        A dict with n_domains, n_managed, drowning (GIS ids that will drown AND
        are managed), drowning_unmanaged, and blocking (GIS ids whose setback
        would corrupt the run rather than drown it).
    """
    drowning = [r["gis"] for r in rows if r["drowns"] and r["managed"]]
    unmanaged = [r["gis"] for r in rows if r["drowns"] and not r["managed"]]
    blocking = [(r["gis"], r["wall"]) for r in rows if r["wall"]]
    return {
        "n_domains": len(rows),
        "n_managed": sum(1 for r in rows if r["managed"]),
        "drowning": drowning,
        "drowning_unmanaged": unmanaged,
        "blocking": blocking,
    }


# Historical events

def relocated_setbacks(setbacks_m, event, geometry):
    """Applies a relocation event to a padded setback array.

    Adds the measured displacement to the CURRENT setback. At t=0 the current
    setback is the initial one, so this is what the road's position would be if
    the event fired immediately -- the upper bound on the relocated setback,
    since CASCADE decrements the setback by dune migration between t=0 and the
    event year.

    Args:
        setbacks_m: Padded per-domain setbacks, in meters.
        event: A RelocationEvent.
        geometry: DomainGeometry describing the padded array.

    Returns:
        A new padded setback array; domains the event does not touch are
        unchanged.
    """
    out = np.asarray(setbacks_m, dtype=float).copy()
    for gis, displacement in event.displacement_m.items():
        pad = geometry.gis_to_pad(gis)
        if 0 <= pad < out.size:
            out[pad] += float(displacement)
    return out


def summarise_road_management(cascade, geometry, first_gis, last_gis):
    """Reports which domains kept their road, from CASCADE's post-run state.

    Reads state CASCADE already exposes rather than instrumenting the model:
    roadway_management_module says which domains were managed at all,
    drown_break and relocation_break say why management stopped, and
    _road_ele_TS is written every managed year so its last non-zero entry dates
    the last managed year.

    Args:
        cascade: A Cascade instance after its run.
        geometry: DomainGeometry describing the padded array.
        first_gis: First GIS domain carrying road.
        last_gis: Last GIS domain carrying road.

    Returns:
        A list of per-domain dicts for the managed domains only, each with gis,
        pad, drowned, relocation_blocked, last_managed_year, reason,
        overwash_removed_m3, dunes_rebuilt and relocations.
    """
    roadways = getattr(cascade, "roadways", None)
    if roadways is None:
        return []
    management = getattr(cascade, "roadway_management_module", None)

    rows = []
    for gis in range(first_gis, last_gis + 1):
        pad = geometry.gis_to_pad(gis)
        if not 0 <= pad < len(roadways) or roadways[pad] is None:
            continue
        manager = roadways[pad]
        drowned = bool(getattr(manager, "drown_break", 0))
        # A drowned road's domain is handed to BeachDuneManager mid-run
        # (nourishment.hand_drowned_roads_to_beach_dune), which turns its road
        # flag off; it was a managed road, so it stays in the summary
        handed_over = bool(drowned and management is not None
                           and not management[pad])
        if management is not None and not management[pad] and not handed_over:
            continue

        elevation_ts = np.asarray(getattr(manager, "_road_ele_TS", []),
                                  dtype=float)
        nonzero = np.nonzero(elevation_ts)[0]
        blocked = bool(getattr(manager, "relocation_break", 0))
        rows.append({
            "gis": gis, "pad": pad,
            "drowned": drowned, "relocation_blocked": blocked,
            "last_managed_year": int(nonzero[-1]) + 1 if nonzero.size else 0,
            "reason": ("drowned, beach/dune manager took over" if handed_over else
                       "drowned" if drowned else
                       "no room to relocate" if blocked else
                       "managed throughout"),
            "overwash_removed_m3": float(np.sum(
                getattr(manager, "_road_overwash_volume", [0.0]))),
            "dunes_rebuilt": int(np.sum(
                getattr(manager, "_dunes_rebuilt_TS", [0]))),
            "relocations": int(np.sum(
                getattr(manager, "_road_relocated_TS", [0]))),
        })
    return rows


# Mid-run historical events

def apply_historical_event(cascade, event, geometry, relocations_enabled=True,
                           setback_check=None):
    """Applies one historical roadway event to a running CASCADE model.

    Called from inside the time loop when `event.year` comes up. Both event
    types mutate live model state, and each does so in a way that needs
    explaining:

    `RelocationEvent` adds its measured DISPLACEMENT to the setback the model
    is currently carrying. `roadway_manager` has been decrementing that setback
    by dune migration since t=0, so it already holds the modelled retreat;
    adding the displacement counts the retreat exactly once. An absolute
    setback referenced to an older dune line would count it twice.

    `road_ele` is deliberately left alone. A real relocation rebuilds the road
    at grade on new ground, so resetting it looks right -- but it would be an
    exact no-op. `road_ele` is initialised from the 2004 alignment, which IS
    the post-relocation road for events preceding 2004, and `roadway_manager`
    decrements it in the Lagrangian frame, so at year t it already holds
    `measured_2004 - sum(RSLR[0:t]) * 10`. Rebuilding at grade on that same
    alignment gives the identical number. This only breaks if a
    post-relocation alignment has a different measured elevation than the
    initial one, which is not the case here by construction.

    CASCADE's own relocation guards are evaluated but NOT obeyed. The
    model-driven relocation path refuses a move when the road would drown or
    the island is too narrow; this prescribed path does not, because these
    relocations actually happened and refusing them would be historically
    wrong. Each refusal is recorded in the returned row so the disagreement
    goes on the record rather than disappearing.

    `BridgeEvent` switches `cascade.roadway_management_module` off for its
    domains. It does NOT set `cascade.roadways[pad] = None`: `Cascade.update()`
    reads `self._roadways[iB3D].drown_break` on every domain with no None
    check, so nulling the object raises AttributeError on the next step.

    Args:
        cascade: A Cascade instance mid-run.
        event: A RelocationEvent or BridgeEvent whose year has arrived.
        geometry: DomainGeometry describing the padded array.
        relocations_enabled: Global toggle for relocation events; a False
            value skips RelocationEvents and reports them as skipped. Bridge
            events ignore it.
        setback_check: Optional {gis: measured_setback_m} for an independent
            cross-check, printed by the caller alongside the new setback.

    Returns:
        A list of per-domain dicts. Relocation rows carry gis, pad, kind,
        old_setback_m, displacement_m, new_setback_m, check_m and warnings;
        bridge rows carry gis, pad and kind. An event that is skipped or
        touches no managed domain returns an empty list.
    """
    import cascade.roadway_manager as _rm

    roadways = getattr(cascade, "roadways", None)
    if roadways is None:
        return []

    if isinstance(event, RelocationEvent):
        gis_range = sorted(event.displacement_m)
    else:
        gis_range = list(event.gis_domains)
    n_domains = len(cascade.barrier3d)
    pads = [(g, geometry.gis_to_pad(g)) for g in gis_range]
    pads = [(g, p) for g, p in pads if 0 <= p < n_domains]

    if isinstance(event, RelocationEvent):
        if not (relocations_enabled and event.enabled):
            return []
        return _apply_relocation(cascade, event, pads, roadways, _rm,
                                 setback_check or {})

    if not event.enabled:
        return []
    return _apply_bridge(cascade, pads, roadways)


def _apply_relocation(cascade, event, pads, roadways, _rm, setback_check):
    """Applies a RelocationEvent's displacement, probing CASCADE's guards."""
    rows = []
    b3d_all = getattr(cascade, "barrier3d", None)
    for gis, pad in pads:
        manager = roadways[pad]
        if manager is None or not hasattr(manager, "_road_setback"):
            continue

        old_setback = manager._road_setback
        displacement = event.displacement_m.get(gis)
        new_setback = (old_setback + float(displacement)
                       if displacement is not None
                       else manager._road_relocation_setback)

        warnings = []
        b3d = b3d_all[pad] if b3d_all is not None else None
        if b3d is not None:
            try:
                probe_ele, probe_drown = _rm.get_road_relocation_elevation(
                    time_index=manager._time_index,
                    xyz_interior_grid=b3d.InteriorDomain,
                    road_setback=new_setback,
                    road_width=manager._road_relocation_width,
                    dx=10, dy=10, dz=10,
                )
                if probe_drown:
                    warnings.append(
                        f"get_road_relocation_elevation REFUSES (road would "
                        f"be {probe_ele:.2f} m MSL)")
            except IndexError:
                warnings.append("get_road_relocation_elevation: setback is "
                                "past the end of the interior grid")
            island_width_m = float(b3d.InteriorWidth_AvgTS[-1]) * 10.0
            needed = new_setback + 2 * manager._road_relocation_width
            if needed > island_width_m:
                warnings.append(
                    f"road_relocation_checks REFUSES (needs {needed:.0f} m, "
                    f"island is {island_width_m:.0f} m)")

        manager._road_setback = new_setback
        # The relocation target is left alone: it is a model input, the same rule for every domain
        manager._road_setback_TS[manager._time_index - 1] = new_setback

        rows.append(dict(
            gis=gis, pad=pad, kind="relocation",
            old_setback_m=float(old_setback),
            displacement_m=float(displacement or 0.0),
            new_setback_m=float(new_setback),
            check_m=setback_check.get(gis),
            warnings=warnings,
        ))
    return rows


def _apply_bridge(cascade, pads, roadways):
    """Switches roadway management off for a BridgeEvent's domains.

    Flips `cascade.roadway_management_module` rather than tracking the pads in
    a set the model never reads -- which is what an earlier version did, so the
    bridged domains kept full road management for the rest of the run.
    """
    flags = list(cascade.roadway_management_module)
    rows = []
    for gis, pad in pads:
        if roadways[pad] is None:
            continue
        flags[pad] = False
        rows.append(dict(gis=gis, pad=pad, kind="bridge"))
    cascade.roadway_management_module = flags
    return rows


# Dune relocation (management action, 2026-12-07)

def _set_beach_width(cascade, pad, i, value):
    """Sets one year's beach width everywhere CASCADE keeps it for a domain."""
    lists = [cascade._beach_width[pad], cascade.roadways[pad]._beach_width]
    outwash = getattr(cascade, "_outwash", None) or []
    ow = outwash[pad] if pad < len(outwash) else None
    if ow is not None and getattr(ow, "_beach_width", None) is not None:
        lists.append(ow._beach_width)
    for lst in lists:
        lst[i] = value


def apply_dune_relocation(cascade, event, geometry, banked):
    """Moves the dune line for one DuneRelocationEvent; see that class for the steps.

    Args:
        cascade: The running Cascade, between two updates.
        event: A DuneRelocationEvent.
        geometry: DomainGeometry.
        banked: {pad: (gis, beach width before the move)}, filled here and read by
            update_banked_beaches; the caller keeps it for the rest of the run.

    Returns:
        One dict per domain moved (gis, pad, rows, crest before/after in m MHW, setback
        before/after, beach before/after, warnings), or [] when disabled.
    """
    if not event.enabled:
        return []
    rows = []
    for gis in sorted(event.move_rows):
        pad = geometry.gis_to_pad(gis)
        b, r = cascade.barrier3d[pad], cascade.roadways[pad]
        warnings = []
        if r is None:
            warnings.append("no roadway manager; dune not moved")
            rows.append(dict(gis=gis, pad=pad, rows=0, warnings=warnings))
            continue
        if b._Shrub_ON:
            raise ValueError(f"GIS {gis}: dune relocation does not move shrub domains")
        t, i = b._time_index - 1, r._time_index - 1
        migrated = -int(round(float(np.sum(np.asarray(b.ShorelineChangeTS, float)[:t + 1]))))
        n = int(event.move_rows[gis]) - migrated
        heights = np.asarray(event.heights_m[gis], float)
        if heights.shape != b._DuneDomain[t].shape:
            raise ValueError(f"GIS {gis}: heights {heights.shape} != dune rows {b._DuneDomain[t].shape}")
        if n <= 0:
            warnings.append(f"the model's dune has already migrated {migrated} rows; not moved")
            rows.append(dict(gis=gis, pad=pad, rows=0, warnings=warnings))
            continue
        crest0 = float(np.median((b._DuneDomain[t].max(axis=1) + b._BermEl) * 10))
        b._InteriorDomain = b._InteriorDomain[n:]
        b._DuneDomain[t] = np.maximum(heights / 10.0 - b._BermEl, b._DuneRestart)
        _, _, width = b.FindWidths(b._InteriorDomain, b._SL)
        b.InteriorWidth_AvgTS[-1] = width
        b.DomainTS[t] = b._InteriorDomain
        setback0 = float(r._road_setback)
        r._road_setback = setback0 - n * 10
        r._road_setback_TS[i] = r._road_setback
        if r._road_setback < r._road_width:
            warnings.append(f"road setback {r._road_setback:.0f} m is under the road width")
        beach0 = float(r._beach_width[i])
        _set_beach_width(cascade, pad, i, beach0 + n * 10)
        r._beach_width_threshold = beach0
        r._beach_management_active = True
        b.dune_migration_on = False
        banked[pad] = (gis, beach0)
        rows.append(dict(
            gis=gis, pad=pad, rows=n, migrated=migrated,
            crest_before_m=crest0,
            crest_after_m=float(np.median((b._DuneDomain[t].max(axis=1) + b._BermEl) * 10)),
            setback_before_m=setback0, setback_after_m=float(r._road_setback),
            beach_before_m=beach0, beach_after_m=beach0 + n * 10, warnings=warnings))
    return rows


def update_banked_beaches(cascade, banked):
    """After each update: release a moved dune to native migration once its banked beach is gone.

    Returns one dict per domain released (gis, pad, beach width when released).
    """
    released = []
    for pad, (gis, beach0) in list(banked.items()):
        b, r = cascade.barrier3d[pad], cascade.roadways[pad]
        i = r._time_index - 1
        width = float(r._beach_width[i])
        if width <= beach0:
            r._release_beach_width_control(b)
            b.SCRagg[i] -= (beach0 - width) / 10       # the overshoot goes into the next dune migration
            _set_beach_width(cascade, pad, i, beach0)
            del banked[pad]
            released.append(dict(gis=gis, pad=pad, beach_m=width))
    return released


def _rows_migrated(b, t):
    """Barrier3D's summed shoreline change to state t, in cells (negative: landward)."""
    return int(round(float(np.sum(np.asarray(b.ShorelineChangeTS, float)[:t + 1]))))


def apply_dune_lowering(cascade, event, geometry):
    """Lowers dune cells to a DuneLoweringEvent's targets. Returns one dict per domain."""
    if not event.enabled:
        return []
    rows = []
    for gis in sorted(event.target_m):
        pad = geometry.gis_to_pad(gis)
        b = cascade.barrier3d[pad]
        t = b._time_index - 1
        if event.scale:
            before = (b._DuneDomain[t].max(axis=1) + b._BermEl) * 10
            n = 0
            for cell, crest in enumerate(np.asarray(event.target_m[gis], float)):
                if not np.isfinite(crest):
                    continue
                target = max(crest / 10.0 - b._BermEl, b._DuneRestart)
                top = b._DuneDomain[t, cell, :].max()
                if top > target:
                    b._DuneDomain[t, cell, :] = np.maximum(b._DuneDomain[t, cell, :] * target / top, b._DuneRestart)
                    n += 1
            after = (b._DuneDomain[t].max(axis=1) + b._BermEl) * 10
            rows.append(dict(gis=gis, pad=pad, cells=n, crest_before_m=float(np.median(before)),
                             crest_after_m=float(np.median(after))))
            continue
        target = np.maximum(np.asarray(event.target_m[gis], float) / 10.0 - b._BermEl, b._DuneRestart)
        if target.shape != b._DuneDomain[t].shape:
            raise ValueError(f"GIS {gis}: targets {target.shape} != dune rows {b._DuneDomain[t].shape}")
        before = (b._DuneDomain[t].max(axis=1) + b._BermEl) * 10
        lowered = b._DuneDomain[t] > target
        b._DuneDomain[t] = np.where(lowered, target, b._DuneDomain[t])
        after = (b._DuneDomain[t].max(axis=1) + b._BermEl) * 10
        rows.append(dict(gis=gis, pad=pad, cells=int(lowered.sum()), crest_before_m=float(np.median(before)),
                         crest_after_m=float(np.median(after))))
    return rows


def apply_interior_ridge(cascade, event, geometry):
    """Raises interior cells to an InteriorRidgeEvent's ridge. Returns one dict per domain."""
    if not event.enabled:
        return []
    rows = []
    for gis in sorted(event.ridge_m):
        pad = geometry.gis_to_pad(gis)
        b, r = cascade.barrier3d[pad], cascade.roadways[pad]
        t = b._time_index - 1
        shift = _rows_migrated(b, t)
        ridge = np.asarray(event.ridge_m[gis], float)
        first = np.asarray(event.first_row[gis], int)
        road_row = int(r._road_setback / 10) if r is not None else b._InteriorDomain.shape[0]
        interior = b._InteriorDomain
        raised, skipped, crest = 0, 0, []
        for j in range(ridge.shape[0]):
            cells = np.nonzero(np.isfinite(ridge[j]))[0]
            for row in cells:
                i = row - first[j] + shift                # survey row -> the model's interior row now
                if i < 0 or i >= min(road_row, interior.shape[0]):
                    skipped += 1
                    continue
                z = ridge[j, row] / 10.0
                if z > interior[i, j]:
                    interior[i, j] = z
                    raised += 1
            if len(cells):
                crest.append(np.nanmax(ridge[j]))
        b._InteriorDomain = interior
        b.DomainTS[t] = interior
        rows.append(dict(gis=gis, pad=pad, cells=raised, skipped=skipped, crest_m=float(np.median(crest)),
                         road_row=road_row, shift=shift))
    return rows


def apply_road_ridge(cascade, event, geometry):
    """Raises the interior rows just seaward of the road to a RoadRidgeEvent's crest. One dict per domain."""
    if not event.enabled:
        return []
    rows = []
    for gis in sorted(event.crest_m):
        pad = geometry.gis_to_pad(gis)
        b, r = cascade.barrier3d[pad], cascade.roadways[pad]
        t = b._time_index - 1
        start = int(r._road_setback / 10)
        lo = max(start - event.cells, 0)
        z = event.crest_m[gis] / 10.0                   # interior: dam above MHW
        old = b._InteriorDomain[lo:start, :].copy()
        b._InteriorDomain[lo:start, :] = np.maximum(old, z)
        b.DomainTS[t] = b._InteriorDomain
        rows.append(dict(gis=gis, pad=pad, lo=lo, hi=start - 1, setback_m=float(r._road_setback),
                         before_m=float(np.median(old) * 10), crest_m=float(event.crest_m[gis])))
    return rows
