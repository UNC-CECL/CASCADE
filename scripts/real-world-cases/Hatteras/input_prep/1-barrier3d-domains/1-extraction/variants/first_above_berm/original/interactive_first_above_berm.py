"""Separate editor: scan each cross-shore profile left to right, ocean to land.

D1 is the first cell strictly above the configured berm (star); D2 is the
immediately following landward cell (circle). Beach threshold and search-window
width are not used by this rule. Manual corrections remain available.

Marks and exports go into a separate first_above_berm review directory.
Earlier manual picks, exports, and the original editor are preserved.
"""

import argparse
from datetime import datetime
import json
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import numpy as np

import run_first_above_berm as runner
from matplotlib.widgets import Button, TextBox

DEFAULT_RUN = runner.SOURCE.parent / "nov11_runs/2011_table_v3_preserve_09_18"
DEFAULT_BERM_ELEV_NAVD_M = 1.7
DEFAULT_ROAD = runner.BASE / "v3_1996/nc12hat_1996_rotated.geojson"


def source_path_from_settings(settings, number):
    """Resolve recorded input files, retaining compatibility with older reviews."""
    return runner.source_path_from_settings(settings, number)


def dataset_year(settings, requested=None):
    """Keep the displayed dataset year separate from legacy array filenames."""
    source = Path(settings["source_directory"]).resolve()
    source_year = next((year for year in (1996, 2011)
                        if any(p.name == f"Dune_topo_extended_seaward_{year}" for p in [source, *source.parents])), None)
    recorded = settings.get("dataset_year")
    years = [int(y) for y in (requested, recorded, source_year) if y is not None]
    if len(set(years)) > 1:
        raise ValueError(f"Dataset year does not match the source directory: {source}")
    return years[0] if years else int(settings["year"])


def prepare_source_review(run, source_directory, *, road_geometry=DEFAULT_ROAD,
                          berm_elevation=DEFAULT_BERM_ELEV_NAVD_M, data_year=None, seed_run=None):
    """Create a fresh review for all 40 DEMs without copying or changing them.

    Existing reviews are reopened only when their recorded sources match. No
    manual selections from a different dataset are inherited.
    """
    run, source = Path(run).resolve(), Path(source_directory).resolve()
    identity = dataset_year(dict(source_directory=str(source), year=runner.YEAR), data_year)
    if not source.is_dir():
        raise FileNotFoundError(f"Elevation directory not found: {source}")
    paths = {}
    for number in range(1, 41):
        candidates = [source / f"Elevation_domain_{number}.npy",
                      source / f"Elevation_{runner.YEAR}_domain_{number}.npy"]
        matches = [path for path in candidates if path.is_file()]
        if len(matches) != 1:
            raise ValueError(f"Expected exactly one elevation file for domain {number}: {candidates}")
        paths[str(number)] = matches[0]
    for path in paths.values():
        values = np.load(path, allow_pickle=False)
        if values.shape != (200, runner.ALONG_COLS) or not np.isfinite(values).all():
            raise ValueError(f"Expected finite ocean-top (200, 50) elevations in metres NAVD88: {path}")
    if not np.isfinite(berm_elevation):
        raise ValueError("Berm elevation must be finite")
    hashes = {str(path): runner.sha256(path) for path in paths.values()}
    settings_path = run / "settings.json"
    if settings_path.exists():
        settings = json.loads(settings_path.read_text())
        dataset_year(settings, identity)
        recorded = {str(source_path_from_settings(settings, n)): settings["input_sha256"].get(
                    str(source_path_from_settings(settings, n))) for n in range(1, 41)}
        if recorded != hashes:
            raise ValueError(f"Existing review uses different elevation inputs; choose a new --run: {run}")
        return run
    if run.exists() and any(run.iterdir()):
        raise ValueError(f"New review directory must be empty: {run}")
    road = Path(road_geometry).resolve()
    for path in [runner.EXTRACTOR, road, runner.POLYGONS]:
        if not path.is_file():
            raise FileNotFoundError(f"Editor input not found: {path}")
        hashes[str(path)] = runner.sha256(path)
    settings = dict(
        extractor=str(runner.EXTRACTOR), extractor_sha256=hashes[str(runner.EXTRACTOR)],
        source_directory=str(source), source_files={n: str(path) for n, path in paths.items()},
        input_sha256=hashes, MHW_M=runner.MHW_M, BEACH_START_THR_M=runner.BEACH_START_THR_M,
        BERM_ELEV_NAVD_M=float(berm_elevation), year=runner.YEAR, OCEAN_LOC="top",
        ALONG_COLS=runner.ALONG_COLS, cell_size_m=runner.CELL_SIZE_M, dune_rows=2,
        dune_window_px={str(n): 3 for n in range(1, 41)},
        use_const_interior={str(n): False for n in range(1, 41)},
        road_geometry=str(road), domain_polygons=str(runner.POLYGONS),
        dune_selection_rule="first_above_berm", direct_dune_picks={}, incomplete_domains=[],
        dune_selection="First eligible cell strictly above the berm, then its next landward cell; manual picks override D1",
        window_selection="Not used: automatic D1 is the first eligible cell strictly above the berm",
        interior_export="Profile-dependent starts; two real dune rows followed by saved interior",
        dune_file_format="100 values in decameters: dune row 1 profiles 0-49, then row 2 profiles 0-49",
        original_script_and_inputs_unchanged=True,
        dataset_year=identity,
    )
    seed_marks = None
    if seed_run is not None:
        seed_run = Path(seed_run).resolve()
        previous = json.loads((seed_run / "settings.json").read_text())
        for number in range(1, 41):
            old_path = source_path_from_settings(previous, number)
            if previous["input_sha256"].get(str(old_path)) != hashes[str(paths[str(number)])]:
                raise ValueError(f"Seed run uses different elevation data for domain {number}: {seed_run}")
        for key in ("dune_window_px", "use_const_interior", "direct_dune_picks", "incomplete_domains"):
            if key in previous:
                settings[key] = previous[key]
        marks_file = seed_run / "outlier_review/exclusions.json"
        if not marks_file.is_file():
            marks_file = seed_run / "exclusions.json"
        if marks_file.is_file():
            seed_marks = json.loads(marks_file.read_text())
            expected_sources = {str(source_path_from_settings(previous, n)):
                                previous["input_sha256"][str(source_path_from_settings(previous, n))]
                                for n in range(1, 41)}
            if seed_marks["source_sha256"] != expected_sources:
                raise ValueError("Seed marks do not match the seed run's elevation inputs")
            seed_marks.update(base_run=str(run), dataset_year=identity,
                              source_sha256={str(p): hashes[str(p)] for p in paths.values()},
                              road_geometry=str(road), road_geometry_sha256=hashes[str(road)],
                              seeded_from=str(marks_file))
        settings["seeded_from_run"] = str(seed_run)
    run.mkdir(parents=True, exist_ok=True)
    settings_path.write_text(json.dumps(settings, indent=2) + "\n")
    if seed_marks is not None:
        destination = run / "outlier_review/first_above_berm/exclusions.json"
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(json.dumps(seed_marks, indent=2) + "\n")
    return run


class NoEligibleDune(ValueError):
    pass


def berm_review_marks(run, *, keep_manual_picks=False):
    """Start a separate berm-based review without overwriting the earlier marks."""
    run = Path(run).resolve()
    name = "first_above_berm_keep_picks" if keep_manual_picks else "first_above_berm"
    destination = run / "outlier_review" / name / "exclusions.json"
    if destination.exists():
        return destination
    original_marks = run / "outlier_review/exclusions.json"
    settings = json.loads((run / "settings.json").read_text())
    if original_marks.exists():
        document = json.loads(original_marks.read_text())
    else:
        document = dict(
            base_run=str(run), extractor_sha256=settings["extractor_sha256"],
            source_sha256={str(source_path_from_settings(settings, n)):
                           settings["input_sha256"][str(source_path_from_settings(settings, n))]
                           for n in range(1, 41)},
            use_const_interior=settings["use_const_interior"],
            dune_picks={str(n): [dict(row=row, column=int(col)) for col, row in picks.items()]
                        for n, picks in settings.get("direct_dune_picks", {}).items()},
            excluded_cells={},
        )
    document.update(dune_selection_rule="first_above_berm", base_run=str(run),
                    updated=datetime.now().isoformat(timespec="seconds"),
                    derived_from_marks=str(original_marks) if original_marks.exists() else None)
    if not keep_manual_picks:
        document.update(dune_picks={}, excluded_cells={})
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(document, indent=2) + "\n")
    return destination


def recover_run_settings(run, marks=None):
    """Recover moved working settings only when they match the saved review inputs."""
    run = Path(run).resolve()
    destination = run / "settings.json"
    if destination.exists():
        return None
    marks_path = Path(marks).resolve() if marks else run / "outlier_review/exclusions.json"
    if not marks_path.exists():
        raise FileNotFoundError(f"Run settings and saved marks are missing: {run}")
    saved = json.loads(marks_path.read_text())
    if saved.get("base_run") != str(run) or not saved.get("source_sha256"):
        raise ValueError("Cannot recover settings: saved marks do not identify this run and its GIS inputs")
    candidates = []
    for path in runner.SOURCE.parent.rglob("settings.json"):
        if any("history" in part.lower() or part == "provenance"
               for part in path.relative_to(runner.SOURCE.parent).parts):
            continue
        try:
            settings = json.loads(path.read_text())
            hashes = settings.get("input_sha256", {})
            if (settings.get("extractor_sha256") != saved.get("extractor_sha256") or
                    any(hashes.get(name) != digest for name, digest in saved["source_sha256"].items()) or
                    (saved.get("road_geometry") and settings.get("road_geometry") != saved["road_geometry"]) or
                    any(set(settings.get(key, {})) != {str(n) for n in range(1, 41)}
                        for key in ("dune_window_px", "use_const_interior"))):
                continue
            candidates.append((path.parent.name == run.name, path.stat().st_mtime, path, settings))
        except (OSError, ValueError, TypeError):
            continue
    if not candidates:
        raise FileNotFoundError(f"No compatible saved settings found for {run}; saved marks are unchanged")
    _, _, source, settings = max(candidates, key=lambda item: (item[0], item[1]))
    settings.update(restored_from_settings=str(source), restored_at=datetime.now().isoformat(timespec="seconds"),
                    exclusion_file=str(marks_path), exclusions_file=str(marks_path))
    if "extraction_incomplete_domains" in settings:
        settings["incomplete_domains"] = settings["extraction_incomplete_domains"]
    temporary = destination.with_suffix(".recovery.tmp")
    temporary.write_text(json.dumps(settings, indent=2) + "\n")
    temporary.replace(destination)
    return source


def validate_pick(source, row, col):
    if not isinstance(row, (int, np.integer)) or not isinstance(col, (int, np.integer)):
        raise ValueError("Dune picks must use integer GIS row and column indices")
    if not (0 <= col < source.shape[1] and 0 <= row < len(source) - 1):
        raise ValueError("Pick requires a first dune cell and its next landward cell inside the GIS grid")
    if np.any(source[row:row + 2, col] <= runner.WATER_M):
        raise ValueError("Pick requires two real elevation cells; one selected cell is water")


def masked_original(source, width, constant, cells, *, beach_threshold=runner.BEACH_START_THR_M,
                    allow_missing=False, dune_picks=None, berm_elevation=runner.BERM_ELEV_NAVD_M,
                    selection_rule="window_max"):
    """Nov11's ocean-top operations with an explicit candidate exclusion mask.

Only selection consults the mask: an excluded pixel cannot start the beach
search or supply either dune row. The same window width, maximum/first-match
rule, original elevations, height floor, and interior slicing are retained.
Manual D1 picks override the automatic search in their specified profiles.
The first_above_berm rule instead selects the earliest eligible cell strictly
above the berm, independently of the old beach threshold and search window.
"""
    if selection_rule not in ("window_max", "first_above_berm"):
        raise ValueError(f"Unknown dune selection rule: {selection_rule}")
    if source.ndim != 2 or source.shape[1] != runner.ALONG_COLS:
        raise ValueError("Expected an ocean-top source with 50 alongshore profiles")
    dune_picks = {} if dune_picks is None else dune_picks
    for col, row in dune_picks.items():
        validate_pick(source, row, col)
    excluded = np.zeros(source.shape, dtype=bool)
    for row, col in cells:
        if not (0 <= row < len(source) and 0 <= col < source.shape[1]):
            raise ValueError(f"Excluded cell outside source: {(row, col)}")
        excluded[row, col] = True
    retained = np.flatnonzero(np.any(source != runner.WATER_M, axis=1))
    first, last = int(retained[0]), int(retained[-1])
    original = source[first:last + 1]
    excluded = excluded[first:last + 1]
    # Excluding a second-row pixel also disqualifies the preceding crest cell.
    forbidden = excluded.copy()
    forbidden[:-1] |= excluded[1:]
    n_cross, n_along = original.shape
    topo = np.full((n_cross, n_along), runner.WATER_M)
    dunes = np.full(n_along, runner.WATER_M)
    locations = []
    starts = np.empty((1, n_along))
    for col in range(n_along):
        profile = original[:, col]
        if col in dune_picks:
            location = int(dune_picks[col] - first)
            if forbidden[location, col]:
                raise NoEligibleDune(f"Profile {col}: the picked dune pair conflicts with an exclusion")
            height = float(profile[location])
        elif selection_rule == "first_above_berm":
            candidates = np.flatnonzero((profile > berm_elevation - runner.MHW_M) & ~forbidden[:, col])
            candidates = candidates[candidates < n_cross - 1]
            if not candidates.size:
                if allow_missing and constant:
                    locations.append(np.nan)
                    starts[0, col] = np.nan
                    continue
                raise NoEligibleDune(f"Profile {col}: no eligible first dune cell above the berm")
            location = int(candidates[0])
            height = float(profile[location])
        else:
            beach = np.flatnonzero((profile > beach_threshold) & ~excluded[:, col])
            if not beach.size:
                if allow_missing and constant:
                    locations.append(np.nan)
                    starts[0, col] = np.nan
                    continue
                raise NoEligibleDune(f"Profile {col}: every beach-threshold cell is excluded")
            start = int(beach[0])
            stop = min(start + width, n_cross)
            candidates = np.arange(start, stop)
            candidates = candidates[~forbidden[candidates, col] & (profile[candidates] > runner.WATER_M)]
            if not candidates.size:
                if allow_missing and constant:
                    locations.append(np.nan)
                    starts[0, col] = np.nan
                    continue
                raise NoEligibleDune(f"Profile {col}: no eligible dune cell remains in the search window")
            height = float(np.max(profile[candidates]))
            matches = np.flatnonzero((profile == height) & ~forbidden[:, col])
            location = int(matches[0])
        if location + 1 >= n_cross:
            raise NoEligibleDune(f"Profile {col}: no second dune cell remains landward")
        locations.append(location)
        starts[0, col] = location + 1
        values = profile[location + 1:-1]
        topo[:len(values), col] = values
        above_berm = height - (berm_elevation - runner.MHW_M)
        dunes[col] = 0.1 if above_berm < 0 else above_berm
    if constant:
        if not np.isfinite(locations).any():
            raise NoEligibleDune("No eligible dune cell remains in any profile")
        start = int(np.nanmax(locations)) + 1
        topo = original[start:].copy()
        starts[:] = start
    keep = np.flatnonzero(np.any(topo != runner.WATER_M, axis=1))
    if not keep.size:
        raise NoEligibleDune("No island interior remains")
    # two_real_rows expects the same recorded starts as the Nov11 function.
    return topo[keep[0]:keep[-1] + 1], dunes, locations, starts


class Review:
    def __init__(self, run, marks=None, *, berm_elevation=None, road_geometry=None, selection_rule=None,
                 data_year=None):
        self.run = Path(run).resolve()
        self.settings = json.loads((self.run / "settings.json").read_text())
        self.dataset_year = dataset_year(self.settings, data_year)
        self.settings["dataset_year"] = self.dataset_year
        self.base_constant_interior = self.settings["use_const_interior"].copy()
        for key, expected in (("MHW_M", runner.MHW_M), ("BEACH_START_THR_M", runner.BEACH_START_THR_M),
                              ("year", runner.YEAR)):
            if self.settings[key] != expected:
                raise ValueError(f"Saved {key} differs from the editor configuration")
        self.marks_path = Path(marks).resolve() if marks else self.run / "outlier_review/exclusions.json"
        saved = json.loads(self.marks_path.read_text()) if self.marks_path.exists() else None
        if saved and saved.get("dataset_year", self.dataset_year) != self.dataset_year:
            raise ValueError("Saved marks belong to a different dataset year")
        rule = selection_rule or (saved or {}).get("dune_selection_rule") or self.settings.get("dune_selection_rule", "window_max")
        if rule not in ("window_max", "first_above_berm"):
            raise ValueError(f"Unknown dune selection rule: {rule}")
        self.settings["dune_selection_rule"] = rule
        base_road = self.settings["road_geometry"]
        self.road_path = Path(road_geometry or (saved or {}).get("road_geometry") or base_road).resolve()
        self.road_hash = runner.sha256(self.road_path)
        self.settings["road_geometry"] = str(self.road_path)
        self.settings["road_geometry_sha256"] = self.road_hash
        if str(self.road_path) != base_road:
            self.settings["input_sha256"].pop(base_road, None)
        self.settings["input_sha256"][str(self.road_path)] = self.road_hash
        self.cells = {n: set() for n in range(1, 41)}
        self.picks = {n: {int(col): int(row) for col, row in self.settings.get(
            "direct_dune_picks", {}).get(str(n), {}).items()} for n in range(1, 41)}
        self.history = []
        self.process = runner.load_processor()
        self.raw, self.sources, self.roads, self.hashes = {}, {}, {}, {}
        for number in range(1, 41):
            path = self.source_path(number)
            digest = runner.sha256(path)
            expected = self.settings["input_sha256"][str(path)]
            if digest != expected:
                raise ValueError(f"GIS input changed since the reviewed run: {path}")
            self.hashes[str(path)] = digest
            self.raw[number] = np.load(path).astype(float)
            self.sources[number] = np.maximum(self.raw[number] - runner.MHW_M, runner.WATER_M)
            self.roads[number] = runner.load_road_line(
                self.settings["road_geometry"], self.settings["domain_polygons"], number,
                self.raw[number].shape, cell_size=runner.CELL_SIZE_M, ocean_location="top")
        # Freeze one 0–1 mapping for the whole editor session, before exclusions.
        self.color_limits = (min(float(source.min()) for source in self.sources.values()),
                             max(float(source.max()) for source in self.sources.values()))
        self.extractor_hash = runner.sha256(runner.EXTRACTOR)
        if self.extractor_hash != self.settings["extractor_sha256"]:
            raise ValueError("The Nov11 extractor changed since the reviewed run")
        if saved is not None:
            if saved["base_run"] != str(self.run) or saved["source_sha256"] != self.hashes:
                raise ValueError("Saved exclusions belong to different GIS inputs or another base run")
            if "BERM_ELEV_NAVD_M" in saved:
                self.settings["BERM_ELEV_NAVD_M"] = saved["BERM_ELEV_NAVD_M"]
            for domain, constant in saved.get("use_const_interior", {}).items():
                if domain not in self.base_constant_interior or type(constant) is not bool:
                    raise ValueError(f"Invalid saved constant interior setting: {domain}={constant}")
                self.settings["use_const_interior"][domain] = constant
            for domain, cells in saved["excluded_cells"].items():
                number = int(domain)
                if number not in self.cells:
                    raise ValueError(f"Invalid saved domain: {domain}")
                for cell in cells:
                    row, col = cell["row"], cell["column"]
                    if type(row) is not int or type(col) is not int or not (
                        0 <= row < len(self.sources[number]) and 0 <= col < runner.ALONG_COLS
                    ):
                        raise ValueError(f"Invalid saved cell in domain {number}: {cell}")
                    self.cells[number].add((row, col))
            if "dune_picks" in saved:
                self.picks = {n: {} for n in range(1, 41)}
                for domain, picks in saved["dune_picks"].items():
                    number = int(domain)
                    if number not in self.picks:
                        raise ValueError(f"Invalid pick domain: {domain}")
                    for pick in picks:
                        row, col = pick["row"], pick["column"]
                        validate_pick(self.sources[number], row, col)
                        self.picks[number][col] = row
        if berm_elevation is not None:
            self.settings["BERM_ELEV_NAVD_M"] = berm_elevation
        if not np.isfinite(self.settings["BERM_ELEV_NAVD_M"]):
            raise ValueError("Berm elevation must be finite")

    def source_path(self, number):
        return source_path_from_settings(self.settings, number)

    def evaluate(self, number):
        width = self.settings["dune_window_px"][str(number)]
        constant = self.settings["use_const_interior"][str(number)]
        threshold = runner.beach_threshold_for_domain(self.settings, number)
        source = self.sources[number]
        rule = self.settings["dune_selection_rule"]
        if rule == "first_above_berm" or self.cells[number] or self.picks[number]:
            original = masked_original(source, width, constant, self.cells[number], beach_threshold=threshold,
                                       allow_missing=rule == "first_above_berm" or number in self.settings.get("incomplete_domains", []),
                                       dune_picks=self.picks[number], berm_elevation=self.settings["BERM_ELEV_NAVD_M"],
                                       selection_rule=rule)
        else:
            with TemporaryDirectory(prefix="pea_outlier_preview_") as directory:
                original = runner.extract(self.process, self.source_path(number), width, constant, Path(directory),
                                          beach_threshold=threshold, berm_elevation=self.settings["BERM_ELEV_NAVD_M"])
        result = runner.two_real_rows(original, source, constant, allow_missing=True,
                                      berm_elevation=self.settings["BERM_ELEV_NAVD_M"])
        if any(np.isfinite(row) and (int(row), col) in self.cells[number]
               for col in range(runner.ALONG_COLS) for row in result["rows"][col]):
            raise NoEligibleDune("An excluded cell is still in the dune pair")
        return result

    def toggle(self, number, row, col):
        row, col = int(row), int(col)
        if not (0 <= row < len(self.sources[number]) and 0 <= col < runner.ALONG_COLS):
            raise ValueError("Click is outside the original GIS grid")
        self.remember(number)
        cell = (row, col)
        if cell in self.cells[number]:
            self.cells[number].remove(cell)
        else:
            if col in self.picks[number] and row in (self.picks[number][col], self.picks[number][col] + 1):
                del self.picks[number][col]
            self.cells[number].add(cell)
        self.save()

    def pick(self, number, row, col):
        validate_pick(self.sources[number], row, col)
        self.remember(number)
        if self.picks[number].get(col) == row:
            del self.picks[number][col]
        else:
            self.picks[number][col] = row
            self.cells[number].difference_update({(row, col), (row + 1, col)})
        self.save()

    def remember(self, number):
        self.history.append((number, self.cells[number].copy(), self.picks[number].copy(),
                             self.settings["use_const_interior"][str(number)]))

    def toggle_constant_interior(self, number):
        key = str(number)
        previous = self.settings["use_const_interior"][key]
        self.settings["use_const_interior"][key] = not previous
        try:
            self.evaluate(number)
        except (ValueError, AssertionError):
            self.settings["use_const_interior"][key] = previous
            raise
        self.history.append((number, self.cells[number].copy(), self.picks[number].copy(), previous))
        self.save()

    def undo(self):
        if not self.history:
            return None
        number, previous, previous_picks, previous_constant = self.history.pop()
        self.cells[number] = previous
        self.picks[number] = previous_picks
        self.settings["use_const_interior"][str(number)] = previous_constant
        self.save()
        return number

    def reset(self, number):
        if (self.cells[number] or self.picks[number] or
                self.settings["use_const_interior"][str(number)] != self.base_constant_interior[str(number)]):
            self.remember(number)
            self.cells[number] = set()
            self.picks[number] = {}
            self.settings["use_const_interior"][str(number)] = self.base_constant_interior[str(number)]
            self.save()

    def verify_inputs(self):
        for path, digest in self.hashes.items():
            if runner.sha256(Path(path)) != digest:
                raise ValueError(f"Original GIS input changed: {path}")
        if runner.sha256(runner.EXTRACTOR) != self.extractor_hash:
            raise ValueError("Nov11 extractor changed")
        if runner.sha256(self.road_path) != self.road_hash:
            raise ValueError(f"Road geometry changed during this editor session: {self.road_path}")

    def save(self):
        self.verify_inputs()
        document = dict(
            schema="nov11-gis-dune-review-v2", base_run=str(self.run),
            dataset_year=self.dataset_year,
            updated=datetime.now().isoformat(timespec="seconds"), source_sha256=self.hashes,
            extractor_sha256=self.extractor_hash,
            scope="Direct picks override automatic D1; the next landward cell is D2. Exclusions apply to automatic search. Original GIS elevations are unchanged.",
            dune_selection_rule=self.settings["dune_selection_rule"],
            coordinates="Original ocean-top GIS array: zero-based row=cross-shore, column=alongshore",
            BERM_ELEV_NAVD_M=self.settings["BERM_ELEV_NAVD_M"],
            road_geometry=str(self.road_path), road_geometry_sha256=self.road_hash,
            use_const_interior=self.settings["use_const_interior"].copy(),
            excluded_cells={str(n): [dict(row=row, column=col,
                                          source_NAVD88_m=float(self.raw[n][row, col]))
                                    for row, col in sorted(cells)]
                            for n, cells in self.cells.items() if cells},
            dune_picks={str(n): [dict(row=row, column=col, second_row=row + 1,
                                     source_NAVD88_m=float(self.raw[n][row, col]))
                               for col, row in sorted(picks.items())]
                        for n, picks in self.picks.items() if picks},
        )
        self.marks_path.parent.mkdir(parents=True, exist_ok=True)
        if self.marks_path.exists():
            shutil.copy2(self.marks_path, self.marks_path.with_suffix(".previous.json"))
        temporary = self.marks_path.with_suffix(".tmp")
        temporary.write_text(json.dumps(document, indent=2) + "\n")
        temporary.replace(self.marks_path)

    def export(self, destination=None):
        """Validate every domain before creating a new version of the arrays."""
        self.save()
        results = {n: self.evaluate(n) for n in range(1, 41)}
        self.verify_inputs()
        output = (Path(destination).resolve() if destination else
                  self.marks_path.parent / "exports" / datetime.now().strftime("%Y%m%d_%H%M%S_%f"))
        if output.exists():
            raise ValueError(f"Choose a new export directory: {output}")
        output.mkdir(parents=True)
        locations, interior, summary, roads, dune_records = {}, {}, [], [], []
        for number, result in results.items():
            stem = f"Elevation_domain_{number}"
            missing = np.flatnonzero(np.any(result["dunes"] <= runner.WATER_M, axis=1))
            complete = not missing.size
            root = output if complete else output / "incomplete" / f"domain_{number}"
            for folder in ("topography", "dunes"):
                (root / folder).mkdir(parents=True, exist_ok=True)
            np.save(root / "topography" / f"{stem}_interior_{runner.YEAR}.npy", result["topo"] * 0.1)
            np.save(root / "dunes" / f"{stem}_dunes_{runner.YEAR}.npy", result["dunes"].T.reshape(-1) * 0.1)
            locations[stem], interior[stem] = result["rows"], result["starts"]
            road_rows = runner.road_records(result, self.roads[number], self.sources[number])
            lost = sum(not record["road_elevation_unchanged"] for record in road_rows)
            roads.extend(dict(domain=number, extraction_complete=complete, **record) for record in road_rows)
            summary.append(dict(
                domain=number, DUNE_WINDOW_PX=self.settings["dune_window_px"][str(number)],
                BEACH_START_THR_M=runner.beach_threshold_for_domain(self.settings, number),
                dune_selection_rule=self.settings["dune_selection_rule"],
                search_window_applied=self.settings["dune_selection_rule"] == "window_max",
                use_const_interior=self.settings["use_const_interior"][str(number)],
                excluded_pixels=len(self.cells[number]), extraction_complete=complete,
                manual_dune_picks=len(self.picks[number]),
                missing_dune_profiles=";".join(map(str, missing)),
                topography_rows=len(result["topo"]), road_crossing_cells_omitted=lost,
                all_road_cells_retained=lost == 0,
            ))
            if not complete:
                (root / "status.json").write_text(json.dumps(dict(
                    domain=number, model_ready=False, missing_dune_profiles=missing.tolist(),
                    missing_first_dune_profiles=np.flatnonzero(result["dunes"][:, 0] <= runner.WATER_M).tolist(),
                    missing_second_dune_profiles=np.flatnonzero(result["dunes"][:, 1] <= runner.WATER_M).tolist(),
                    road_crossing_cells_omitted=lost, reason="Missing real dune cells after applying search settings and exclusions",
                ), indent=2) + "\n")
            for col in range(runner.ALONG_COLS):
                for q, row in enumerate(result["rows"][col]):
                    dune_records.append(dict(
                        domain=number, alongshore_profile=col, dune_row=q + 1,
                        full_source_row_zero_based=int(row) if np.isfinite(row) else "",
                        source_elevation_NAVD88_m=float(self.raw[number][int(row), col]) if np.isfinite(row) else "",
                        source_elevation_MHW_m=float(self.sources[number][int(row), col]) if np.isfinite(row) else "",
                        height_above_berm_m=float(result["dunes"][col, q]),
                        real_source_cell=bool(result["dunes"][col, q] > runner.WATER_M),
                        interior_first_source_row=int(result["starts"][col]),
                    ))
        import pickle
        (output / "locations").mkdir()
        for name, values in (("dune_source_rows", locations), ("interior_source_rows", interior)):
            with (output / "locations" / f"{name}_{runner.YEAR}.pkl").open("wb") as stream:
                pickle.dump(values, stream)
        for name, rows in (("summary", summary), ("road_locations", roads), ("dune_source_rows", dune_records)):
            runner.write_csv(output / f"{name}.csv", rows)
        shutil.copy2(self.marks_path, output / "exclusions.json")
        reopened_marks = json.loads(self.marks_path.read_text())
        reopened_marks["base_run"] = str(output)
        (output / "outlier_review").mkdir()
        (output / "outlier_review/exclusions.json").write_text(json.dumps(reopened_marks, indent=2) + "\n")
        settings = dict(self.settings)
        settings.update(
            base_run=str(self.run), exclusion_file=str(output / "exclusions.json"),
            exclusion_rule="Excluded cells cannot supply either dune row; no elevations interpolated or replaced",
            dune_selection=("First eligible cell strictly above the berm, then its next landward cell; manual picks override D1"
                            if self.settings["dune_selection_rule"] == "first_above_berm" else self.settings.get("dune_selection")),
            window_selection=("Not used: automatic D1 is the first eligible cell strictly above the berm"
                              if self.settings["dune_selection_rule"] == "first_above_berm" else self.settings.get("window_selection")),
            direct_dune_picks={str(n): {str(col): row for col, row in sorted(picks.items())}
                               for n, picks in self.picks.items() if picks},
            incomplete_domains=[row["domain"] for row in summary if not row["extraction_complete"]],
            road_crossing_cells_omitted=sum(not row["road_elevation_unchanged"] for row in roads),
            all_road_cells_retained=all(row["road_elevation_unchanged"] for row in roads),
            all_model_ready_road_cells_retained=all(row["road_elevation_unchanged"] for row in roads if row["extraction_complete"]),
            single_row_reference="Original one-row reference remains in base_run/single_row_reference",
        )
        (output / "settings.json").write_text(json.dumps(settings, indent=2) + "\n")
        (output / "plots").mkdir()
        runner.write_color_settings(output, source_directory=self.settings["source_directory"], limits=self.color_limits)
        self.verify_inputs()
        return output


class Editor:
    def __init__(self, review, domain=1):
        self.review, self.number = review, domain
        self.selected_profile = 25
        self.mode = "Pick dune"
        self.message = "Pick dune: click the first dune cell; the next landward cell becomes row 2. Click the same pick again to clear."
        self.figure = runner.plt.figure(figsize=(17, 9), layout="constrained")
        self.widgets = []
        self.last_valid = {}
        self.figure.canvas.mpl_connect("button_press_event", self.on_click)
        self.figure.canvas.mpl_connect("key_press_event", self.on_key)
        self.redraw()

    def selected_dune_berm_status(self):
        berm = self.review.settings["BERM_ELEV_NAVD_M"]
        col = self.selected_profile
        labels = []
        below_berm = False
        for q, row in enumerate(self.result["rows"][col], start=1):
            if not np.isfinite(row) or self.review.sources[self.number][int(row), col] <= runner.WATER_M:
                labels.append(f"D{q}: missing")
                continue
            elevation = float(self.review.raw[self.number][int(row), col])
            if elevation < berm:
                below_berm = True
                labels.append(f"D{q}: {elevation:.3f} m, {berm - elevation:.3f} m BELOW BERM")
            else:
                position = "at berm" if elevation == berm else "above berm"
                labels.append(f"D{q}: {elevation:.3f} m, {position}")
        prefix = "BELOW BERM | " if below_berm else ""
        return (f"{prefix}Profile {col} | Berm {berm:g} m NAVD88 | " + " | ".join(labels), below_berm)

    def redraw(self, preserve_view=False):
        limits = None
        if preserve_view and hasattr(self, "map_ax"):
            limits = self.map_ax.get_xlim(), self.map_ax.get_ylim()
        try:
            self.result = self.review.evaluate(self.number)
            self.last_valid[self.number] = self.result
            self.error = None
        except (NoEligibleDune, runner.InvalidDunePair, ValueError) as exc:
            self.error = str(exc)
            self.message = f"INVALID SELECTION — {exc}. Undo or remove exclusions; export is blocked."
            if self.number not in self.last_valid:
                saved_cells = self.review.cells[self.number]
                saved_picks = self.review.picks[self.number]
                self.review.cells[self.number] = set()
                self.review.picks[self.number] = {}
                try:
                    self.last_valid[self.number] = self.review.evaluate(self.number)
                finally:
                    self.review.cells[self.number] = saved_cells
                    self.review.picks[self.number] = saved_picks
            self.result = self.last_valid[self.number]
        self.profiles = [0, self.selected_profile, 49] if self.selected_profile not in (0, 49) else [0, 25, 49]
        runner.plot_domain(
            self.number, self.review.sources[self.number], self.result, self.review.roads[self.number],
            self.review.settings["dune_window_px"][str(self.number)],
            self.review.settings["use_const_interior"][str(self.number)],
            figure=self.figure, profile_columns=self.profiles, color_limits=self.review.color_limits,
            beach_threshold=runner.beach_threshold_for_domain(self.review.settings, self.number),
            manual_picks=self.review.picks[self.number],
            berm_elevation=self.review.settings["BERM_ELEV_NAVD_M"],
            show_chosen_interior_start=True,
            selection_rule=self.review.settings["dune_selection_rule"],
        )
        # The editor's control/status area replaces the static figure footer.
        self.figure._supxlabel.set_visible(False)
        self.figure.set_layout_engine("constrained", rect=(0, 0.16, 1, 0.83))
        self.map_ax = self.figure.axes[0]
        self.profile_axes = self.figure.axes[1:4]
        if limits:
            self.map_ax.set_xlim(limits[0])
            self.map_ax.set_ylim(limits[1])
        cells = sorted(self.review.cells[self.number])
        if cells:
            rows, cols = np.asarray(cells).T
            upper, lower = self.map_ax.get_ylim()
            self.map_ax.set_ylim(max(upper, float(rows.max()) + 1.5),
                                  min(lower, float(rows.min()) - 1.5))
            self.map_ax.scatter(cols, rows, marker="x", color="#ff26ef", s=90, linewidths=2.2, zorder=12)
            for ax, col in zip(self.profile_axes, self.profiles):
                selected = [row for row, c in cells if c == col]
                if selected:
                    ax.scatter(selected, self.review.sources[self.number][selected, col],
                               marker="x", color="#ff26ef", s=80, linewidths=2, zorder=12)
            self.map_ax.text(0.01, 1.02, "Magenta X = excluded pixel (original elevation retained)",
                             transform=self.map_ax.transAxes, fontsize=8, color="#9c008b")
        if self.error:
            self.figure.suptitle(f"Domain {self.number} — INVALID EXCLUSIONS\n{self.error}\n"
                                 "Showing the last valid preview; remove exclusions or Undo", color="#b00020", fontsize=13)
        label_editor_figure(self.figure, self.review, self.number)
        road_rows = runner.road_records(self.result, self.review.roads[self.number], self.review.sources[self.number])
        lost = sum(not row["road_elevation_unchanged"] for row in road_rows)
        missing = int(np.count_nonzero(self.result["dunes"] <= runner.WATER_M))
        berm_status, below_berm = self.selected_dune_berm_status()
        self.berm_indicator = self.figure.text(
            .025, .143, berm_status, fontsize=8.5,
            color="#9c4200" if below_berm else "#444444",
            fontweight="bold" if below_berm else "normal",
            bbox=dict(facecolor="#fff3cd" if below_berm else "#f3f3f3", edgecolor="none", pad=3),
        )
        self.widgets = []
        def button(x, width, label, action):
            widget = Button(self.figure.add_axes((x, 0.086, width, 0.04)), label)
            widget.label.set_fontsize(8)
            widget.on_clicked(action)
            self.widgets.append(widget)
        button(.025, .065, "Previous", lambda event: self.navigate(-1))
        button(.1, .065, "Next", lambda event: self.navigate(1))
        box = TextBox(self.figure.add_axes((.225, .086, .04, .04)), "Domain ", initial=str(self.number))
        box.on_submit(self.go_to)
        self.widgets.append(box)
        button(.28, .12, f"Mode: {self.mode}", self.toggle_mode)
        constant = self.review.settings["use_const_interior"][str(self.number)]
        button(.41, .13, f"Constant interior: {'ON' if constant else 'OFF'}", self.toggle_constant_interior)
        button(.55, .045, "Undo", self.undo)
        button(.605, .075, "Reset domain", self.reset)
        button(.69, .075, "Save marks", self.save)
        button(.775, .1, "Export new run", self.export)
        button(.885, .095, "GIS comparison", self.compare)
        selection_summary = (f"first cell above berm {self.review.settings['BERM_ELEV_NAVD_M']:g} m NAVD88"
                             if self.review.settings["dune_selection_rule"] == "first_above_berm" else
                             f"window {self.review.settings['dune_window_px'][str(self.number)]} cells | "
                             f"beach {runner.beach_threshold_for_domain(self.review.settings, self.number):g} m MHW")
        self.figure.text(.025, .056,
                         f"Domain {self.number} | {selection_summary} | "
                         f"constant interior {self.review.settings['use_const_interior'][str(self.number)]} | "
                         f"{len(self.review.picks[self.number])} manual picks | {len(cells)} excluded | "
                         f"{missing} missing dune cells | {lost} omitted road cells",
                         fontsize=8.5)
        self.figure.text(.025, .031, self.message, fontsize=8.5,
                         color="#b00020" if self.error else "#222222")
        low, high = self.review.color_limits
        self.figure.text(.025, .012,
                         f"{self.review.dataset_year} | Source: {Path(self.review.settings['source_directory']).parent.name}/Elevation | "
                         f"Road: {self.review.road_path.name} | "
                         f"Shared colors: 0–1 = {low:g} to {high:.3f} m MHW. GIS elevations are unchanged.",
                         fontsize=8, color="#555555")
        self.figure.canvas.draw_idle()

    def on_click(self, event):
        if event.button != 1 or event.xdata is None or event.ydata is None:
            return
        toolbar = getattr(self.figure.canvas.manager, "toolbar", None)
        if toolbar and toolbar.mode:
            return
        if event.inaxes is self.map_ax:
            col, row = int(np.floor(event.xdata + .5)), int(np.floor(event.ydata + .5))
        elif event.inaxes in self.profile_axes:
            col = self.profiles[self.profile_axes.index(event.inaxes)]
            row = int(np.floor(event.xdata + .5))
        else:
            return
        if not (0 <= col < runner.ALONG_COLS and 0 <= row < len(self.review.sources[self.number])):
            return
        self.selected_profile = col
        if self.mode == "Pick dune":
            try:
                self.review.pick(self.number, row, col)
            except ValueError as exc:
                self.message = str(exc)
            else:
                self.message = (f"Picked profile {col}: D1 row {row}, D2 row {row + 1}; automatic selection overridden. Saved."
                                if self.review.picks[self.number].get(col) == row else
                                f"Cleared manual pick for profile {col}; automatic search restored. Saved.")
        elif self.mode == "Exclude":
            self.review.toggle(self.number, row, col)
            excluded = (row, col) in self.review.cells[self.number]
            self.message = f"{'Excluded' if excluded else 'Restored'} original cell: row {row}, column {col}; "
            self.message += f"elevation {self.review.sources[self.number][row, col]:.3f} m MHW. Marks saved."
        else:
            self.message = f"Inspecting alongshore profile {col}. Switch to Exclude to ignore a pixel."
        self.redraw(preserve_view=True)

    def navigate(self, delta):
        self.number = (self.number - 1 + delta) % 40 + 1
        self.message = "Pick dune: choose D1 directly. Exclude: ignore an outlier. Inspect: choose a profile. Changes autosave."
        self.redraw()

    def go_to(self, value):
        try:
            number = int(value)
            if not 1 <= number <= 40:
                raise ValueError
        except ValueError:
            self.message = "Enter a domain number from 1 to 40."
        else:
            self.number = number
        self.redraw()

    def toggle_mode(self, event=None):
        modes = ["Pick dune", "Exclude", "Inspect"]
        self.mode = modes[(modes.index(self.mode) + 1) % len(modes)]
        self.message = "Pick dune sets D1 and next landward D2; Exclude rejects a pixel; Inspect selects a profile."
        self.redraw(preserve_view=True)

    def toggle_constant_interior(self, event=None):
        try:
            self.review.toggle_constant_interior(self.number)
        except (ValueError, AssertionError) as exc:
            self.message = f"Cannot switch constant interior: {exc}. Previous setting retained."
        else:
            constant = self.review.settings["use_const_interior"][str(self.number)]
            behavior = "one shared interior boundary" if constant else "a separate interior boundary for each profile"
            self.message = f"Constant interior {'ON' if constant else 'OFF'}: {behavior}. Saved. Undo restores the previous setting."
        self.redraw(preserve_view=True)

    def undo(self, event=None):
        number = self.review.undo()
        if number is not None:
            self.number = number
        self.message = "Last change undone." if number else "Nothing to undo."
        self.redraw()

    def reset(self, event=None):
        self.review.reset(self.number)
        self.message = "Cleared manual picks and exclusions and restored this domain's base constant-interior setting; Undo can restore changes."
        self.redraw()

    def save(self, event=None):
        self.review.save()
        self.message = f"Saved picks, exclusions, and interior settings: {self.review.marks_path}"
        self.redraw(preserve_view=True)

    def export(self, event=None):
        self.message = "Validating all domains and exporting a new run…"
        self.redraw(preserve_view=True)
        self.figure.canvas.draw()
        try:
            destination = self.review.export()
        except (ValueError, AssertionError) as exc:
            self.message = f"Export stopped: {exc}. Existing runs are unchanged."
        else:
            # Save the currently edited figure as an immediate export preview.
            self.figure.savefig(destination / "plots" / f"domain_{self.number:02d}_editor.png", dpi=140)
            self.message = f"Exported new run: {destination}"
            print(self.message, flush=True)
        self.redraw(preserve_view=True)

    def compare(self, event=None):
        fig = runner.plot_domain_comparison(
            self.number, self.review.sources[self.number], self.result, self.review.roads[self.number],
            self.review.settings["dune_window_px"][str(self.number)],
            self.review.settings["use_const_interior"][str(self.number)],
            color_limits=self.review.color_limits,
            beach_threshold=runner.beach_threshold_for_domain(self.review.settings, self.number),
            berm_elevation=self.review.settings["BERM_ELEV_NAVD_M"],
            selection_rule=self.review.settings["dune_selection_rule"])
        label_editor_figure(fig, self.review, self.number, comparison=True)
        fig.show()
        if str(runner.plt.get_backend()).lower() == "webagg":
            import webbrowser
            from matplotlib.backends.backend_webagg import WebAggApplication
            webbrowser.open(f"http://127.0.0.1:{WebAggApplication.port}/{fig.number}")

    def on_key(self, event):
        if any(isinstance(widget, TextBox) and widget.capturekeystrokes for widget in self.widgets):
            return
        if event.key == "right": self.navigate(1)
        elif event.key == "left": self.navigate(-1)
        elif event.key in ("u", "ctrl+z", "cmd+z"): self.undo()
        elif event.key == "s": self.save()
        elif event.key in ("p", "e", "i"):
            self.mode = {"p": "Pick dune", "e": "Exclude", "i": "Inspect"}[event.key]
            self.message = f"Mode: {self.mode}. P: pick dune; E: exclude; I: inspect."
            self.redraw(preserve_view=True)


def label_editor_figure(figure, review, number, *, comparison=False):
    """Display the dataset year in every figure and desktop/browser header."""
    title = figure._suptitle
    title.set_text(f"{review.dataset_year} DATASET · " + title.get_text())
    if title.get_color() != "#b00020":
        title.set_color("#006a9a" if review.dataset_year == 1996 else "#a34700")
    kind = "GIS comparison" if comparison else "First Above Berm Editor"
    figure.canvas.manager.set_window_title(f"{review.dataset_year} — {kind} — Domain {number}")


def configure_browser_titles(year):
    """Label browser tabs as well as WebAgg's in-page figure headers."""
    import re
    from matplotlib.backends.backend_webagg import WebAggApplication

    class YearTitle:
        def render(self, template_name, **kwargs):
            page = self.render_string(template_name, **kwargs)
            title = f"<title>{int(year)} — First Above Berm Editor</title>".encode()
            self.finish(re.sub(rb"<title>.*?</title>", title, page, count=1, flags=re.DOTALL))

    class SingleFigurePage(YearTitle, WebAggApplication.SingleFigurePage):
        pass

    class AllFiguresPage(YearTitle, WebAggApplication.AllFiguresPage):
        pass

    WebAggApplication.SingleFigurePage = SingleFigurePage
    WebAggApplication.AllFiguresPage = AllFiguresPage


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, help="Existing review, or destination for a new source-directory review")
    parser.add_argument("--source-directory", type=Path,
                        help="Start/reopen a separate review from 40 Elevation_domain_N.npy or Elevation_2011_domain_N.npy files")
    parser.add_argument("--marks", type=Path)
    parser.add_argument("--dataset-year", type=int, choices=(1996, 2011),
                        help="Dataset identity shown in every editor title; checked against the source directory")
    parser.add_argument("--seed-run", type=Path,
                        help="Seed a new working review with matching saved picks; leave the seed run unchanged")
    parser.add_argument("--selection-rule", choices=("first_above_berm", "window_max"), default="first_above_berm",
                        help="Automatic D1 selection (default: first cell strictly above the berm)")
    parser.add_argument("--keep-manual-picks", action="store_true",
                        help="Seed the new berm-based review with earlier manual picks and exclusions")
    parser.add_argument("--berm-elevation", type=float, default=DEFAULT_BERM_ELEV_NAVD_M,
                        help="Berm elevation in meters NAVD88 (default: 1.7)")
    parser.add_argument("--road", type=Path, default=DEFAULT_ROAD,
                        help="Road GeoJSON to overlay and check (default: nc12hat_1996_rotated.geojson)")
    parser.add_argument("--domain", type=int, default=1, choices=range(1, 41))
    parser.add_argument("--browser", action="store_true", help="Use a local browser window instead of Tk")
    parser.add_argument("--browser-port", type=int, default=8988)
    parser.add_argument("--headless-preview", type=Path, help="Save a UI preview without opening a desktop window")
    parser.add_argument("--export", type=Path, help="Export saved marks into a new run without opening a window")
    args = parser.parse_args()
    args.run = args.run or (args.source_directory.resolve().parent / "first_above_berm_review"
                            if args.source_directory else DEFAULT_RUN)
    if args.source_directory:
        prepare_source_review(args.run, args.source_directory, road_geometry=args.road,
                              berm_elevation=args.berm_elevation, data_year=args.dataset_year, seed_run=args.seed_run)
    restored = recover_run_settings(args.run, args.marks)
    if restored:
        print(f"Recovered missing working settings from: {restored}. Saved marks preserved.", flush=True)
    marks = args.marks
    if marks is None and args.selection_rule == "first_above_berm":
        marks = berm_review_marks(args.run, keep_manual_picks=args.keep_manual_picks)
    review = Review(args.run, marks, berm_elevation=args.berm_elevation, road_geometry=args.road,
                    selection_rule=args.selection_rule, data_year=args.dataset_year)
    if args.export:
        print(review.export(args.export))
        return
    if not args.headless_preview:
        if args.browser:
            runner.plt.switch_backend("WebAgg")
            configure_browser_titles(review.dataset_year)
            runner.plt.rcParams["webagg.address"] = "127.0.0.1"
            runner.plt.rcParams["webagg.port"] = args.browser_port
            runner.plt.rcParams["webagg.open_in_browser"] = True
        else:
            try:
                runner.plt.switch_backend("TkAgg")
            except (ImportError, RuntimeError) as exc:
                raise RuntimeError("The editor needs a desktop window. Run directly in PyCharm/Terminal, "
                                   "or add --browser to use your local browser.") from exc
    runner.plt.rcParams["keymap.save"] = []  # S saves exclusions, not a figure dialog.
    editor = Editor(review, args.domain)
    if args.headless_preview:
        args.headless_preview.parent.mkdir(parents=True, exist_ok=True)
        editor.figure.savefig(args.headless_preview, dpi=140)
        runner.plt.close(editor.figure)
        print(f"UI preview: {args.headless_preview}")
    else:
        print(f"Dataset: {review.dataset_year} | Source: {review.settings['source_directory']}", flush=True)
        print(f"Run: {review.run}", flush=True)
        print(f"Dune editor: domain {args.domain}; Pick dune selects D1 and next landward D2; E switches to Exclude.", flush=True)
        print(f"Review file: {review.marks_path}", flush=True)
        runner.plt.show()


if __name__ == "__main__":
    main()
