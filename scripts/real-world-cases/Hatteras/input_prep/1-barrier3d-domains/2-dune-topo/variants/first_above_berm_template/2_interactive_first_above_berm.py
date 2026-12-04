"""
The first-above-berm dune editor: pick the two dune rows of every profile, check them by hand, export them for CASCADE.
Step 2 of 4 (order in README.md); step 4 is its --export.

    python 2_interactive_first_above_berm.py               # desktop window, domain 1
    python 2_interactive_first_above_berm.py --domain 12   # open on domain 12
    python 2_interactive_first_above_berm.py --browser     # in the browser instead
    python 2_interactive_first_above_berm.py --export      # write the reviewed dunes and interiors (no window)

On each profile, read from the ocean landward, D1 (red star) is the first cell strictly above the berm and D2 (red
circle) the next cell landward; the interior starts behind D2. Where the rule catches a spike, a pier or a data
gap, pick D1 by hand (P, or L for a straight line across many profiles) or exclude the bad cell (E). Every click
saves to <review>/outlier_review/first_above_berm/exclusions.json; reviewed ticks, notes and reasons go to
review_progress.json beside it. The elevation files are never changed. Settings: 1_site_config.py. Keys: README.md.

Original editor and method: Roya.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-02
"""
import argparse
from datetime import datetime
import json
from pathlib import Path
import pickle
import shutil

import numpy as np

import run_first_above_berm as runner
from matplotlib.widgets import Button, TextBox
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar  # scale bars

DEFAULT_RUN = runner.SOURCE.parent / "first_above_berm_review"
N_DOMAINS = runner.N_DOMAINS
# flags in the editor (orange rings; N visits them): a D1 this many cells seaward of the median D1 of its
# neighbours (this many profiles each side), or sticking up this many metres above the cell behind it and the same
# cell on both neighbouring profiles. Flags only point; they change nothing.
FLAG_SEAWARD_CELLS, FLAG_HIGHER_M, FLAG_NEIGHBOURS = 2, 1.0, 3
# why a domain was edited, one click each (keys 1-4), saved with the note in review_progress.json "tags";
# the review PDF counts them
TAGS = ("Spike", "Pier / structure", "Data gap", "Other")
TAG_ON = "#fdae6b"   # light orange, a set reason
AUTO_C = "0.45"  # the automatic D1 (first cell above the berm, before any hand edit), grey, for reference
GRID_ZOOM_CELLS = 50  # panel (g) shows the first this many model rows (Z: all)
WIDE_INLAND_CELLS = 25  # Z wide view, cells (10 m) shown landward of the most landward D1
INK, INK_MUTED = "0.15", "0.42"
TITLE_COLOR = runner.cfg.TITLE_COLOR


KEYS = ("P pick D1 | L line: two clicks set D1 on every profile between | E exclude a cell | I inspect | "
        "U undo | Z wide view | 1-4 reason for edits | R reviewed | N next domain to look at | "
        "F next flagged profile | Left/Right previous/next domain | S save (clicks also autosave)")


def ranges(numbers):  # [0, 1, 2, 5, 7, 8] -> "0–2, 5, 7–8"
    out, numbers = [], sorted(numbers)
    for n in numbers:
        if out and n == out[-1][1] + 1:
            out[-1][1] = n
        else:
            out.append([n, n])
    return ", ".join(f"{a}–{b}" if b > a else f"{a}" for a, b in out) or "none"


def figure_style():  # a clean sans-serif (Arial), not DejaVu
    runner.plt.rcParams.update({"font.family": "sans-serif",
                                "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                                "axes.edgecolor": INK, "axes.linewidth": .6, "text.color": INK,
                                "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK})


def open_review(run):
    """The review's settings.json: written on the first run, then checked against the elevation files."""
    paths = {n: runner.SOURCE / f"Elevation_domain_{n}.npy" for n in range(1, N_DOMAINS + 1)}
    for path in paths.values():
        if not path.is_file():
            raise FileNotFoundError(f"Missing {path}: check ELEVATION_DIR and N_DOMAINS in 1_site_config.py")
        values = np.load(path, allow_pickle=False)
        if values.shape != (runner.CROSS_SHORE_CELLS, runner.ALONG_COLS) or not np.isfinite(values).all():
            raise ValueError(f"Expected finite ocean-top ({runner.CROSS_SHORE_CELLS}, {runner.ALONG_COLS}) elevations "
                             f"in metres NAVD88 (1_site_config.py): {path}")
    hashes = {str(path): runner.sha256(path) for path in paths.values()}
    settings_path = run / "settings.json"
    if settings_path.exists():
        settings = json.loads(settings_path.read_text())
        if {name: settings["input_sha256"].get(name) for name in hashes} != hashes:
            raise ValueError(f"The elevation files changed since this review began. To start a new review, "
                             f"rename {run}")
        return settings
    settings = dict(
        source_directory=str(runner.SOURCE), source_files={str(n): str(path) for n, path in paths.items()},
        input_sha256=hashes, MHW_M=runner.MHW_M, BERM_ELEV_NAVD_M=runner.BERM_ELEV_NAVD_M, year=runner.YEAR,
        OCEAN_LOC="top", ALONG_COLS=runner.ALONG_COLS, cell_size_m=runner.CELL_SIZE_M, dune_rows=2,
        use_const_interior={str(n): False for n in range(1, N_DOMAINS + 1)}, road_geometry=str(runner.ROAD),
        dune_selection="First cell strictly above the berm, then its next landward cell; hand picks override D1",
        interior_export="Profile-dependent starts; two real dune rows followed by saved interior",
        dune_file_format="100 values in decameters: dune row 1 profiles 0-49, then row 2 profiles 0-49",
    )
    run.mkdir(parents=True, exist_ok=True)
    settings_path.write_text(json.dumps(settings, indent=2) + "\n")
    return settings


class NoEligibleDune(ValueError):
    pass


def validate_pick(source, row, col):
    if not isinstance(row, (int, np.integer)) or not isinstance(col, (int, np.integer)):
        raise ValueError("Dune picks must use integer GIS row and column indices")
    if not (0 <= col < source.shape[1] and 0 <= row < len(source) - 1):
        raise ValueError("Pick requires a first dune cell and its next landward cell inside the GIS grid")
    if np.any(source[row:row + 2, col] <= runner.WATER_M):
        raise ValueError("Pick requires two real elevation cells; one selected cell is water")


def masked_original(source, constant, cells, *, allow_missing=False, dune_picks=None,
                    berm_elevation=runner.BERM_ELEV_NAVD_M):
    """D1 on every profile: the hand pick, or the first cell above the berm that is not excluded (an excluded
    cell also rules out the cell in front of it, which would make it D2). Returns the one-row interior behind D1,
    D1's height above the berm, D1's row and the interior's first row, for two_real_rows()."""
    if source.ndim != 2 or source.shape[1] != runner.ALONG_COLS:
        raise ValueError(f"Expected an ocean-top source with {runner.ALONG_COLS} alongshore profiles")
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
        else:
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
    return topo[keep[0]:keep[-1] + 1], dunes, locations, starts


class Review:
    """The picks, excluded cells and review notes of every domain, and the checks that keep them valid."""

    def __init__(self, run=DEFAULT_RUN):
        self.run = Path(run).resolve()
        self.settings = open_review(self.run)
        for key, expected in (("MHW_M", runner.MHW_M), ("year", runner.YEAR)):
            if self.settings[key] != expected:
                raise ValueError(f"1_site_config.py {key} differs from this review's ({self.settings[key]}); "
                                 f"set it back or start a new review by renaming {self.run}")
        self.settings["BERM_ELEV_NAVD_M"] = runner.BERM_ELEV_NAVD_M
        self.dataset_year = runner.YEAR
        self.base_constant_interior = self.settings["use_const_interior"].copy()
        self.marks_path = self.run / "outlier_review" / "first_above_berm" / "exclusions.json"
        self.marks_path.parent.mkdir(parents=True, exist_ok=True)
        saved = json.loads(self.marks_path.read_text()) if self.marks_path.exists() else None
        self.road_path = runner.ROAD.resolve()
        self.road_hash = runner.sha256(self.road_path)
        self.cells = {n: set() for n in range(1, N_DOMAINS + 1)}
        self.picks = {n: {} for n in range(1, N_DOMAINS + 1)}
        self.history = []
        self.raw, self.sources, self.roads, self.hashes = {}, {}, {}, {}
        for number in range(1, N_DOMAINS + 1):
            path = self.source_path(number)
            self.hashes[str(path)] = runner.sha256(path)
            self.raw[number] = np.load(path).astype(float)
            self.sources[number] = np.maximum(self.raw[number] - runner.MHW_M, runner.WATER_M)
            self.roads[number] = runner.load_road_line(self.road_path, number, self.raw[number].shape)
        # one colour scale for the whole session
        self.color_limits = (min(float(source.min()) for source in self.sources.values()),
                             max(float(source.max()) for source in self.sources.values()))
        if saved is None:
            return
        if saved["source_sha256"] != self.hashes:
            raise ValueError("Saved picks belong to different elevation files")
        for domain, constant in saved.get("use_const_interior", {}).items():
            if domain not in self.base_constant_interior or type(constant) is not bool:
                raise ValueError(f"Invalid saved constant interior setting: {domain}={constant}")
            self.settings["use_const_interior"][domain] = constant
        for domain, cells in saved["excluded_cells"].items():
            number = int(domain)
            for cell in cells:
                row, col = cell["row"], cell["column"]
                if type(row) is not int or type(col) is not int or not (
                        0 <= row < len(self.sources[number]) and 0 <= col < runner.ALONG_COLS):
                    raise ValueError(f"Invalid saved cell in domain {number}: {cell}")
                self.cells[number].add((row, col))
        for domain, picks in saved.get("dune_picks", {}).items():
            number = int(domain)
            for pick in picks:
                validate_pick(self.sources[number], pick["row"], pick["column"])
                self.picks[number][pick["column"]] = pick["row"]

    def source_path(self, number):
        return Path(self.settings["source_files"][str(number)])

    def evaluate(self, number):
        constant = self.settings["use_const_interior"][str(number)]
        original = masked_original(self.sources[number], constant, self.cells[number], allow_missing=True,
                                   dune_picks=self.picks[number], berm_elevation=self.settings["BERM_ELEV_NAVD_M"])
        result = runner.two_real_rows(original, self.sources[number], constant, allow_missing=True,
                                      berm_elevation=self.settings["BERM_ELEV_NAVD_M"])
        if any(np.isfinite(row) and (int(row), col) in self.cells[number]
               for col in range(runner.ALONG_COLS) for row in result["rows"][col]):
            raise NoEligibleDune("An excluded cell is still in the dune pair")
        return result

    def flags(self, number, result=None):  # profiles to look at; nothing is changed
        """Profiles whose D1 sits more than FLAG_SEAWARD_CELLS seaward of the median D1 of the FLAG_NEIGHBOURS
        profiles on each side, or sticks up more than FLAG_HIGHER_M above the cell behind it and the same cell
        on both neighbouring profiles (a lone spike; a pick partway up a steep dune face is not flagged)."""
        result = self.evaluate(number) if result is None else result
        source = self.sources[number]
        berm = self.settings["BERM_ELEV_NAVD_M"] - runner.MHW_M
        rows = result["rows"][:, 0]
        h = np.array([source[int(r), c] - berm if np.isfinite(r) else np.nan for c, r in enumerate(rows)])
        out = {}
        for c in range(runner.ALONG_COLS):
            if not np.isfinite(rows[c]):
                continue
            near = [k for k in range(c - FLAG_NEIGHBOURS, c + FLAG_NEIGHBOURS + 1)
                    if k != c and 0 <= k < runner.ALONG_COLS and np.isfinite(rows[k])]
            if len(near) < 2:
                continue
            why = []
            if rows[c] < np.median(rows[near]) - FLAG_SEAWARD_CELLS:
                gap = np.median(rows[near]) - rows[c]
                why.append(f"D1 is {gap:.0f} cells ({runner.CELL_SIZE_M * gap:.0f} m) "
                           "seaward of its neighbours' D1")
            r = int(rows[c])  # sticks up: higher than the cell behind it and the same cell on both neighbours
            around = [source[r + 1, c]] + [source[r, k] for k in (c - 1, c + 1) if 0 <= k < runner.ALONG_COLS]
            if source[r, c] - max(around) > FLAG_HIGHER_M:
                why.append(f"D1 sticks up {source[r, c] - max(around):.1f} m above every cell around it "
                           f"({source[r, c]:.1f} m MHW vs at most {max(around):.1f} m behind and beside)")
            if why:
                out[c] = "; ".join(why)
        return out

    @property
    def progress_path(self):  # reviewed ticks, notes and reasons, beside the picks
        return self.marks_path.parent / "review_progress.json"

    def progress(self):
        try:
            return json.loads(self.progress_path.read_text())
        except FileNotFoundError:
            return {}

    def set_progress(self, number, **fields):
        data = self.progress()
        entry = data.setdefault(str(number), dict(reviewed=False, note=""))
        entry.update(fields, updated=datetime.now().isoformat(timespec="seconds"))
        temporary = self.progress_path.with_suffix(".tmp")
        temporary.write_text(json.dumps(dict(sorted(data.items(), key=lambda kv: int(kv[0]))), indent=2) + "\n")
        temporary.replace(self.progress_path)

    def todo(self):  # domains still needing a look: incomplete, or flagged and not yet reviewed
        progress = self.progress()
        out = {}
        for number in range(1, N_DOMAINS + 1):
            try:
                result = self.evaluate(number)
            except (NoEligibleDune, runner.InvalidDunePair, ValueError):
                out[number] = "invalid exclusions"
                continue
            missing = np.flatnonzero(np.any(result["dunes"] <= runner.WATER_M, axis=1))
            if missing.size:
                out[number] = "incomplete: profiles " + ", ".join(map(str, missing))
            elif not progress.get(str(number), {}).get("reviewed"):
                flags = self.flags(number, result)
                if flags:
                    out[number] = "flagged: profiles " + ", ".join(map(str, flags))
        return out

    def incomplete(self):  # domains still missing a D1 or D2 (what export sends to incomplete/)
        out = {}
        for number in range(1, N_DOMAINS + 1):
            try:
                dunes = self.evaluate(number)["dunes"]
            except (NoEligibleDune, runner.InvalidDunePair, ValueError):
                out[number] = "invalid exclusions"
                continue
            missing = np.flatnonzero(np.any(dunes <= runner.WATER_M, axis=1))
            if missing.size:
                out[number] = "profiles " + ", ".join(map(str, missing))
        return out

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

    def auto_rows(self, number):  # D1 row per profile with no picks and no exclusions (cached)
        if not hasattr(self, "_auto"):
            self._auto = {}
        if number not in self._auto:
            picks, cells = self.picks[number], self.cells[number]
            self.picks[number], self.cells[number] = {}, set()
            try:
                self._auto[number] = self.evaluate(number)["rows"][:, 0].copy()
            finally:
                self.picks[number], self.cells[number] = picks, cells
        return self._auto[number]

    def pick_many(self, number, picks):  # the Line tool; one undo step, one save
        """picks {col: row}: set D1 on each profile (replacing any pick there); cells that fail validate_pick
        (water, the grid edge) are skipped and returned."""
        good, skipped = {}, []
        for col, row in picks.items():
            try:
                validate_pick(self.sources[number], int(row), int(col))
            except ValueError:
                skipped.append(int(col))
            else:
                good[int(col)] = int(row)
        if good:
            self.remember(number)
            for col, row in good.items():
                self.picks[number][col] = row
                self.cells[number].difference_update({(row, col), (row + 1, col)})
            self.save()
        return good, skipped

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
                raise ValueError(f"Elevation file changed during this session: {path}")
        if runner.sha256(self.road_path) != self.road_hash:
            raise ValueError(f"Road geometry changed during this editor session: {self.road_path}")

    def save(self):
        self.verify_inputs()
        document = dict(
            base_run=str(self.run), dataset_year=self.dataset_year,
            updated=datetime.now().isoformat(timespec="seconds"), source_sha256=self.hashes,
            scope="Hand picks override the automatic D1; the next landward cell is D2. Excluded cells cannot be "
                  "D1 or D2. The elevation files are unchanged.",
            coordinates="Ocean-top elevation array: zero-based row = cross-shore, column = alongshore",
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
        results = {n: self.evaluate(n) for n in range(1, N_DOMAINS + 1)}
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
                domain=number, use_const_interior=self.settings["use_const_interior"][str(number)],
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
                    road_crossing_cells_omitted=lost, reason="Missing real dune cells after the picks and exclusions",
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
            direct_dune_picks={str(n): {str(col): row for col, row in sorted(picks.items())}
                               for n, picks in self.picks.items() if picks},
            incomplete_domains=[row["domain"] for row in summary if not row["extraction_complete"]],
            road_crossing_cells_omitted=sum(not row["road_elevation_unchanged"] for row in roads),
            all_road_cells_retained=all(row["road_elevation_unchanged"] for row in roads),
            all_model_ready_road_cells_retained=all(row["road_elevation_unchanged"] for row in roads
                                                    if row["extraction_complete"]),
        )
        (output / "settings.json").write_text(json.dumps(settings, indent=2) + "\n")
        self.verify_inputs()
        return output


class Editor:
    def __init__(self, review, domain=1, clean=False):
        self.review, self.number = review, domain
        self.clean = clean  # True draws the figure without controls (Save figure, the review PDF)
        self.wide_map = False  # Z: map, aerial and profile reach WIDE_INLAND_CELLS behind D1
        self.line_start = None  # Line tool, (domain, col, row) of the first click
        self.selected_profile = 25
        self.focus_problem()
        self.mode = "Pick dune"
        self.message = ("Pick dune: click the first dune cell; the next landward cell becomes row 2. "
                        "Click the same pick again to clear.")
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
        # disconnect the previous draw's buttons, or the hidden copies keep reacting to the mouse
        for widget in getattr(self, "widgets", []):
            widget.disconnect_events()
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
        self.profiles = [self.selected_profile] * 3  # the panels are redrawn by draw_check_panels
        runner.plot_domain(
            self.number, self.review.sources[self.number], self.result, self.review.roads[self.number],
            self.review.settings["use_const_interior"][str(self.number)],
            figure=self.figure, profile_columns=self.profiles, color_limits=self.review.color_limits,
            manual_picks=self.review.picks[self.number], berm_elevation=self.review.settings["BERM_ELEV_NAVD_M"],
            show_chosen_interior_start=True,
        )
        # the controls replace the base figure's footer
        self.figure._supxlabel.set_visible(False)
        # controls take the bottom fifth; a clean figure keeps only a short footer
        self.figure.set_layout_engine("constrained", rect=(0, 0.095, 1, 0.895) if self.clean else (0, 0.2, 1, 0.79))
        self.map_ax = self.figure.axes[0]
        self.profile_axes = self.figure.axes[1:4]
        self.cascade_ax, self.colorbar_ax = self.figure.axes[4], self.figure.axes[5]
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
            self.map_ax.set_title("magenta X: excluded cell", loc="right", fontsize=8, color="#9c008b")
        if self.error:
            self.figure.suptitle(f"Domain {self.number} — INVALID EXCLUSIONS\n{self.error}\n"
                                 "Showing the last valid preview; remove exclusions or Undo",
                                 color="#b00020", fontsize=13)
        if self.wide_map and not limits:  # Z, the dunes behind the beach too
            d1 = self.result["rows"][:, 0]
            d1 = d1[np.isfinite(d1)]
            if d1.size:
                n_rows = len(self.review.sources[self.number])
                self.map_ax.set_ylim(min(float(d1.max()) + WIDE_INLAND_CELLS, n_rows - 1) + .5,
                                     max(float(d1.min()) - 8, 0) - .5)
        auto, final = self.review.auto_rows(self.number), self.result["rows"][:, 0]  # automatic D1
        moved = np.flatnonzero(np.isfinite(auto) & (auto != final))
        if moved.size:
            self.map_ax.scatter(moved, auto[moved], marker="*", s=70, facecolors="none", edgecolors=AUTO_C,
                                linewidths=1, zorder=11)
        if self.line_start and self.line_start[0] == self.number:  # Line tool, the first click
            self.map_ax.scatter([self.line_start[1]], [self.line_start[2]], marker="P", s=160, color="#2171b5",
                                edgecolors="white", linewidths=1, zorder=15)
        self.draw_check_panels()
        if self.wide_map:  # wide view fills the column (cells not square)
            self.map_ax.set_aspect("auto")
        problem = self.problems().get(self.selected_profile)  # why this profile is flagged
        if problem and "FLAGGED" not in self.message:
            self.message = f"FLAGGED profile {self.selected_profile}: {problem}"
        self.draw_aerial()
        label_editor_figure(self.figure, self.review, self.number)
        self.polish()
        if self.clean:  # no controls; what was decided goes in a footer instead
            self.draw_footer()
            self.figure.canvas.draw_idle()
            return
        road_rows =runner.road_records(self.result, self.review.roads[self.number], self.review.sources[self.number])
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
        # reviewed tick, note and progress, on the line above the buttons
        progress = self.review.progress()
        entry = progress.get(str(self.number), {})
        n_done = sum(v.get("reviewed", False) for v in progress.values())
        reviewed = Button(self.figure.add_axes((.835, .128, .14, .032)),
                          f"{'REVIEWED' if entry.get('reviewed') else 'Mark reviewed (R)'}  [{n_done}/{N_DOMAINS}]",
                          color="#9ecae1" if entry.get("reviewed") else "0.85")
        reviewed.label.set_fontsize(8)
        reviewed.on_clicked(self.toggle_reviewed)
        note = TextBox(self.figure.add_axes((.56, .128, .265, .032)), "Note (Enter saves) ",
                       initial=entry.get("note", ""))
        note.label.set_fontsize(8)
        note.on_submit(self.save_note)
        self.widgets += [reviewed, note]
        # why this domain was edited (keys 1-4), and Save figure
        tags = set(entry.get("tags", []))
        self.figure.text(.025, .179, "Reason for edits:", fontsize=8.5, va="center", color=INK)
        for i, tag in enumerate(TAGS):
            on = tag in tags
            widget = Button(self.figure.add_axes((.105 + i * .083, .165, .078, .028)),
                            f"{i + 1}  {tag}", color=TAG_ON if on else "0.92")
            widget.label.set_fontsize(8)
            widget.label.set_fontweight("bold" if on else "normal")
            widget.on_clicked(lambda event, tag=tag: self.toggle_tag(tag))
            self.widgets.append(widget)
        wide = Button(self.figure.add_axes((.64, .165, .15, .028)),
                      "Wide view ON (Z)" if self.wide_map else "Wide view: see inland (Z)",
                      color="#c7e9c0" if self.wide_map else "0.92")
        wide.label.set_fontsize(8)
        wide.on_clicked(self.toggle_wide)
        self.widgets.append(wide)
        save_fig = Button(self.figure.add_axes((.835, .165, .14, .028)), "Save figure (PNG)", color="#c6dbef")
        save_fig.label.set_fontsize(8)
        save_fig.on_clicked(self.save_figure)
        self.widgets.append(save_fig)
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
        selection_summary = f"first cell above berm {self.review.settings['BERM_ELEV_NAVD_M']:g} m NAVD88"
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
                         f"{self.review.dataset_year} | "
                         f"Source: {Path(self.review.settings['source_directory']).parent.name}/Elevation | "
                         f"Road: {self.review.road_path.name} | "
                         f"Shared colors: 0–1 = {low:g} to {high:.3f} m MHW. GIS elevations are unchanged.",
                         fontsize=8, color="#555555")
        for widget in self.widgets:  # no hover highlight; in the browser each highlight redrew the whole figure
            if isinstance(widget, Button):
                widget.hovercolor = widget.color
        self.figure.canvas.draw_idle()

    def draw_check_panels(self):
        """the selected profile zoomed on beach and dune, then D1's row and the dune heights along all 50
        profiles, so a spike or a lone high cell stands out against its neighbours. Click a dot to select."""
        source = self.review.sources[self.number]
        berm = self.review.settings["BERM_ELEV_NAVD_M"] - runner.MHW_M
        rows = self.result["rows"]
        cols = np.arange(runner.ALONG_COLS)
        sel = self.selected_profile
        top, along_row, along_h = self.profile_axes
        for ax in self.profile_axes:
            ax.cla()
        cells = sorted(self.review.cells[self.number])

        # 1. the selected profile, zoomed
        z = source[:, sel]
        x = np.arange(len(z))
        land = np.flatnonzero(z > runner.SHORELINE_M)
        d1, d2 = rows[sel]
        start = (land[0] if land.size else 0) - 5
        anchor = d1 if np.isfinite(d1) else (land[0] if land.size else 0)
        stop = int(anchor) + (WIDE_INLAND_CELLS if self.wide_map else 35)  # Z widens
        for k in range(sel - FLAG_NEIGHBOURS, sel + FLAG_NEIGHBOURS + 1):
            if k != sel and 0 <= k < runner.ALONG_COLS:
                zk = source[:, k]
                top.plot(x, np.where(zk > runner.WATER_M, zk, np.nan), color="#bbbbbb", lw=.9,
                         label="neighbours, 3 each side" if k == max(sel - 1, 0) or (sel == 0 and k == 1) else None)
        a1 = self.review.auto_rows(self.number)[sel]  # automatic D1, if the final one moved
        if np.isfinite(a1) and a1 != rows[sel, 0]:
            top.plot(int(a1), z[int(a1)], "*", ms=13, mfc="none", mec=AUTO_C, mew=1.2, zorder=5,
                     label="automatic D1 (before edits)")
        top.plot(x, np.where(z > runner.WATER_M, z, np.nan), color="#222222", lw=1.6, marker=".", ms=4,
                 label=f"profile {sel}")
        top.axhline(berm, color="#666666", ls="-.", lw=1.2,
                    label=f"berm {self.review.settings['BERM_ELEV_NAVD_M']:g} m NAVD88 ({berm:.2f} m MHW)")
        top.axhline(runner.SHORELINE_M, color="#ffb000", ls=":", lw=1.2, label="shoreline, 0.5 m MHW")
        for crossing in self.review.roads[self.number].intersections(sel):
            top.axvline(crossing, color="black", ls=":", lw=1.2)
        labels = []
        for row, label in ((d1, "D1"), (d2, "D2")):
            if np.isfinite(row):
                r = int(row)
                top.plot(r, z[r], "*" if label == "D1" else "o", ms=13 if label == "D1" else 8,
                         color="red" if label == "D1" else "none", mec="red", mew=1.4, zorder=6)
                labels.append(f"{label} cell {r}: {z[r] - berm:+.2f} m vs berm")
            else:
                labels.append(f"{label}: missing")
        self.d1_d2_label = "   ".join(labels)  # shown on the title line by polish()
        problem = self.problems().get(sel)
        if problem:  # the reason goes in the message line; text in here would squeeze the layout
            if np.isfinite(d1):
                top.plot(int(d1), z[int(d1)], "o", ms=22, mfc="none", mec="#ff8c00", mew=2.2, zorder=7)
        bad = [r for r, c in cells if c == sel]
        if bad:
            top.scatter(bad, z[bad], marker="x", color="#ff26ef", s=80, linewidths=2, zorder=7, label="excluded")
        top.set_xlim(start, stop)
        shown = source[max(start, 0):stop, max(sel - FLAG_NEIGHBOURS, 0):sel + FLAG_NEIGHBOURS + 1]
        shown = shown[shown > runner.WATER_M]
        if shown.size:  # headroom so the text boxes sit above the profiles
            low, high = float(shown.min()), float(shown.max())
            top.set_ylim(low - .3, high + .75 * (high - low) + .3)
        top.set_ylabel("Elevation (m MHW)")
        top.grid(alpha=.2)
        top.legend(fontsize=7, loc="upper right", ncol=2, framealpha=.9, edgecolor="none")
        top.set_xlabel("Cross-shore cell (10 m): ocean ←   → landward", fontsize=8.5)

        # 2. where D1 sits along the shore
        shore = np.array([np.flatnonzero(source[:, c] > runner.SHORELINE_M)[0]
                          if np.any(source[:, c] > runner.SHORELINE_M) else np.nan for c in cols])
        along_row.plot(cols, shore, color="#ffb000", lw=1.5, label="shoreline (0.5 m MHW)")
        auto = self.review.auto_rows(self.number)
        if np.any(np.isfinite(auto) & (auto != rows[:, 0])):
            along_row.plot(cols, auto, color=AUTO_C, lw=1, ls="--", label="automatic D1")
        along_row.plot(cols, rows[:, 0], color="red", lw=.8, marker="o", ms=4, label="D1")
        missing = cols[~np.isfinite(rows[:, 1])]
        if missing.size:
            along_row.scatter(missing, np.nan_to_num(rows[missing, 0], nan=np.nanmin(shore)), marker="x", s=70,
                              color="black", zorder=6, label="no D2")
        along_row.axvline(sel, color="#006db5", lw=1.2, alpha=.6)
        along_row.invert_yaxis()
        along_row.set_ylabel("Cross-shore cell (10 m)")
        along_row.yaxis.set_major_locator(runner.plt.MaxNLocator(integer=True))
        along_row.grid(alpha=.2)

        # 3. dune heights along the shore
        h = np.array([[source[int(r), c] - berm if np.isfinite(r) else np.nan for r in rows[c]] for c in cols])
        if np.any(np.isfinite(auto) & (auto != rows[:, 0])):
            along_h.plot(cols, [source[int(r), c] - berm if np.isfinite(r) else np.nan for c, r in enumerate(auto)],
                         color=AUTO_C, lw=1, ls="--", label="automatic D1")
        along_h.plot(cols, h[:, 0], color="red", lw=.8, marker="*", ms=7, label="D1")
        along_h.plot(cols, h[:, 1], color="#b00020", lw=.8, marker="o", mfc="none", ms=5, label="D2")
        along_h.axhline(0, color="#666666", ls="-.", lw=1)
        along_h.axvline(sel, color="#006db5", lw=1.2, alpha=.6)
        along_h.set(ylabel="Height above berm (m)",
                    xlabel="Alongshore profile (10 m apart)" + ("" if self.clean else "; click a dot to select it"))
        along_h.grid(alpha=.2)
        for ax in (along_row, along_h):
            ax.set_xlim(-0.5, runner.ALONG_COLS - 0.5)
        flags = self.review.flags(self.number, self.result)
        if flags:
            fc = np.array(sorted(flags))
            along_row.scatter(fc, rows[fc, 0], s=160, facecolors="none", edgecolors="#ff8c00", linewidths=2,
                              zorder=7, label="flagged")
            along_h.scatter(fc, h[fc, 0], s=160, facecolors="none", edgecolors="#ff8c00", linewidths=2, zorder=7,
                            label="flagged")
        for ax in (along_row, along_h):  # legend on the title line, right; the title sits left
            ax.legend(fontsize=7, loc="lower right", bbox_to_anchor=(1, 1), ncol=4, frameon=False,
                      borderaxespad=.1, handlelength=1.5, columnspacing=1)
        self.check_axes = (along_row, along_h)

    def draw_aerial(self):
        """the domain's aerial photo above the elevation map, same cells, zoom and pan."""
        self.aerial_ax = None
        path = runner.AERIAL_DIR / f"aerial_domain_{self.number}.png"
        if not path.is_file():
            return
        if not hasattr(self, "_aerials"):
            self._aerials = {}
            source = path.with_name("SOURCE.json")
            self._aerial_label = (json.loads(source.read_text()).get("imagery", "aerial") if source.is_file()
                                  else "aerial")
        if self.number not in self._aerials:
            self._aerials[self.number] = runner.plt.imread(path)
        image = self._aerials[self.number]
        source = self.review.sources[self.number]
        limits = self.map_ax.get_xlim(), self.map_ax.get_ylim()
        sub = self.map_ax.get_subplotspec().subgridspec(2, 1)
        self.map_ax.set_subplotspec(sub[1])
        ax = self.figure.add_subplot(sub[0], sharex=self.map_ax, sharey=self.map_ax)
        ax.imshow(image, extent=(-0.5, runner.ALONG_COLS - 0.5, image.shape[0] / 10 - 0.5, -0.5),
                  interpolation="bilinear")
        ax.contour(source, levels=[runner.SHORELINE_M], colors="#ffd400", linewidths=1)
        cols = np.arange(runner.ALONG_COLS)
        auto, final = self.review.auto_rows(self.number), self.result["rows"][:, 0]  # automatic D1
        moved = np.flatnonzero(np.isfinite(auto) & (auto != final))
        if moved.size:
            ax.scatter(moved, auto[moved], marker="*", s=40, facecolors="none", edgecolors="white", linewidths=.9,
                       zorder=4)
        ax.scatter(cols, self.result["rows"][:, 0], marker="*", s=40, color="red", edgecolors="white",
                   linewidths=.4, zorder=5)
        ax.scatter(cols, self.result["rows"][:, 1], s=14, facecolors="none", edgecolors="red", linewidths=.8, zorder=5)
        ax.set_aspect("auto" if self.wide_map else "equal")
        ax.set_title("" if self.wide_map else self._aerial_label, loc="right", fontsize=7.5, color=INK_MUTED)
        ax.axvline(self.selected_profile, color="#006db5", lw=1, alpha=.7)
        ax.tick_params(labelbottom=False)
        self.map_ax.set_xlim(limits[0])
        self.map_ax.set_ylim(limits[1])
        self.aerial_ax = ax

    def polish(self):
        """panel letters and plain titles, units, NAVD88 beside MHW, ocean labels and scale bars, one title
        line saying where this is and what was decided; the same in the editor, Save figure and the review PDF."""
        settings = self.review.settings
        berm_navd = settings["BERM_ELEV_NAVD_M"]
        mhw = runner.MHW_M
        top, along_row, along_h = self.profile_axes
        strip = self.draw_dune_strip()
        panels = [(self.aerial_ax, "Aerial photo"), (self.map_ax, "Elevation and the dune picks"),
                  (top, f"Profile {self.selected_profile}"),
                  (along_row, "Where D1 sits along the shore"),
                  (along_h, "Dune height along the shore"),
                  (strip, "The two dune rows the model gets"),
                  (self.cascade_ax, "Whole model grid, dune rows outlined" if self.wide_map else
                   f"Model grid, first {GRID_ZOOM_CELLS * 10} m (Z: all)")]
        letters = iter("abcdefgh")
        for ax, text in panels:
            if ax is None:
                continue
            ax.set_title("")
            ax.set_title(f"({next(letters)}) {text}", loc="left", fontsize=9.5, fontweight="bold", color=INK)
        top.set_title(getattr(self, "d1_d2_label", ""), loc="right", fontsize=8.5, color="#b00020")
        # ocean / sound go in the axis labels, off the dunes
        for ax in (self.aerial_ax, self.map_ax):
            if ax is not None:
                bar = AnchoredSizeBar(ax.transData, 10, "100 m", "lower left", pad=.3, borderpad=.4, sep=2,
                                      size_vertical=.25, color=INK, frameon=True, fontproperties=dict(size=7.5))
                bar.patch.set(facecolor="white", alpha=.8, edgecolor="none")
                ax.add_artist(bar)
        self.map_ax.set(xlabel="Alongshore profile (10 m apart)", ylabel="Cross-shore cell (10 m), ocean ↑")
        for ax in (self.map_ax, self.aerial_ax, self.cascade_ax):
            if ax is not None:
                ax.yaxis.set_major_locator(runner.plt.MaxNLocator(integer=True))
        if self.aerial_ax is not None:
            self.aerial_ax.set_ylabel("Cross-shore cell (10 m), ocean ↑")
        self.cascade_ax.set(xlabel="Alongshore profile (10 m apart)",
                            ylabel="Model cross-shore cell (10 m): ocean ↑, sound ↓")
        self.colorbar_ax.set_ylabel("Elevation (m above MHW)")
        top.secondary_yaxis("right", functions=(lambda y: y + mhw, lambda y: y - mhw)).set_ylabel(
            "m NAVD88", color=INK_MUTED)
        along_h.secondary_yaxis("right", functions=(lambda y: y + berm_navd, lambda y: y - berm_navd)).set_ylabel(
            "m NAVD88", color=INK_MUTED)
        if self.error:  # keep the red INVALID title
            return
        entry = self.review.progress().get(str(self.number), {})
        n_picks, n_cells = len(self.review.picks[self.number]), len(self.review.cells[self.number])
        status = (f"Reviewed {entry.get('reviewed_on') or entry.get('updated', '')[:10]}".rstrip()
                  if entry.get("reviewed") else "Not reviewed yet")
        edits = ("no hand edits" if not (n_picks or n_cells) else
                 f"{n_picks} hand pick{'s' * (n_picks != 1)}, {n_cells} excluded cell{'s' * (n_cells != 1)}")
        tags = entry.get("tags", [])
        title = self.figure._suptitle
        title.set_text(f"GIS domain {self.number} of {N_DOMAINS}  ·  {self.review.dataset_year} start  ·  "
                       f"dunes: first cell above the berm ({berm_navd:g} m NAVD88 = {berm_navd - mhw:.2f} m MHW)\n"
                       f"{status}  ·  {edits}" + (f"  ·  reason: {', '.join(tags)}" if tags else ""))
        title.set_fontsize(12.5)
        title.set_color(TITLE_COLOR)

    def draw_dune_strip(self):
        """the two dune rows magnified above the model grid (in the grid they are 2 rows of ~160), on the same
        colours, with the selected profile marked; the rows are outlined in the grid below. Click selects a profile."""
        image = self.cascade_ax.images[0]
        rows = np.asarray(image.get_array())[:2]
        sub = self.cascade_ax.get_subplotspec().subgridspec(2, 1, height_ratios=[1, 7], hspace=.02)
        self.cascade_ax.set_subplotspec(sub[1])
        ax = self.figure.add_subplot(sub[0], sharex=self.cascade_ax)
        ax.imshow(rows, cmap=image.cmap, norm=image.norm, aspect="auto", interpolation="nearest",
                  extent=(-0.5, runner.ALONG_COLS - 0.5, 1.5, -0.5))
        ax.set_yticks([0, 1], ["D1 front", "D2 back"], fontsize=8)
        ax.tick_params(labelbottom=False)
        ax.axvline(self.selected_profile, color="#006db5", lw=1.4)
        for spine in ax.spines.values():
            spine.set(edgecolor="red", linewidth=1.6)
        self.cascade_ax.add_patch(runner.plt.Rectangle((-0.5, -0.5), runner.ALONG_COLS, 2, fill=False,
                                                       edgecolor="red", linewidth=1.1, zorder=10))
        if not self.wide_map:  # the dune rows and the island just behind them; Z shows it all
            n_rows = np.asarray(image.get_array()).shape[0]
            self.cascade_ax.set_ylim(min(GRID_ZOOM_CELLS, n_rows) - 0.5, -0.5)
        self.check_axes = (*getattr(self, "check_axes", ()), ax)
        self.dune_strip_ax = ax
        return ax

    def draw_footer(self):
        """clean figure only: the note, the flags and the hand edits, then the source line."""
        entry = self.review.progress().get(str(self.number), {})
        flags = self.review.flags(self.number, self.result)
        picks = sorted(self.review.picks[self.number])
        lines = []
        if entry.get("note"):
            lines.append(f"Note: {entry['note']}")
        lines.append("Flagged by the editor (orange rings): " +
                     ranges(flags) + "      Hand-picked D1, profiles: " + ranges(picks) +
                     "      Excluded cells: " + str(len(self.review.cells[self.number])))
        self.figure.text(.025, .055, "\n".join(lines), fontsize=9, va="center", color=INK,
                         bbox=dict(facecolor="#f3f3f3", edgecolor="none", pad=4))
        self.figure.text(.025, .012,
                         f"Elevation: {self.review.dataset_year} DEM profiles, "
                         f"10 m cells; road: {self.review.road_path.name}; MHW = NAVD88 − {runner.MHW_M:g} m. "
                         f"D1 (red star) is the first cell above the berm on each profile, D2 (red circle) the next "
                         f"landward cell; open grey/white star or dashed grey line: where the tool put D1 before "
                         f"hand edits. Drawn {datetime.now():%Y-%m-%d}.", fontsize=7.5, color=INK_MUTED)

    def toggle_wide(self, event=None):  # Z key / Wide view button
        self.wide_map = not self.wide_map
        self.message = (f"Wide view: map, aerial and profile show {WIDE_INLAND_CELLS * 10} m behind D1. Z again: beach."
                        if self.wide_map else "Beach view. Z: wide view.")
        self.redraw()

    def toggle_tag(self, tag):  # reason buttons / keys 1-4
        tags = list(self.review.progress().get(str(self.number), {}).get("tags", []))
        tags = [t for t in tags if t != tag] if tag in tags else [t for t in TAGS if t in tags + [tag]]
        self.review.set_progress(self.number, tags=tags)
        self.message = f"Domain {self.number} reasons: {', '.join(tags) or 'none'}. Saved."
        self.redraw(preserve_view=True)

    def save_figure(self, event=None):  # this view without the controls, as a PNG for slides or a meeting
        folder = self.review.marks_path.parent / "figures"
        folder.mkdir(exist_ok=True)
        path = folder / (f"{self.review.dataset_year}_GIS{self.number:02d}_profile{self.selected_profile:02d}_"
                         f"{datetime.now():%Y%m%d_%H%M%S}.png")
        size = self.figure.get_size_inches().copy()
        self.clean = True
        try:
            self.figure.set_size_inches(17, 9.5, forward=False)
            self.redraw(preserve_view=True)
            self.figure.savefig(path, dpi=200)
        finally:
            self.clean = False
            self.figure.set_size_inches(size, forward=False)
        self.message = f"Figure saved: {path}"
        print(self.message, flush=True)
        self.redraw(preserve_view=True)

    def on_click(self, event):
        if event.button != 1 or event.xdata is None or event.ydata is None:
            return
        toolbar = getattr(self.figure.canvas.manager, "toolbar", None)
        if toolbar and toolbar.mode:
            return
        if event.inaxes in getattr(self, "check_axes", ()):  # select a profile from the along-shore panels
            self.selected_profile = int(np.clip(np.floor(event.xdata + .5), 0, runner.ALONG_COLS - 1))
            self.message = (f"Profile {self.selected_profile} selected. Click a cell in the top profile or on the map "
                            "to act on it.")
            self.redraw(preserve_view=True)
            return
        if event.inaxes is self.map_ax or (event.inaxes is not None and event.inaxes is self.aerial_ax):  # aerial too
            col, row = int(np.floor(event.xdata + .5)), int(np.floor(event.ydata + .5))
        elif event.inaxes in self.profile_axes:
            col = self.profiles[self.profile_axes.index(event.inaxes)]
            row = int(np.floor(event.xdata + .5))
        else:
            return
        if not (0 <= col < runner.ALONG_COLS and 0 <= row < len(self.review.sources[self.number])):
            return
        self.selected_profile = col
        if self.mode == "Line":  # two clicks set D1 on every profile between, on a straight line
            if self.line_start is None or self.line_start[0] != self.number:
                self.line_start = (self.number, col, row)
                self.message = (f"Line: start at profile {col}, cell {row}. Now click where the line ends "
                                "(any profile). L again or another mode cancels.")
            else:
                _, c0, r0 = self.line_start
                self.line_start = None
                lo, hi = sorted((c0, col))
                cols = range(lo, hi + 1)
                rows = np.rint(np.interp(cols, [c0, col] if c0 <= col else [col, c0],
                                         [r0, row] if c0 <= col else [row, r0])).astype(int)
                good, skipped = self.review.pick_many(self.number, dict(zip(cols, rows)))
                self.message = (f"Line: D1 set on profiles {lo}-{hi} ({len(good)} profiles)"
                                + (f"; skipped {skipped} (water)" if skipped else "")
                                + ". Saved. U undoes the whole line.")
        elif self.mode == "Pick dune":
            try:
                self.review.pick(self.number, row, col)
            except ValueError as exc:
                self.message = str(exc)
            else:
                self.message = (f"Picked profile {col}: D1 row {row}, D2 row {row + 1}; automatic selection "
                                "overridden. Saved."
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
        self.number = (self.number - 1 + delta) % N_DOMAINS + 1
        self.selected_profile = 25
        self.focus_problem()
        self.message = ("Pick dune: choose D1 directly. Exclude: ignore an outlier. Inspect: choose a profile. "
                        "N: next incomplete. Changes autosave.")
        self.redraw()

    def problems(self):  # {profile: reason} for this domain: no D2, or flagged
        out = {int(c): "no D2: the cell behind D1 is water (D1 is probably a spike)"
               for c in np.flatnonzero(~np.isfinite(self.result["rows"][:, 1])
                                       & np.isfinite(self.result["rows"][:, 0]))}
        for c, why in self.review.flags(self.number, self.result).items():
            out.setdefault(c, why)
        return dict(sorted(out.items()))

    def focus_problem(self):  # on arriving at a domain, select its first problem profile
        try:
            self.result = self.review.evaluate(self.number)
        except (NoEligibleDune, runner.InvalidDunePair, ValueError):
            return
        problems = self.problems()
        if problems:
            self.selected_profile = next(iter(problems))

    def next_problem(self):  # F key: next problem profile in this domain
        problems = self.problems()
        if not problems:
            self.message = f"Domain {self.number}: no flagged or incomplete profiles."
        else:
            self.selected_profile = next((c for c in problems if c > self.selected_profile), next(iter(problems)))
            self.message = (f"Profile {self.selected_profile}: {problems[self.selected_profile]}. "
                            "F: next in this domain.")
        self.redraw(preserve_view=True)

    def next_incomplete(self):  # N key: next domain that is incomplete, or flagged and not yet reviewed
        todo = self.review.todo()
        if not todo:
            self.message = "Nothing left to look at: no incomplete domains and no unreviewed flags."
        else:
            self.number = next((n for n in sorted(todo) if n > self.number), min(todo))
            self.focus_problem()
            self.message = (f"Domain {self.number}: {todo[self.number]}. "
                            f"{len(todo)} to look at: {', '.join(map(str, sorted(todo)))}. N: next.")
        self.redraw()

    def toggle_reviewed(self, event=None):  # R key / Reviewed button
        done = not self.review.progress().get(str(self.number), {}).get("reviewed", False)
        self.review.set_progress(self.number, reviewed=done,
                                 reviewed_on=datetime.now().strftime("%Y-%m-%d") if done else None)
        self.message = f"Domain {self.number} marked {'REVIEWED' if done else 'not reviewed'}. Saved."
        self.redraw(preserve_view=True)

    def save_note(self, text):  # note box (Enter saves)
        if text != self.review.progress().get(str(self.number), {}).get("note", ""):
            self.review.set_progress(self.number, note=text)
            self.message = f"Note saved for domain {self.number}."

    def go_to(self, value):
        try:
            number = int(value)
            if not 1 <= number <= N_DOMAINS:
                raise ValueError
        except ValueError:
            self.message = f"Enter a domain number from 1 to {N_DOMAINS}."
        else:
            self.number = number
            self.selected_profile = 25
            self.focus_problem()
        self.redraw()

    def toggle_mode(self, event=None):
        modes = ["Pick dune", "Line", "Exclude", "Inspect"]
        self.line_start = None
        self.mode = modes[(modes.index(self.mode) + 1) % len(modes)]
        self.message = ("Pick dune sets D1 and next landward D2; Line: click a start and an end cell, D1 on every "
                        "profile between; Exclude rejects a pixel; Inspect selects a profile.")
        self.redraw(preserve_view=True)

    def toggle_constant_interior(self, event=None):
        try:
            self.review.toggle_constant_interior(self.number)
        except (ValueError, AssertionError) as exc:
            self.message = f"Cannot switch constant interior: {exc}. Previous setting retained."
        else:
            constant = self.review.settings["use_const_interior"][str(self.number)]
            behavior = "one shared interior boundary" if constant else "a separate interior boundary for each profile"
            self.message = (f"Constant interior {'ON' if constant else 'OFF'}: {behavior}. Saved. "
                            "Undo restores the previous setting.")
        self.redraw(preserve_view=True)

    def undo(self, event=None):
        number = self.review.undo()
        if number is not None:
            self.number = number
        self.message = "Last change undone." if number else "Nothing to undo."
        self.redraw()

    def reset(self, event=None):
        self.review.reset(self.number)
        self.message = ("Cleared manual picks and exclusions and restored this domain's base constant-interior "
                        "setting; Undo can restore changes.")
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
            self.review.settings["use_const_interior"][str(self.number)],
            color_limits=self.review.color_limits, berm_elevation=self.review.settings["BERM_ELEV_NAVD_M"])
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
        elif event.key == "n": self.next_incomplete()
        elif event.key == "r": self.toggle_reviewed()
        elif event.key == "f": self.next_problem()
        elif event.key == "z": self.toggle_wide()
        elif event.key in [str(i + 1) for i in range(len(TAGS))]: self.toggle_tag(TAGS[int(event.key) - 1])
        elif event.key in ("p", "e", "i", "l"):
            self.mode = {"p": "Pick dune", "e": "Exclude", "i": "Inspect", "l": "Line"}[event.key]
            self.line_start = None
            self.message = (f"Mode: {self.mode}. P: pick dune; L: line (two clicks); E: exclude; I: inspect."
                            + (" Click where the line starts." if self.mode == "Line" else ""))
            self.redraw(preserve_view=True)


def label_editor_figure(figure, review, number, *, comparison=False):
    """Display the dataset year in every figure and desktop/browser header."""
    title = figure._suptitle
    title.set_text(f"{review.dataset_year} DATASET · " + title.get_text())
    if title.get_color() != "#b00020":
        title.set_color(TITLE_COLOR)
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
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--domain", type=int, default=1, choices=range(1, N_DOMAINS + 1))
    parser.add_argument("--browser", action="store_true", help="open in the browser instead of a desktop window")
    parser.add_argument("--export", type=Path, nargs="?", const="auto",
                        help="write the reviewed dunes and interiors (no window); default: <review>/.../exports/<time>")
    parser.add_argument("--headless-preview", type=Path, help="save the editor as a PNG without opening a window")
    parser.add_argument("--clean", action="store_true",
                        help="with --headless-preview: without the controls, as Save figure and the review PDF draw it")
    args = parser.parse_args()
    review = Review()
    if args.export:
        print(review.export(None if str(args.export) == "auto" else args.export))
        return
    if not args.headless_preview:
        if args.browser:
            runner.plt.switch_backend("WebAgg")
            configure_browser_titles(review.dataset_year)
            runner.plt.rcParams["webagg.address"] = "127.0.0.1"
            runner.plt.rcParams["webagg.port"] = runner.cfg.BROWSER_PORT
            runner.plt.rcParams["webagg.open_in_browser"] = True
        else:
            try:
                runner.plt.switch_backend("TkAgg")
            except (ImportError, RuntimeError) as exc:
                raise RuntimeError("The editor needs a desktop window: run it from a terminal, "
                                   "or add --browser to use your browser.") from exc
    figure_style()
    # matplotlib's own keys overlap the editor's (P pan, R home, F fullscreen, arrows); pan and zoom stay on the toolbar
    for key in [k for k in runner.plt.rcParams if k.startswith("keymap.")]:
        runner.plt.rcParams[key] = []
    editor = Editor(review, args.domain, clean=args.clean)
    if args.headless_preview:
        args.headless_preview.parent.mkdir(parents=True, exist_ok=True)
        editor.figure.savefig(args.headless_preview, dpi=140)
        runner.plt.close(editor.figure)
        print(f"UI preview: {args.headless_preview}")
        return
    todo = review.todo()
    done = sum(v.get("reviewed", False) for v in review.progress().values())
    print(f"\n{runner.SITE}, {review.dataset_year}: {N_DOMAINS} domains, {done} reviewed. Keys: {KEYS}\n"
          f"To look at ({len(todo)}): " + ("; ".join(f"{n}: {why}" for n, why in sorted(todo.items())) or "none")
          + f"\nPicks save to {review.marks_path}\nClose the window to stop.", flush=True)
    runner.plt.show()


if __name__ == "__main__":
    main()
