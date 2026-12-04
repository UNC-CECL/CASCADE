"""
Run provenance, output-directory guarding, and the cross-run table.

    from cascade_pipeline.run_registry import find_run_dir, guard_run_dir, scan_runs

Where a run is filed, what code made it, and one row per run read from every run's
metadata (scan_runs; there is no run_index.csv since 2026-10-23). Details: scripts/cascade_pipeline/README.md.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-09-29
"""

import datetime
import hashlib
import json
import re
import subprocess
import shutil
from pathlib import Path

from cascade_pipeline.run_layout import SUBFOLDERS
from cascade_pipeline.run_names import other_spellings

import numpy as np
import pandas as pd

# Files whose presence alone does not make a run directory non-empty
_IGNORABLE_NAMES = {".gitkeep", ".gitignore", ".DS_Store", "Thumbs.db"}

# Files a run writes back into the repository, so they do not count as uncommitted code
EXCLUDED_FROM_DIRTY = (
    "data/hatteras_init/Hatteras-CASCADE-parameters.yaml",
)


def git_provenance(repo_root):
    """Records which commit produced a run, and whether the tree was clean.

    A dirty tree is not an error -- most runs happen mid-edit -- but it does
    mean the commit hash alone will not reproduce the run, so the flag is
    recorded beside it rather than inferred later.

    ONE PATH IS EXCLUDED, AND WITHOUT IT THE FLAG IS USELESS.
    data/hatteras_init/Hatteras-CASCADE-parameters.yaml is TRACKED and is
    REWRITTEN BY EVERY CASCADE CONSTRUCTION -- it is the shared file behind
    the "never run two sweep orchestrators at once" rule. So the moment any
    run starts the tree is dirty and stays dirty, and `dirty` was True on
    every report this pipeline had ever written, including runs whose code
    was fully committed. A flag that cannot be False carries no information.

    Excluding it makes DIRTY TREE mean what it is read as meaning:
    uncommitted CODE or INPUTS, not the run's own scratch output. Found
    2026-08-31, when five relocation comparisons were stamped DIRTY TREE and
    the only run-relevant dirty paths turned out to be this yaml and one
    benign helper addition.

    Anything else volatile that a run writes back into the repository belongs
    in EXCLUDED_FROM_DIRTY too -- otherwise it re-breaks the flag silently.

    Args:
        repo_root: Path to the repository root.

    Returns:
        A dict with commit, branch and dirty. Values are the string "unknown"
        (and dirty None) if git is unavailable or this is not a repository, so
        provenance capture can never be the thing that fails a run.
    """
    def _git(*args):
        return subprocess.run(
            ["git", *args], cwd=str(repo_root), capture_output=True,
            text=True, timeout=15, check=True).stdout.strip()

    try:
        return {
            "commit": _git("rev-parse", "HEAD"),
            "branch": _git("rev-parse", "--abbrev-ref", "HEAD"),
            "dirty": bool(_git("status", "--porcelain", "--", ".",
                               *(f":!{path}" for path in EXCLUDED_FROM_DIRTY))),
        }
    except (subprocess.SubprocessError, OSError):
        return {"commit": "unknown", "branch": "unknown", "dirty": None}


# The route_overwash axis-swap fix (2026-09-24): the corrected line, looked for in Barrier3D's source
_OVERWASH_FIXED = "Elevation[TS, d + 1: d + 10, i]"
_OVERWASH_BUGGED = "Elevation[TS, i, d + 1: d + 10]"


def barrier3d_provenance():
    """Which Barrier3D a run used, and whether it carries the overwash fix.

    Barrier3D is installed editable, so the branch checked out in its own
    repository IS the model -- and CASCADE's git_provenance cannot see it. A
    `git checkout master` there would silently put every later run back on the
    indexing bug. This records the branch, commit and dirty flag, and checks
    the SOURCE OF THE MODULE ACTUALLY IMPORTED, not the file on disk, for the
    fixed line.

    Returns:
        A dict with branch, commit, dirty and route_overwash_fix (True, False,
        or None if the source could not be read). Never raises: provenance
        capture must not be what fails a run.
    """
    out = {"branch": "unknown", "commit": "unknown", "dirty": None,
           "route_overwash_fix": None, "gap_momentum_fix": None,
           "per_cell_ceiling": None}
    try:
        import inspect
        import barrier3d.barrier3d as _b3d
        src = inspect.getsource(_b3d)
        out["route_overwash_fix"] = (True if _OVERWASH_FIXED in src
                                     else False if _OVERWASH_BUGGED in src else None)
        # The 2026-09-28 adoption (hatteras/adopted): the three overwash fixes and per-cell dune ceilings
        _fixed = ["Discharge[:, 0, start:stop + 1] = Qdune" in src,
                  "C = 0  # Initialize" not in src,
                  "if i == len(Dow) or Dow[i] - Dow[i - 1] != 1:" in src]
        out["gap_momentum_fix"] = True if all(_fixed) else False if not any(_fixed) else None
        out["per_cell_ceiling"] = "_DuneCeilingFromStart" in src
        repo = Path(_b3d.__file__).resolve().parents[1]
        g = git_provenance(repo)
        out.update(branch=g["branch"], commit=g["commit"], dirty=g["dirty"])
    except Exception:          # noqa: BLE001 -- see Returns
        pass
    return out


def values_digest(mapping, length=12):
    """Fingerprints a {domain: rate} mapping.

    A preset's NAME and its VALUES are separate facts. The source/sink table
    is edited between runs -- re-solving an end domain, testing a different
    edge value -- while the preset keeps the name "edgeBE", so a run that
    records only the name cannot be told apart from the trial before it. Two
    scalar columns cover the end domains; this covers everything else,
    including the interior domains of a 90-domain calibrated fit that no
    column carries.

    Args:
        mapping: Mapping of domain id to rate.
        length: Characters of hex digest to keep. 12 is ~10^-14 collision
            odds over any realistic number of runs.

    Returns:
        A hex string, or "empty" when the mapping is empty -- a preset that
        imposes nothing has nothing to fingerprint, and saying so directly
        beats a hash of the empty string that looks like a real value.
    """
    if not mapping:
        return "empty"
    # Sorted and formatted, not hashed off repr(): dict order and float repr must not change an identity
    payload = ";".join(f"{key}:{float(value):.6g}"
                       for key, value in sorted(mapping.items()))
    return hashlib.sha1(payload.encode("utf-8")).hexdigest()[:length]


# Where a run lives

# The pre-09-16 path spelling, with an optional arm component; resolved here and nowhere else

# The tree (2026-09-16): filed by purpose

# The tree since 2026-12-04 (Hannah): three folders, raw_runs/README.md
#   hindcast/<window>/<rerun>/<period>/<preset>/<run>    the main runs; <window>/CURRENT.md names the rerun to trust
#   experiments/<YYYY-MM-DD>-<topic>-<question>/[...]/<period>/<preset>/<run>    live studies, flat
#   _archive/<YYYY-MM-DD>-<topic>-<question>/...         finished studies, moved whole from experiments/
# Everything filed before 2026-12-04 was moved to _archive/; _archive/MOVED_2026-12-04.csv maps each old
# path to its new one, and find_run_dir follows it, so an old (kind, tag) still finds its run.

KINDS = ("matrix", "sensitivity", "experiment", "version", "archive", "dune-storm-response")
MATRIX_KIND = "matrix"
KIND_DIR = {
    "matrix": "hindcast",
    # Sensitivity cells, version comparisons and dune work are experiments now; the kinds are kept for callers
    "sensitivity": "experiments",
    "experiment": "experiments",
    "version": "experiments",
    "archive": "_archive",
    "dune-storm-response": "experiments",
}
# The folder each kind was filed under before 2026-12-04, for translating an old address
OLD_KIND_DIR = {
    "matrix": "matrix",
    "sensitivity": "sensitivity",
    "experiment": "experiments",
    "version": "versions",
    "archive": "archive",
    "dune-storm-response": "dune-storm-response",
}
# Which kind a top-level folder holds, for reading a run's place in the tree
FOLDER_KIND = {"hindcast": MATRIX_KIND, "experiments": "experiment", "_archive": "archive"}
# The hindcast windows, and the folder each one's reruns sit in
HINDCAST_WINDOWS = {"1996_2009": "1-calibration-1996-2009", "2009_2025": "2-test-2009-2025"}
CURRENT_FILE = "CURRENT.md"
MOVED_TABLE = Path("_archive") / "MOVED_2026-12-04.csv"
# The legacy name of the unscoped tree, still in old index rows and call sites
CALIBRATION_ARM = "calibration"
ARMS_DIR = "arms"
SWEEPS_DIR = "sweeps"
# Trailing name tokens that mark a sensitivity cell, and the axis folder each files under
SWEEP_FAMILIES = ("waveHs", "waveTp", "waveahf", "waveasym", "rset")

# Where each pre-09-16 arm was filed on 2026-09-16
LEGACY_ARMS = {
    "offsetv1": ("version", "offsetv1"),
    "version-check/v1": ("version", "version-check/v1"),
    "version-pair/v2": ("version", "version-pair/v2"),
    "version-pair/v3": ("version", "version-pair/v3"),
    "pea1989base": ("experiment", "topography-and-domains/2026-09-02-pea-island-row-insert-control/base"),
    "pea1989basenoreloc": ("experiment", "topography-and-domains/2026-09-02-pea-island-row-insert-control/basenoreloc"),
    "behindroad-copy": ("experiment", "topography-and-domains/2026-09-08-dune-footprint-behind-road"),
    "paramsplit-check": ("experiment", "code-checks/2026-09-14-site-config-split-check/check"),
    "paramsplit-final": ("experiment", "code-checks/2026-09-14-site-config-split-check/final"),
    "paramsplit-oldcode": ("experiment", "code-checks/2026-09-14-site-config-split-check/oldcode"),
    "paramsplit-syncon": ("experiment", "code-checks/2026-09-14-site-config-split-check/syncon"),
    "probe-natural": ("experiment", "code-checks/2026-09-14-relocation-rounding-probes/natural"),
    "probe-paired": ("experiment", "code-checks/2026-09-14-relocation-rounding-probes/paired"),
    "probe-roadonly": ("experiment", "code-checks/2026-09-14-relocation-rounding-probes/roadonly"),
    "probe-unrounded": ("experiment", "code-checks/2026-09-14-relocation-rounding-probes/unrounded"),
    "probe-v1setbacks": ("experiment", "code-checks/2026-09-14-relocation-rounding-probes/v1setbacks"),
    "recode-20260914": ("experiment", "code-checks/2026-09-14-relocation-arm-rerun-new-code"),
    "currency-20260914": ("experiment", "code-checks/2026-09-14-calibrated-pair-rerun-current-code"),
}

# A period directory is exactly <4 digits>_<4 digits>; anything else under a kind is a tag
_PERIOD_DIR = re.compile(r"\d{4}_\d{4}")


def period_component(period):
    """The <start>_<end> path component, from either spelling of a period.

    Callers hold a period as a string in some places and as two integers in
    others; accepting both is what lets every call site pass what it already
    has rather than reformatting at each one.

    Args:
        period: Either "1984_2004" or a (start_year, end_year) pair.

    Returns:
        The directory component as a string.

    Raises:
        ValueError: If the string is not <4 digits>_<4 digits>, or the pair is
            not two values. A malformed period would otherwise build a path
            that cannot exist, and be reported as a missing run.
    """
    if isinstance(period, str):
        if not _PERIOD_DIR.fullmatch(period):
            raise ValueError(
                f"period {period!r} is not <start>_<end>, e.g. '1984_2004'")
        return period
    try:
        start, end = period
    except (TypeError, ValueError):
        raise ValueError(
            f"period must be '1984_2004' or (1984, 2004), got {period!r}"
        ) from None
    return f"{int(start)}_{int(end)}"


def sweep_family(run_name):
    """The sensitivity axis a run belongs to, or "" if it is a scenario run.

    Args:
        run_name: The run's derived name, which is also its directory name.

    Returns:
        One of SWEEP_FAMILIES, or "" when the trailing token names none of
        them -- which is every scenario run.
    """
    token = run_name.rpartition("_")[2]
    for family in SWEEP_FAMILIES:
        if token.startswith(family):
            return family
    return ""


def check_tag(tag):
    """Validates a tag: one to four path components joined by '/'.

    Two levels is a set and its members -- the four probes of one experiment,
    the two versions of one pair. A third level exists for one thing only:
    the steps of an iterative solve inside a member (`<set>/<member>/step2`,
    2026-09-16), so a Newton solve's history sits under the member it
    belongs to rather than beside it as `<member>-step2`, which put 26
    folders at one level for a five-member experiment. A fourth since
    2026-09-25: experiments are grouped by theme (Hannah), so a tag is
    `<theme>/<study>/<member>[/<step>]`. The value reaches
    here from an environment variable and is joined onto the output root, so
    it must not escape it.

    Args:
        tag: The tag string. None and "" mean no tag.

    Returns:
        The tag, stripped; "" for none.

    Raises:
        ValueError: If it is not one to four clean path components.
    """
    tag = (tag or "").strip()
    if not tag:
        return ""
    parts = tag.split("/")
    if ("\\" in tag or len(parts) > 4
            or any(not p or p.startswith(".") for p in parts)):
        raise ValueError(
            f"tag {tag!r} must be one to four clean path components "
            f"(<theme>/<study>/<member>/<step> at most) -- it is joined "
            f"onto the raw_runs root and "
            f"must not escape it.")
    return tag


def check_kind(kind):
    """Validates a kind, defaulting None and "" to matrix."""
    kind = (kind or MATRIX_KIND).strip()
    if kind not in KINDS:
        raise ValueError(f"kind {kind!r} is not one of {KINDS}")
    return kind


def legacy_arm_to_kind_tag(arm):
    """(kind, tag) for a pre-2026-09-16 arm name.

    Args:
        arm: The `arm` column of an old index row, or the value an old call
            site passes as arm=. None, "" and "calibration" are the matrix.

    Returns:
        (kind, tag). A wave arm (`waveHs1p2`) maps to a sensitivity cell
        under the family its name starts with; an arm in LEGACY_ARMS maps as
        that table says; anything else is an experiment tagged with the arm
        name itself, so an unknown arm still resolves somewhere sensible.
    """
    arm = (arm or "").strip()
    if not arm or arm == CALIBRATION_ARM:
        return MATRIX_KIND, ""
    if arm in LEGACY_ARMS:
        return LEGACY_ARMS[arm]
    for family in SWEEP_FAMILIES:
        if arm.startswith(family):
            return "sensitivity", family
    return "experiment", arm


def _resolve_identity(kind, tag, arm, run_name=None):
    """Normalises the three spellings a caller may use into (kind, tag).

    `arm=` wins when given, because a call site still passing it is one that
    has not been updated and means the OLD thing. For a sensitivity cell the
    tag is the axis folder, derived from the name when not given.
    """
    if kind not in (None, "") and kind not in KINDS:
        # A pre-09-16 caller passing the arm positionally, where kind now sits
        if arm not in (None, ""):
            raise ValueError(f"{kind!r} is not a kind, and arm= was also given")
        arm, kind = kind, None
    if arm is not None and arm != "":
        if kind not in (None, "", MATRIX_KIND) or tag:
            raise ValueError("pass either arm= (legacy) or kind=/tag=, not both")
        kind, tag = legacy_arm_to_kind_tag(arm)
    kind = check_kind(kind)
    tag = check_tag(tag)
    if kind == "sensitivity":
        family = sweep_family(run_name or "")
        if not tag:
            if not family:
                raise ValueError(
                    f"a sensitivity run needs an axis: {run_name!r} carries no "
                    f"sweep token and no tag was given")
            tag = family
    if kind == MATRIX_KIND and "/" in tag:
        raise ValueError(f"a hindcast run's tag is its rerun label (e.g. 2026-12-10), got {tag!r}")
    return kind, tag


def hindcast_window(period):
    """The hindcast/ folder of a period's window; "" for a period that is not a window."""
    return HINDCAST_WINDOWS.get(period_component(period), "")


def current_hindcast(raw_runs, period):
    """The rerun label a window's CURRENT.md names (a `current: <label>` line), or ""."""
    window = hindcast_window(period)
    f = Path(raw_runs) / KIND_DIR[MATRIX_KIND] / window / CURRENT_FILE
    if not window or not f.is_file():
        return ""
    m = re.search(r"^\s*current:\s*(\S+)", f.read_text(encoding="utf-8"), re.M)
    return m.group(1) if m else ""


_MOVED = {}


def moved_table(raw_runs):
    """[(old, new)] relative paths from MOVED_TABLE, longest old path first; [] when there is none."""
    f = Path(raw_runs) / MOVED_TABLE
    key = str(f)
    if key not in _MOVED:
        pairs = []
        if f.is_file():
            table = pd.read_csv(f, dtype=str).fillna("")
            pairs = [(o.strip("/"), n.strip("/")) for o, n in zip(table["old_path"], table["new_path"]) if o and n]
        _MOVED[key] = sorted(pairs, key=lambda p: -len(p[0]))
    return _MOVED[key]


def moved_path(raw_runs, path):
    """Where a pre-2026-12-04 path is now, through MOVED_TABLE; the path itself when nothing moved it."""
    root = Path(raw_runs)
    try:
        rel = Path(path).relative_to(root).as_posix()
    except ValueError:
        return Path(path)
    for old, new in moved_table(root):
        if rel == old or rel.startswith(old + "/"):
            return root / (new + rel[len(old):])
    return Path(path)


def old_preset_dir_for(raw_runs, period, preset, kind=MATRIX_KIND, tag=""):
    """Where a (kind, tag) run's preset directory was before 2026-12-04 (matrix/ carried no tag)."""
    base = Path(raw_runs) / OLD_KIND_DIR[kind]
    if tag and kind != MATRIX_KIND:
        base = base / tag
    return base / period_component(period) / preset


def preset_dir_for(raw_runs, period, preset, kind=MATRIX_KIND, tag="",
                   arm=None):
    """The directory holding every run of one period, preset, kind and tag.

    This is the runner's OUTPUT_BASE_DIR. It is the level anything that
    ENUMERATES runs works at -- the scenario grid, the relocation comparison,
    the source/sink calibration -- as against `run_dir_for`, which is for a run
    already named.

    Args:
        raw_runs: The output/raw_runs root.
        period: "1984_2004" or (1984, 2004).
        preset: Source/sink preset, e.g. "calibBE".
        kind: One of KINDS; the default is the matrix.
        tag: The experiment/version tag, or the axis for a sensitivity run.
            For a hindcast (matrix) run, the rerun label; "" reads the one
            the window's CURRENT.md names, and with none, the pre-2026-12-04
            matrix where it was archived.
        arm: LEGACY. A pre-09-16 arm name, translated through LEGACY_ARMS.

    Returns:
        The preset directory as a Path. Does not check it exists.
    """
    kind, tag = _resolve_identity(kind, tag, arm)
    if kind == MATRIX_KIND:
        window = hindcast_window(period)
        rerun = tag or current_hindcast(raw_runs, period)
        if not (window and rerun):
            # No rerun named: the old matrix/ run, wherever it was moved
            return moved_path(raw_runs, old_preset_dir_for(raw_runs, period, preset))
        return (Path(raw_runs) / KIND_DIR[kind] / window / rerun
                / period_component(period) / preset)
    base = Path(raw_runs) / KIND_DIR[kind]
    if tag:
        base = base / tag
    return base / period_component(period) / preset


def run_dir_for(raw_runs, run_name, period, preset, kind=MATRIX_KIND, tag="",
                arm=None):
    """The directory one run's output belongs in. Does not check it exists.

    The inverse of the runner's RUN_DIR, and the only place the layout is
    spelled. Use `find_run_dir` to READ a finished run; this builds the path a
    run would be WRITTEN to, which is what a writer and a collision guard need
    and what a reader should not be doing by hand.

    Args:
        raw_runs: The output/raw_runs root.
        run_name: The run's derived name, which is also its directory name.
        period: "1984_2004" or (1984, 2004).
        preset: Source/sink preset, e.g. "calibBE".
        kind: One of KINDS; the default is the matrix.
        tag: The experiment/version tag. For a sensitivity run it is derived
            from the name's token when not given.
        arm: LEGACY. A pre-09-16 arm name.

    Returns:
        The run directory as a Path.
    """
    kind, tag = _resolve_identity(kind, tag, arm, run_name)
    return preset_dir_for(raw_runs, period, preset, kind, tag) / run_name


def legacy_run_dirs_for(raw_runs, run_name, period, preset, arm=None):
    """Every place this run could sit under the two earlier layouts.

    2026-09-10 layout:  arms/<arm>/<period>/<preset>/<run>  for an arm,
                        <period>/<preset>/sweeps/<family>/<run>  for a cell,
                        <period>/<preset>/<run>  otherwise.
    Before that:        <arm>/<period>/<preset>/<run>  and  <period>/<preset>/<run>.

    Args:
        raw_runs: The output/raw_runs root.
        run_name: The run's directory name.
        period: "1984_2004" or (1984, 2004).
        preset: Source/sink preset.
        arm: The legacy arm the run was filed under; None/"" for calibration.

    Returns:
        Candidate Paths, most recent layout first. Not checked for existence.
    """
    root = Path(raw_runs)
    per = period_component(period)
    arm = (arm or "").strip()
    if arm == CALIBRATION_ARM:
        arm = ""
    family = sweep_family(run_name)
    out = []
    if arm:
        out.append(root / ARMS_DIR / arm / per / preset / run_name)
        out.append(root / arm / per / preset / run_name)
    else:
        if family:
            out.append(root / per / preset / SWEEPS_DIR / family / run_name)
        out.append(root / per / preset / run_name)
    return out


def _legacy_arm_for(kind, tag, run_name):
    """The arm name a (kind, tag) run would have carried before 09-16."""
    if kind == MATRIX_KIND:
        return ""
    if kind == "sensitivity":
        return ""            # cells sat in the calibration arm, token-named
    for arm, (k, t) in LEGACY_ARMS.items():
        if (k, t) == (kind, tag):
            return arm
    return tag


def kinds_holding(raw_runs, run_name, period, preset):
    """Every (kind, tag) under which this run exists on disk, either layout.

    A run name describes the SCENARIO, so one name can legitimately exist
    under several tags -- the matrix run and the version pair made from it.
    This is what makes that discoverable rather than a surprise: it is what
    `find_run_dir` reports when the place it was asked for holds nothing.

    Args:
        raw_runs: The output/raw_runs root.
        run_name: The run's directory name.
        period: "1984_2004" or (1984, 2004).
        preset: Source/sink preset.

    Returns:
        Sorted list of (kind, tag) pairs. Empty if the name is nowhere under
        this period and preset.
    """
    root = Path(raw_runs)
    if not root.is_dir():
        return []
    per = period_component(period)
    found = set()
    # The 2026-12-04 tree: hindcast/<window>/<rerun>/, experiments/<study>[/<member>]/, _archive/ likewise
    for folder, kind in FOLDER_KIND.items():
        top = root / folder
        if not top.is_dir():
            continue
        for child in sorted(top.iterdir()):
            if not child.is_dir():
                continue
            subdirs = [g for g in child.iterdir() if g.is_dir()]
            candidates = ([child.name] if any(_PERIOD_DIR.fullmatch(g.name) for g in subdirs)
                          else [f"{child.name}/{g.name}" for g in sorted(subdirs)])
            for tag in candidates:
                if (top / tag / per / preset / run_name).is_dir():
                    found.add((kind, tag.split("/", 1)[1] if kind == MATRIX_KIND else tag))
    # The purpose layout before 2026-12-04: kind folders holding tags, or periods directly for the matrix
    for kind, folder in OLD_KIND_DIR.items():
        if folder in FOLDER_KIND:
            continue
        top = root / folder
        if not top.is_dir():
            continue
        if kind == MATRIX_KIND:
            if (top / per / preset / run_name).is_dir():
                found.add((kind, ""))
            continue
        for child in sorted(top.iterdir()):
            if not child.is_dir() or _PERIOD_DIR.fullmatch(child.name):
                continue
            candidates = [child.name]
            if not any(_PERIOD_DIR.fullmatch(g.name) for g in child.iterdir()
                       if g.is_dir()):
                candidates = [f"{child.name}/{g.name}"
                              for g in sorted(child.iterdir()) if g.is_dir()]
            for tag in candidates:
                if (top / tag / per / preset / run_name).is_dir():
                    found.add((kind, tag))
    # The earlier layouts, translated.
    arms = [""]
    for top in ([root / ARMS_DIR] if (root / ARMS_DIR).is_dir() else []) + [root]:
        for child in sorted(top.iterdir()):
            if (not child.is_dir() or _PERIOD_DIR.fullmatch(child.name)
                    or child.name in OLD_KIND_DIR.values() or child.name in FOLDER_KIND
                    or child.name in ("forecast", ARMS_DIR) or child.name.startswith("_")):
                continue
            arms.append(child.name)
            if not any(_PERIOD_DIR.fullmatch(g.name) for g in child.iterdir()
                       if g.is_dir()):
                arms.extend(f"{child.name}/{g.name}"
                            for g in sorted(child.iterdir()) if g.is_dir())
    for arm in arms:
        if any(p.is_dir() for p in
               legacy_run_dirs_for(root, run_name, per, preset, arm)):
            found.add(legacy_arm_to_kind_tag(arm) if arm else
                      ("sensitivity", sweep_family(run_name)) if sweep_family(run_name)
                      else (MATRIX_KIND, ""))
    return sorted(found)


def find_run_dir(raw_runs, run_name, period, preset, kind=MATRIX_KIND, tag="",
                 arm=None):
    """Locates a finished run, raising with what IS on disk if it is absent.

    KIND DEFAULTS TO THE MATRIX RATHER THAN SEARCHING. A search would let a
    figure silently draw a run forced or versioned differently from the one it
    names -- exactly what the kind and tag exist to prevent. Naming nothing
    means the matrix, which is also what every call site did before arms
    existed, so routing an existing script through this cannot change which
    run it reads.

    EITHER RUN-NAME SPELLING FINDS THE RUN. Names changed on 2026-10-29
    (cascade_pipeline/run_names.py) and runs already made kept theirs, so the
    other spellings of the same design cell are tried after the one given.
    The directory returned carries the name it was made under: build file
    paths from its .name, not from the name passed in.

    Args:
        raw_runs: The output/raw_runs root.
        run_name: The run's directory name, in either spelling.
        period: "1984_2004" or (1984, 2004).
        preset: Source/sink preset.
        kind: One of KINDS. Defaults to the matrix.
        tag: The experiment/version tag, or the axis of a sensitivity cell
            (derived from the name when not given).
        arm: LEGACY. A pre-09-16 arm name; translated, and also tried at its
            old path.

    Returns:
        The run directory as a Path, which exists.

    Raises:
        FileNotFoundError: If that directory is absent. The message names the
            places the run DOES exist, so a run filed elsewhere reads as "it
            is over there" rather than as "it was never made".
    """
    directory = run_dir_for(raw_runs, run_name, period, preset, kind, tag, arm)
    for name in [run_name] + other_spellings(run_name):
        candidate = directory.with_name(name)
        if candidate.is_dir():
            return candidate
    kind, tag = _resolve_identity(kind, tag, arm, run_name)
    # Filed before 2026-12-04: its old address, through the move table
    old = moved_path(raw_runs, old_preset_dir_for(raw_runs, period, preset, kind, tag) / run_name)
    for name in [run_name] + other_spellings(run_name):
        candidate = old.with_name(name)
        if candidate.is_dir():
            return candidate
    legacy_arm = arm if arm else _legacy_arm_for(kind, tag, run_name)
    for name in [run_name] + other_spellings(run_name):
        for candidate in legacy_run_dirs_for(raw_runs, name, period, preset,
                                             legacy_arm):
            if candidate.is_dir():
                return candidate

    elsewhere = [f"{k}:{t}" if t else k
                 for k, t in kinds_holding(raw_runs, run_name, period, preset)
                 if (k, t) != (kind, tag)]
    hint = (f"\n  It exists under: {', '.join(elsewhere)} -- pass kind=/tag= "
            f"to read one of those."
            if elsewhere else
            "\n  It exists nowhere; the run has not been made.")
    where = f"{kind}:{tag}" if tag else kind
    raise FileNotFoundError(
        f"no run directory for {run_name!r} in {where}.\n  {directory}" + hint)


def find_run_dir_or_expected(raw_runs, run_name, period, preset,
                             kind=MATRIX_KIND, tag=""):
    """find_run_dir, or the path the run would have when it is absent.

    For a module-level constant: a script whose other figures do not need the
    run should not fail on import, so the error comes where the path is
    opened, and names it.

    Args:
        As find_run_dir.

    Returns:
        The run directory as a Path, which may not exist.
    """
    try:
        return find_run_dir(raw_runs, run_name, period, preset, kind, tag)
    except FileNotFoundError:
        return run_dir_for(raw_runs, run_name, period, preset, kind, tag)


def run_dir_for_index_row(raw_runs, row):
    """The run directory named by one run_index.csv row.

    The index carries `kind`, `tag`, `start_year`, `end_year` and
    `source_sink_preset` for exactly this: a row and a directory can be
    matched without either side reconstructing the other's spelling. A row
    from before 2026-09-16 carries `arm` instead, which is translated.

    Args:
        raw_runs: The output/raw_runs root.
        row: A mapping or pandas Series with run_name, start_year, end_year,
            source_sink_preset, and kind/tag (or the legacy arm).

    Returns:
        The run directory as a Path, resolved through find_run_dir so an
        unmigrated tree still answers.
    """
    kind = row["kind"] if "kind" in row and str(row["kind"]).strip() else None
    tag = row["tag"] if "tag" in row and str(row["tag"]).strip() else ""
    arm = None
    if kind is None:
        arm = row["arm"] if "arm" in row else CALIBRATION_ARM
        if isinstance(arm, float):           # NaN from pandas
            arm = CALIBRATION_ARM
    if isinstance(tag, float):
        tag = ""
    return find_run_dir(
        raw_runs, row["run_name"],
        (int(row["start_year"]), int(row["end_year"])),
        row["source_sink_preset"], kind or MATRIX_KIND, tag, arm)


def arm_component(arm):
    """LEGACY. The path component a pre-09-16 arm contributed.

    Kept only so an old caller importing it still imports. New code files by
    kind and tag; see preset_dir_for.
    """
    arm = (arm or CALIBRATION_ARM).strip()
    return "" if arm == CALIBRATION_ARM else check_tag(arm)


def sweep_component(run_name):
    """LEGACY. The sweeps/<family> component of the 2026-09-10 layout."""
    family = sweep_family(run_name)
    return f"{SWEEPS_DIR}/{family}" if family else ""


def legacy_run_dir_for(raw_runs, run_name, period, preset, arm=CALIBRATION_ARM):
    """LEGACY. The flat pre-2026-09-10 location of a run."""
    return legacy_run_dirs_for(raw_runs, run_name, period, preset, arm)[-1]


def arms_holding(raw_runs, run_name, period, preset):
    """LEGACY. Old arm names this run exists under; see kinds_holding."""
    out = []
    for kind, tag in kinds_holding(raw_runs, run_name, period, preset):
        out.append(_legacy_arm_for(kind, tag, run_name) or CALIBRATION_ARM)
    return sorted(set(out))


# The derived index

# run_index.csv restates every run's metadata; rebuilt whole, so runs can finish concurrently

INDEX_SECTION = "index row"
_LEADING_COLUMNS = ("run_name", "kind", "tag", "status", "timestamp",
                    "start_year", "end_year", "source_sink_preset")


def _kind_tag_from_path(raw_runs, run_dir):
    """(kind, tag) read off a run directory's place in the tree.

    Either layout: a purpose folder says so directly; an old arms/<arm>/ path
    or a token-named cell is translated as legacy_arm_to_kind_tag would.
    """
    rel = Path(run_dir).relative_to(raw_runs).parts
    if not rel:
        return MATRIX_KIND, ""
    if rel[0] in FOLDER_KIND:
        # hindcast/<window>/<rerun>/<period>/...: the tag is the rerun; otherwise <study parts>/<period>/...
        kind = FOLDER_KIND[rel[0]]
        i = next((k for k, part in enumerate(rel) if _PERIOD_DIR.fullmatch(part)), None)
        parts = rel[1:i] if i else rel[1:-1]
        if kind == MATRIX_KIND:
            parts = parts[1:]
        return kind, "/".join(parts)
    for kind, folder in OLD_KIND_DIR.items():
        if rel[0] == folder:
            if kind == MATRIX_KIND:
                return kind, ""
            # <folder>/<tag parts...>/<period>/<preset>/<run>
            i = next((k for k, part in enumerate(rel)
                      if _PERIOD_DIR.fullmatch(part)), None)
            tag = "/".join(rel[1:i]) if i else ""
            return kind, tag
    if rel[0] == ARMS_DIR:
        i = next((k for k, part in enumerate(rel)
                  if _PERIOD_DIR.fullmatch(part)), len(rel))
        return legacy_arm_to_kind_tag("/".join(rel[1:i]))
    if _PERIOD_DIR.fullmatch(rel[0]):
        family = sweep_family(rel[-1])
        return ("sensitivity", family) if family else (MATRIX_KIND, "")
    # Pre-09-10 loose arm: <arm parts>/<period>/...
    i = next((k for k, part in enumerate(rel)
              if _PERIOD_DIR.fullmatch(part)), len(rel))
    return legacy_arm_to_kind_tag("/".join(rel[:i]))


def run_status(kind, product, version, current_versions):
    """current / superseded / archived, for scan_runs' `status` column.

    A matrix or sensitivity run on a topography that is no longer the
    product's CURRENT is superseded: comparing it with a run made today would
    attribute the pick difference to whatever the figure is about. A version
    or experiment run is judged against nothing -- it names its own inputs
    deliberately -- and an archived run says so by where it sits.
    """
    if kind == "archive":
        return "archived"
    if kind in (MATRIX_KIND, "sensitivity"):
        want = current_versions.get(product)
        if want and version and str(version) != str(want):
            return "superseded"
    return "current"


def scan_runs(raw_runs, current_versions=None):
    """Every run under raw_runs, one row each, read from its own metadata.

    Replaces run_index.csv (removed 2026-10-23): the table is built when it is
    asked for, so it cannot drift from what is on disk. A run's row is the
    "index row" section of its metadata, plus kind and tag from where it sits
    and a status. A run with no such section (made before 2026-09-16) gets its
    identity columns only.

    Args:
        raw_runs: The output/raw_runs root.
        current_versions: {topo_product: CURRENT 2-dune-topo version}, for the
            status column. None asks hat_topo_version.

    Returns:
        A DataFrame of strings, as the CSV used to read, identity columns first.
    """
    raw_runs = Path(raw_runs)
    if current_versions is None:
        from site_layer.hat_topo_version import current_topo_versions
        current_versions = current_topo_versions()

    rows = []
    for meta in sorted(raw_runs.rglob("*_run_metadata.json")):
        try:
            data = json.loads(meta.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            continue
        run_dir = meta.parent
        kind, tag = _kind_tag_from_path(raw_runs, run_dir)
        if INDEX_SECTION in data:
            row = dict(data[INDEX_SECTION])
        else:
            ident = data.get("identity", {})
            row = {
                "run_name": str(ident.get("run_name") or run_dir.name),
                "timestamp": ident.get("timestamp", ""),
                "start_year": data.get("period", {}).get("start_year", ""),
                "end_year": data.get("period", {}).get("end_year", ""),
                "source_sink_preset": data.get("source/sink", {}).get("preset", ""),
                "Hs_m": data.get("wave climate", {}).get("wave_height_m", ""),
                "topo_product": ident.get("topo_product", ""),
                "topo_dune_version": ident.get("topo_dune_version", "")}
        row.pop("arm", None)
        row["kind"], row["tag"] = kind, tag
        row["status"] = run_status(kind, row.get("topo_product", ""),
                                   row.get("topo_dune_version", ""),
                                   current_versions)
        rows.append(row)

    # Column order: identity first, then first-seen order
    columns = list(_LEADING_COLUMNS)
    for row in rows:
        for column in row:
            if column not in columns:
                columns.append(column)
    rows.sort(key=lambda r: tuple(str(r.get(k, "")) for k in
                                  ("start_year", "kind", "tag", "source_sink_preset",
                                   "run_name")))
    # As text, as the CSV read: callers compare and parse values themselves
    return pd.DataFrame(
        [{c: ("" if r.get(c) is None else str(r.get(c))) for c in columns} for r in rows],
        columns=columns, dtype=str)


def run_dir_contents(run_dir):
    """Lists what a run directory holds that counts as output.

    The single definition of "this directory holds a result", so the guard
    below and anything reporting on it cannot disagree about whether a stray
    .gitkeep means the directory is occupied.

    Args:
        run_dir: Directory to inspect. Need not exist.

    Returns:
        Sorted list of Paths, empty if the directory is absent or holds
        nothing but ignorable files.
    """
    run_dir = Path(run_dir)
    if not run_dir.exists():
        return []
    return sorted(p for p in run_dir.glob("*")
                  if p.name not in _IGNORABLE_NAMES)


def guard_run_dir(run_dir, overwrite=False):
    """Refuses to write into a run directory that already holds output.

    Called before the model is stepped, not after, so a name collision costs
    nothing. Overwriting is what makes a paired comparison quietly wrong: the
    baseline the groin run measures against is resolved by directory name, so
    replacing one run's outputs silently redefines the other run's answer.
    That is why the default refuses rather than asks.

    With overwrite=True the directory is EMPTIED, not written over in place.
    Writing over in place leaves behind any file the previous run produced and
    the new one does not -- a difference GIF from a run that had a paired
    baseline, a road summary from a run whose roadway manager was on -- and a
    leftover file in a run directory is indistinguishable from a current one.
    Emptying first means the directory holds exactly one run's output.

    Args:
        run_dir: Directory this run will write to.
        overwrite: True to empty the directory and reuse it. Intended for
            iterating on one scenario -- tweak a value, re-run, read the
            figures, tweak again -- where only the current state matters. The
            previous run's output is deleted and is NOT recoverable.

    Returns:
        The run_dir as a Path, created if it did not exist.

    Raises:
        RuntimeError: If the directory holds output and overwrite is False,
            or if overwrite is True and the directory holds a subdirectory
            that is not one of the run's own (run_layout.SUBFOLDERS plus
            gif_frames). An unexpected subdirectory means this is not the
            directory it is taken to be, and deleting its contents is
            refused rather than guessed at.
    """
    run_dir = Path(run_dir)
    existing = run_dir_contents(run_dir)

    if existing and not overwrite:
        listed = ", ".join(sorted(p.name for p in existing)[:3])
        raise RuntimeError(
            f"{run_dir.name} already holds {len(existing)} file(s) "
            f"({listed}{', ...' if len(existing) > 3 else ''}).\n"
            f"  This scenario has been run before. Set OVERWRITE = True to "
            f"replace it, delete the directory, or change a switch so the "
            f"derived name differs.\n"
            f"  {run_dir}")

    if existing:
        # Only the known run subfolders may be emptied; any other subdirectory is refused
        known = set(SUBFOLDERS) | {"gif_frames"}
        unknown = sorted(p.name for p in existing
                         if p.is_dir() and p.name not in known)
        if unknown:
            raise RuntimeError(
                f"{run_dir.name} holds subdirector"
                f"{'ies' if len(unknown) > 1 else 'y'} "
                f"({', '.join(unknown[:3])}) that a run directory never "
                f"does.\n"
                f"  Refusing to empty it -- check that RUN_DIR points where "
                f"you think, then remove it by hand if it is really the "
                f"directory you meant.\n"
                f"  A run's own subfolders are: {', '.join(sorted(known))}.\n"
                f"  {run_dir}")
        for path in existing:
            if path.is_dir():
                shutil.rmtree(path)
            else:
                path.unlink()

    run_dir.mkdir(parents=True, exist_ok=True)
    return run_dir


def render_metadata_text(sections, header):
    """Renders the metadata sections as the human-readable .txt.

    Args:
        sections: Ordered mapping of section name to a mapping of key to
            either a value, or a (value, comment) tuple. The comment is shown
            in the .txt and dropped from the .json.
        header: Comment lines placed at the top of the file, without the
            leading "# ".

    Returns:
        The file contents as a string.
    """
    # One column width for the whole file, so the '=' stays aligned
    width = max([22] + [len(key) + 1
                        for entries in sections.values() for key in entries])

    lines = [f"# {line}" for line in header]
    for name, entries in sections.items():
        lines += ["", f"[{name}]"]
        for key, entry in entries.items():
            value, comment = entry if isinstance(entry, tuple) else (entry, None)
            rendered = f"{key:<{width}}= {value}"
            lines.append(f"{rendered}   # {comment}" if comment else rendered)
    return "\n".join(lines) + "\n"


def _json_safe(value):
    """Converts numpy scalars and Paths to types json.dump can write."""
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, Path):
        return str(value)
    return value


def write_run_metadata(run_dir, run_name, sections, header):
    """Writes the run metadata as both .txt and .json.

    Args:
        run_dir: Directory to write into.
        run_name: Run name, used for the filenames.
        sections: As accepted by render_metadata_text.
        header: Comment lines for the top of the .txt.

    Returns:
        A (txt_path, json_path) tuple of Paths.
    """
    run_dir = Path(run_dir)
    txt_path = run_dir / f"{run_name}_run_metadata.txt"
    json_path = run_dir / f"{run_name}_run_metadata.json"

    txt_path.write_text(render_metadata_text(sections, header), encoding="utf-8")

    payload = {
        name: {key: _json_safe(entry[0] if isinstance(entry, tuple) else entry)
               for key, entry in entries.items()}
        for name, entries in sections.items()
    }
    json_path.write_text(json.dumps(payload, indent=2, default=str) + "\n",
                         encoding="utf-8")
    return txt_path, json_path


def skill_vs_target(change_rate, target_table, geometry,
                    interior_margin=1, interior_gis=None):
    """Model-minus-observed skill over the real domains.

    Reported over two spans, deliberately. The end domains carry the locked
    source/sink values (tens of m/yr), so an island-wide RMSE for a calibBE or
    edgeBE run is dominated by two domains that were pinned rather than
    predicted -- and a zeroBE run has no such term. Comparing presets on the
    island-wide number alone would mostly compare the boundary treatment.
    The interior number excludes them, which is the same exclusion the
    source/sink QC plot makes for its zoom panel.

    Args:
        change_rate: Padded per-domain model rate array, m/yr, already
            sign-flipped so (+) is seaward.
        target_table: DataFrame with gis_domain and target_lrr_m_yr columns
            (COASTSAT_TARGET).
        geometry: DomainGeometry describing the padded array.
        interior_margin: Domains excluded from each end for the interior
            metrics. 1 drops the two locked end domains.
        interior_gis: (first, last) GIS bounds for the interior instead of
            a margin, so an extended geometry (2026-09-16) is scored on the
            same GIS 2-89 as its 90-domain baseline. Overrides the margin.

    Returns:
        A dict of mean bias and RMSE in m/yr, island-wide and interior, plus
        the domain count each was computed over. NaN where no domains remain.
    """
    model = np.asarray(change_rate)[
        geometry.start_real_index:geometry.end_real_index]
    gis_ids = np.arange(geometry.first_gis_id, geometry.last_gis_id + 1)

    target_by_gis = dict(zip(target_table["gis_domain"],
                             target_table["target_lrr_m_yr"]))
    target = np.array([target_by_gis.get(g, np.nan) for g in gis_ids],
                      dtype=float)

    def _metrics(mask):
        residual = model[mask] - target[mask]
        residual = residual[np.isfinite(residual)]
        if residual.size == 0:
            return np.nan, np.nan, 0
        return (float(residual.mean()),
                float(np.sqrt((residual ** 2).mean())),
                int(residual.size))

    everywhere = np.ones(gis_ids.size, dtype=bool)
    interior = everywhere.copy()
    if interior_gis is not None:
        lo, hi = interior_gis
        interior = (gis_ids >= lo) & (gis_ids <= hi)
    elif interior_margin > 0:
        interior[:interior_margin] = False
        interior[-interior_margin:] = False

    bias_all, rmse_all, n_all = _metrics(everywhere)
    bias_in, rmse_in, n_in = _metrics(interior)
    return {
        "mean_bias_m_yr": bias_all,
        "rmse_m_yr": rmse_all,
        "n_domains": n_all,
        "mean_bias_interior_m_yr": bias_in,
        "rmse_interior_m_yr": rmse_in,
        "n_domains_interior": n_in,
    }


def timestamp():
    """Current local time, formatted for metadata."""
    return f"{datetime.datetime.now():%Y-%m-%d %H:%M:%S}"
