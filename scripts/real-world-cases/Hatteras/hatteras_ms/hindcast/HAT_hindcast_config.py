#!/usr/bin/env python3
"""
Run-selecting settings for the Hatteras hindcast, in one place: hat_run.yaml, overridable by HAT_* variables.

    python scripts/real-world-cases/Hatteras/hatteras_ms/hindcast/HAT_hindcast_config.py   # prints the resolved settings

Imported by the runner, the notebook and every driver, so a run is chosen
without editing tracked source. Details: scripts/real-world-cases/Hatteras/hatteras_ms/README.md.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-09-30
"""

from __future__ import annotations

import json
import os
import statistics
import sys
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Optional, Tuple

__all__ = [
    "RUN_CONFIG", "RunConfig", "load_run_config", "describe", "preflight",
    "field_default", "groin_strength_for", "ENV_PREFIX", "IGNORE_ENV", "SETTINGS_PATH",
]

# --- CONFIG ------------------------------------------------------------------
ENV_PREFIX = "HAT_"
IGNORE_ENV = "HAT_IGNORE_SETTINGS"

# hat_run.yaml sits in hatteras_ms/, one folder up from this module
SETTINGS_PATH = Path(__file__).resolve().parents[1] / "hat_run.yaml"

# For the runtime estimate in preflight(). Runs live in the workspace on D:, not the repo.
_HATTERAS_DIR = next(_p for _p in Path(__file__).resolve().parents
                     if (_p / "hatteras_paths.py").exists())
if str(_HATTERAS_DIR) not in sys.path:
    sys.path.insert(0, str(_HATTERAS_DIR))
from hatteras_paths import WORKSPACE as _PROJECT_BASE_DIR  # noqa: E402
RAW_RUNS_PATH = _PROJECT_BASE_DIR / "output" / "raw_runs"

# The model .npz, for the preflight cost line
_MODEL_STATE_MB = 160
# -----------------------------------------------------------------------------


# Casts

# Each raises ValueError on malformed input

# Casts a boolean, strictly
def _as_bool(raw) -> bool:
    if isinstance(raw, bool):
        return raw
    lowered = str(raw).strip().lower()
    if lowered in ("1", "true", "yes", "on"):
        return True
    if lowered in ("0", "false", "no", "off"):
        return False
    raise ValueError(f"expected a boolean spelling, got {raw!r}")


# Casts a boolean that may also be explicitly unset
def _as_opt_bool(raw) -> Optional[bool]:
    if raw is None:
        return None
    if isinstance(raw, str) and raw.strip().lower() in ("", "none", "null"):
        return None
    return _as_bool(raw)


# Casts a float that may also be explicitly unset
def _as_opt_float(raw) -> Optional[float]:
    if raw is None:
        return None
    if isinstance(raw, str) and raw.strip().lower() in (
            "", "none", "null", "measured"):
        return None
    return _as_float(raw)


# An int from a yaml or environment value
def _as_int(raw) -> int:
    return int(str(raw).strip())


# A float from a yaml or environment value
def _as_float(raw) -> float:
    return float(str(raw).strip())


# A stripped string from a yaml or environment value
def _as_str(raw) -> str:
    return str(raw).strip()


# Three shares from a yaml list or a comma-separated environment value; each may be a fraction ("2/3")
def _as_float_triple(raw) -> Tuple[float, float, float]:
    items = raw.split(",") if isinstance(raw, str) else list(raw)
    shares = tuple(float(Fraction(str(item).strip())) for item in items)
    if len(shares) != 3:
        raise ValueError(f"expected 3 shares, got {raw!r}")
    return shares


def _as_spread_shares(raw) -> Tuple[float, ...]:
    items = raw.split(",") if isinstance(raw, str) else list(raw)
    shares = tuple(float(Fraction(str(item).strip())) for item in items)
    if len(shares) not in (3, 4):
        raise ValueError(f"expected 3 or 4 shares, got {raw!r}")
    return shares


# The fields

# (attribute, yaml path, cast, default); env name = HAT_ + attribute, never from the yaml path

_FIELDS: Tuple[Tuple[str, Tuple[str, ...], object, object], ...] = (
    # The project ran first; any other start is reachable by naming it
    ("start_year",                   ("start_year",),        _as_int,      1996),
    ("source_sink_preset",           ("source_sink",),       _as_str,      "zeroBE"),
    ("scenario",                     ("scenario",),          _as_str,      "full_management"),
    ("relocations",                  ("relocations",),       _as_opt_bool, None),
    # The dune line moved with the 1999 Buxton road relocation (GIS 9-12; hatteras_dune_events), a management
    # action; needs the relocations on. Off by default until decided (2026-12-07); on earns a `dunemove` token
    ("dune_relocations",             ("dune_relocations",),  _as_bool,     False),
    # The committee's alternative (2026-12-07): the old front dune lowered to the post-Dennis 1999 dune and NCDOT's new
    # dune copied into the interior as a ridge (hatteras_lower_ridge_events); needs the relocations; `lowerridge` token
    ("dune_lower_ridge",             ("dune_lower_ridge",),  _as_bool,     False),
    # November's option 3 rebuilt as events (hatteras_nov_flat_ridge_events); needs the relocations; `novflatridge`
    ("dune_nov_flat_ridge",          ("dune_nov_flat_ridge",), _as_bool,   False),
    # November's flattening + the measured 2004 ridge (hatteras_nov_flat_measured_ridge_events); `novflatmridge`
    ("dune_nov_flat_measured_ridge", ("dune_nov_flat_measured_ridge",), _as_bool, False),
    # The NCDOT ridge alone (hatteras_ridge_only_events). "auto" (default since 2026-12-15, Hannah): "maintained" on
    # 1996-2009 runs with the 1999 relocation, off otherwise or beside another dune treatment above.
    # Or set it: "off", "measured", "road", "maintained" (rebuilt
    # yearly, crest HAT_RIDGE_CREST_MHW) or "measured_maintained" (the 2004 ridge, rebuilt yearly); token `ridge<kind>`
    ("dune_ridge_only",              ("dune_ridge_only",),   _as_str,      "auto"),
    # The reach (2026-09-16): a name from hat_extension_domains.GEOMETRIES
    ("geometry",                     ("geometry",),          _as_str,      "base"),

    # WHERE A RUN IS FILED (2026-09-16)
    ("run_kind",                     ("run_kind",),          _as_str,      "matrix"),
    ("run_tag",                      ("run_tag",),           _as_str,      ""),

    ("groin_enabled",                ("groin", "enabled"),         _as_bool,  False),
    # The spread groin: share of the arriving drift held back, per window, for a run started from that
    # window's observed shoreline. 0.16 since 2026-10-29, refit with the dune-collision module at Hs 3.0
    # (dune-storm-response/2026-10-29-collision-calibration), carried unchanged to 2009; 0.10 before
    # (hard-structures/groin/4-hindcast/3-wave-driven-1967-2025/2026-10-20-spread-relaxation).
    # 0.80 with the trap and spread shares below since 2026-12-15 (groin/PAPER_METHODS.md; 0.16 before).
    # `strength`, when set, overrides both and is the only way to run another start year with the groin on
    # Option B since 2026-12-17: 0.20 (1996) / 0.10 (2009, fitted on 2009-2016, kept on through 2025)
    ("groin_strength_1996",          ("groin", "strength_1996"),   _as_float, 0.20),
    ("groin_strength_2009",          ("groin", "strength_2009"),   _as_float, 0.10),
    ("groin_strength",               ("groin", "strength"),        _as_opt_float, None),
    # Shares of GIS 6's loss across the groin face taken from GIS 6, 7, 8 and, with a 4th share, 9 (cascade.groin spread_weights)
    ("groin_spread_weights",         ("groin", "spread_weights"),  _as_spread_shares, (0.0, 1 / 2, 1 / 3, 1 / 6)),
    # Barrier groin (2026-12-11, testing): "drift" = the module as fitted; "barrier" also blocks BRIE's diffusion
    # across the face until the step reaches length_m, then bypasses over ramp_m (groin/3-module-tests/10-barrier-sketch)
    ("groin_mode",                   ("groin", "mode"),            _as_str,   "drift"),
    ("groin_barrier_length_m",       ("groin", "barrier_length_m"), _as_float, 400.0),
    ("groin_barrier_ramp_m",         ("groin", "barrier_ramp_m"),  _as_float, 300.0),
    ("groin_barrier_faces",          ("groin", "barrier_faces"),   _as_int,   1),
    ("groin_barrier_trap",           ("groin", "barrier_trap"),    _as_bool,  True),
    ("groin_trap_weights",           ("groin", "trap_weights"),    _as_float_triple, (1 / 2, 1 / 3, 1 / 6)),
    ("groin_sand_fix",               ("groin", "sand_fix"),        _as_bool,  False),
    ("groin_face_block",             ("groin", "face_block"),      _as_float, 0.0),
    # The first year the groin no longer works (the 2017 Buxton fill)
    # 2026 (on through 2025) since 2026-12-17, with option B; 2017 before
    ("groin_end_year",               ("groin", "end_year"),        _as_int,   2026),

    # Wave climate: option A since 2026-09-27; moving one earns a name token (README)
    # Hs 3.0 since 2026-10-29 (was 2.0): best shoreline fit of 2.0/2.5/3.0 in both windows
    # (hatteras_ms/experiments/dunes/HAT_measured_dune_heights.py); the edgeBE ends were re-solved at 3.0 on 2026-10-28
    # Asymmetry 0.55 and high-angle 0.49 2026-12-15 to 12-17 (were 0.6 / 0.5); option B, 0.60 / 0.49, since 2026-12-17
    # (hatteras_init/14-wave-groin-options/options_ABC.yaml); the edgeBE ends were re-solved at each
    ("hs",                           ("physics", "wave_height_Hs"), _as_float, 3.0),
    ("wave_period_s",                ("physics", "wave_period_s"),  _as_float, 7.5),
    ("wave_asymmetry",               ("physics", "wave_asymmetry"), _as_float, 0.60),
    ("wave_angle_high_fraction",     ("physics", "wave_angle_high_fraction"),
                                                                    _as_float, 0.49),

    # Collision-regime dune erosion (cascade/dune_collision.py), on since 2026-10-29: Larson et al. (2004)
    # per storm, alone since 2026-11-04 (the beach factor removed: git tag collision-with-beach-factor).
    # Toes per cell come from input_prep/9-dune-toes. Off earns a `nocollision` name token
    ("dune_collision",               ("dune_collision", "enabled"), _as_bool, True),
    ("dune_collision_cs",            ("dune_collision", "cs"),      _as_float, 1.9e-5),

    # WHERE A RELOCATED ROAD GOES, in metres behind the dune line
    ("relocation_setback_m",         ("relocation_setback_m",),   _as_opt_float, 20.0),
    # obx-cascade's dune_mgmt_road_setback_trigger: no road dune rebuild beyond this setback (obx default 20 m)
    ("road_dune_rebuild_trigger_m",  ("road_dune_rebuild_trigger_m",), _as_float, 20.0),

    # beach_dune_manager's village dune cap, m NAVD88 (2026-10-29): obx-cascade's 4 m above the berm
    # (5.7 m, Nags Head) pinned village dunes below lidar; 8.0 m is the lidar village p95 / tallest medians
    ("village_dune_cap_navd88_m",    ("village_dune_cap_navd88_m",), _as_float, 8.0),
    # Village dune lines follow the shoreline until the first nourishment, then CASCADE's fixed line (2026-11-12:
    # the 1996-2009 lidar shows them moving with the shoreline; cascade_pipeline/village_migration.py)
    ("village_dune_migration_until_nourished", ("village_dune_migration_until_nourished",), _as_bool, True),

    # Management, not physics: a defence someone decides to build
    ("sandbags",                     ("sandbags",),                 _as_bool,  False),

    ("show_figures",                 ("output", "show_figures"),    _as_opt_bool, None),
    ("make_gifs",                    ("output", "make_gifs"),       _as_bool,     True),
    ("save_model_state",             ("output", "save_model_state"), _as_bool,    True),
    ("overwrite",                    ("output", "overwrite"),       _as_bool,     False),

    # Effectively fixed, and deliberately absent from hat_run.yaml
    # False on obx-cascade: its cascade.cascade carries the groin hook, and cascade_groin is not there
    ("use_sandbox_cascade",          ("use_sandbox_cascade",), _as_bool, False),
)

# Aliases kept so an environment variable that predates the yaml still works
_ENV_ALIASES: Dict[str, Tuple[str, ...]] = {
    "source_sink_preset": ("SOURCE_SINK_PRESET",),
    "hs": ("HS",),
    "sandbags": ("SANDBAGS", "ENABLE_SANDBAG_PLACEMENT"),
}


# The code default for one field, ignoring the yaml and the environment
def field_default(name: str):
    for field, _, _, default in _FIELDS:
        if field == name:
            return default
    raise KeyError(f"no such setting: {name!r}; "
                   f"have {sorted(f for f, _, _, _ in _FIELDS)}")


# Reading the settings file

# Flattens a nested yaml mapping to {path tuple
def _flatten(mapping, prefix=()) -> Dict[Tuple[str, ...], object]:
    flat: Dict[Tuple[str, ...], object] = {}
    for key, value in (mapping or {}).items():
        path = prefix + (str(key),)
        if isinstance(value, dict):
            flat.update(_flatten(value, path))
        else:
            flat[path] = value
    return flat


# The groin's strength for a run starting in start_year: the override if set, else that window's own;
# None for a start year with neither, which the runner refuses only when the groin is on
def groin_strength_for(start_year: int, config=None) -> Optional[float]:
    if config is None:
        get = field_default
    else:
        def get(name):
            return getattr(config, name)
    if get("groin_strength") is not None:
        return get("groin_strength")
    return {1996: get("groin_strength_1996"), 2009: get("groin_strength_2009")}.get(int(start_year))


# Reads hat_run.yaml, or returns nothing if it is absent or suppressed
def _load_settings_file(path: Path) -> Tuple[Dict[Tuple[str, ...], object], Optional[Path]]:
    if _as_bool(os.environ.get(IGNORE_ENV, "0")):
        return {}, None
    if not path.exists():
        return {}, None

    try:
        import yaml
    except ImportError as exc:                          # pragma: no cover
        raise RuntimeError(
            f"{path.name} exists but pyyaml is not installed, so its settings "
            f"would be silently ignored. `pip install pyyaml`, or delete the "
            f"file to run on defaults.") from exc

    with open(path, "r", encoding="utf-8") as handle:
        raw = yaml.safe_load(handle)
    if raw is None:                                     # an empty file
        return {}, path
    if not isinstance(raw, dict):
        raise ValueError(f"{path} must hold a mapping, got {type(raw).__name__}")

    flat = _flatten(raw)
    known = {yaml_path for _, yaml_path, _, _ in _FIELDS}
    unknown = sorted(".".join(p) for p in flat if p not in known)
    if unknown:
        raise ValueError(
            f"{path.name} has {len(unknown)} key(s) this runner does not "
            f"know: {', '.join(unknown)}\n"
            f"  known keys: {', '.join(sorted('.'.join(p) for p in known))}\n"
            f"A misspelled key is not ignored here on purpose -- it would "
            f"leave the run using the default while the file claims "
            f"otherwise.")
    return flat, path


# The configuration

# The values that select which run the hindcast performs
class RunConfig:

    def __init__(self, settings_path: Optional[Path] = None) -> None:
        path = SETTINGS_PATH if settings_path is None else Path(settings_path)
        # Removed 2026-10-23: the offset is always metres. Refused rather than ignored, so a script
        # still asking for "asrun" cannot file a metres run under its name
        if os.environ.get(ENV_PREFIX + "OFFSET_MODE", "") not in ("", "metres"):
            raise ValueError(f"{ENV_PREFIX}OFFSET_MODE was removed on 2026-10-23; the island "
                             f"offset is always metres")
        file_values, read_from = _load_settings_file(path)
        self.settings_path: Optional[Path] = read_from
        self.origins: Dict[str, str] = {}

        for name, yaml_path, cast, default in _FIELDS:
            value, origin = self._resolve(
                name, yaml_path, cast, default, file_values)
            setattr(self, name, value)
            self.origins[name] = origin

    # Applies the precedence: environment, then the file, then default
    def _resolve(self, name, yaml_path, cast, default, file_values):
        for env_name in (name.upper(),) + _ENV_ALIASES.get(name, ()):
            raw = os.environ.get(ENV_PREFIX + env_name, "")
            if raw != "":
                return self._cast(cast, raw,
                                  f"{ENV_PREFIX + env_name}"), "env"

        if yaml_path in file_values:
            raw = file_values[yaml_path]
            # A yaml `key:` with nothing after it parses to None
            if raw is None and cast is not _as_opt_bool:
                raise ValueError(
                    f"{'.'.join(yaml_path)} in {self.settings_path} is empty. "
                    f"Give it a value, or delete the line to use the default "
                    f"({default!r}).")
            return self._cast(cast, raw,
                              f"{'.'.join(yaml_path)} in "
                              f"{getattr(self.settings_path, 'name', '?')}"), "file"

        return default, "default"

    @staticmethod
    def _cast(cast, raw, source):
        try:
            return cast(raw)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"{source} = {raw!r} could not be read as "
                f"{cast.__name__.lstrip('_').replace('as_', '')}: {exc}"
            ) from exc

    # Returns the settings as a plain dict, for run metadata
    def as_dict(self) -> Dict[str, object]:
        return {name: getattr(self, name) for name, _, _, _ in _FIELDS}


# Reads the settings afresh
def load_run_config(settings_path: Optional[Path] = None) -> RunConfig:
    return RunConfig(settings_path)


RUN_CONFIG = load_run_config()


# Reporting

# Renders the settings and their provenance as a printable block
def describe(config: Optional[RunConfig] = None) -> str:
    config = RUN_CONFIG if config is None else config

    if config.settings_path is not None:
        header = f"run settings   ({config.settings_path.name})"
    elif _as_bool(os.environ.get(IGNORE_ENV, "0")):
        header = f"run settings   ({IGNORE_ENV}=1 -- the file was not read)"
    else:
        header = f"run settings   (no {SETTINGS_PATH.name}; env and defaults)"

    lines = [header]
    for name, yaml_path, _, _ in _FIELDS:
        origin = config.origins[name]
        if origin == "env":
            where = "env " + ENV_PREFIX + name.upper()
        elif origin == "file":
            where = "file " + ".".join(yaml_path)
        else:
            where = "default"
        lines.append(f"  {name:<30} {getattr(config, name)!r:<18} ({where})")

    counts: List[str] = []
    for label in ("file", "env", "default"):
        n = sum(1 for o in config.origins.values() if o == label)
        if n:
            counts.append(f"{n} {label}")
    lines.append("  " + ", ".join(counts))
    return "\n".join(lines)


# Median wall-clock of prior matrix runs of this period, from their metadata
def _runtime_estimate(start_year: int, raw_runs: Optional[Path] = None):
    root = RAW_RUNS_PATH if raw_runs is None else Path(raw_runs)
    minutes = []
    try:
        # hindcast/<window>/<rerun>/<period>/<preset>/<run>/, and the pre-2026-12-04 matrix in _archive
        metas = (list(root.glob(f"hindcast/*/*/{start_year}_*/*/*/*_run_metadata.json"))
                 + list(root.glob(f"_archive/*-matrix-*/{start_year}_*/*/*/*_run_metadata.json")))
        for meta in metas:
            row = json.loads(meta.read_text(encoding="utf-8")).get("index row", {})
            if row.get("runtime_min") not in (None, ""):
                minutes.append(float(row["runtime_min"]))
    except Exception:
        # Unreadable metadata must not stop a run: this is an advisory line.
        return None, 0
    if not minutes:
        return None, 0
    return float(statistics.median(minutes)), len(minutes)


# Renders what this run will produce, before it produces it
def preflight(run_name: str, run_dir, config: Optional[RunConfig] = None,
              raw_runs: Optional[Path] = None) -> str:
    config = RUN_CONFIG if config is None else config
    run_dir = Path(run_dir)

    lines = ["preflight",
             f"  run name              {run_name}",
             f"  output directory      {run_dir}"]

    existing = sorted(p for p in run_dir.glob("*") if p.is_file()) \
        if run_dir.exists() else []
    if not existing:
        lines.append("  directory             new")
    elif config.overwrite:
        lines.append(f"  directory             EXISTS, {len(existing)} file(s) "
                     f"-- overwrite: true EMPTIES it in section 11")
    else:
        lines.append(f"  directory             EXISTS, {len(existing)} file(s) "
                     f"-- overwrite: false STOPS the run in section 11")

    minutes, n = _runtime_estimate(config.start_year, raw_runs)
    if minutes is None:
        lines.append("  estimated runtime     unknown (no prior matrix run of "
                     "this period)")
    else:
        lines.append(f"  estimated runtime     ~{minutes:.1f} min "
                     f"(median of {n} prior {config.start_year} run"
                     f"{'s' if n != 1 else ''})")

    disk = [f"~{_MODEL_STATE_MB} MB model .npz"] if config.save_model_state \
        else ["no model .npz (save_model_state: false)"]
    if config.make_gifs:
        disk.append("shoreline GIFs")
    lines.append("  writes                " + ", ".join(disk))

    return "\n".join(lines)


if __name__ == "__main__":
    print(describe())
