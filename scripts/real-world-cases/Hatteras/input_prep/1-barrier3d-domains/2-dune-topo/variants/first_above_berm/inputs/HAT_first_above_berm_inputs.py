"""
A start's domain arrays and NC-12 masks in the layout the first-above-berm editor reads (2026-11-30, test).

    python scripts/real-world-cases/Hatteras/input_prep/1-barrier3d-domains/2-dune-topo/variants/first_above_berm/inputs/HAT_first_above_berm_inputs.py
    python .../HAT_first_above_berm_inputs.py --start 2009-start

The editor (interactive_first_above_berm.py, a colleague's, with run_first_above_berm.py beside it) expects
Elevation_domain_<N>.npy, (200, 50), metres NAVD88, ocean at the top (row 0), every value finite.
The extractor's arrays (<start>/1-extraction/npy-arrays/domain_<N>.npy) are (50, 200) with the ocean on
the right, so each is turned a quarter turn anticlockwise (np.rot90): row 0 becomes the ocean-side column
199. The alongshore order is then reversed, as HAT_dune_topo_extractor.py does (ALONGSHORE_FLIP = True),
so column j is raw row 49 - j and her outputs line up profile for profile with v3's dune and topography
files (and the 500 m blocks join end to end). Nothing else changes: raw frame (not straightened, as in her
method), no-data left at -10.0 m (her editor clips everything to its own water level), values as stored.

The NC-12 masks the extractor draws (4-mgmt-forcings/road_offset/raster/<vintage>/masks/, the vintage
ROAD_LINE_FOR_YEAR gives the start: 1978 for 1996, 2008 for 2009) get the same turn and flip and go into
one file, road/nc12_<vintage>_masks.npz (keys domain_<N>), which hat_road_masks.py reads in place of her
road GeoJSON and domain polygons.

Writes <start>/2-dune-topo/2-first-above-berm/review/elevation/ (variants/first_above_berm before 2026-12-04) (+ SOURCE.json: the files read and their sha256)
and road/ on D:. A rerun recomputes and checks each existing file is identical; it never overwrites.
The editor's default review folder is 2-dune-topo/2-first-above-berm/review/first_above_berm_review/.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-11-30
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve()
_SCRIPTS = next(_p for _p in _HERE.parents if (_p / "site_layer").is_dir())
sys.path.insert(0, str(_SCRIPTS))
from site_layer.hat_topo_version import (npy_dirs, dune_topo_variant_dir, year_for_product,  # noqa: E402
                                         ROAD_LINE_FOR_YEAR, ROAD_RASTER_ROOT)

N_DOMAINS = 90
SHAPE_IN = (50, 200)        # alongshore, cross-shore; ocean on the right
SHAPE_OUT = (200, 50)       # cross-shore, alongshore; ocean at the top
ALONGSHORE_FLIP = True      # as HAT_dune_topo_extractor.py: column j = raw row 49 - j


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def to_editor_frame(a: np.ndarray) -> np.ndarray:
    """(50, 200) ocean right -> (200, 50) ocean top, alongshore reversed as the extractor."""
    if a.shape != SHAPE_IN:
        raise ValueError(f"expected {SHAPE_IN}, got {a.shape}")
    b = np.rot90(a, 1)[:, ::-1] if ALONGSHORE_FLIP else np.rot90(a, 1)
    assert b.shape == SHAPE_OUT and np.array_equal(b[0], a[::-1, -1]) and np.array_equal(b[:, 0], a[-1, ::-1])
    return np.ascontiguousarray(b)


def save_or_check(path: Path, array: np.ndarray) -> str:
    if path.exists():
        if not np.array_equal(np.load(path), array):
            sys.exit(f"Refusing: {path} exists and differs from what this script makes; remove it first.")
        return "checked"
    np.save(path, array)
    return "written"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", default="1996-start", choices=("1996-start", "2009-start"))
    args = parser.parse_args()

    root = dune_topo_variant_dir(args.start, "first_above_berm")
    elev_dir, road_dir = root / "elevation", root / "road"
    elev_dir.mkdir(parents=True, exist_ok=True)
    road_dir.mkdir(parents=True, exist_ok=True)

    src_dir = npy_dirs(args.start)[0]
    sources, states = {}, []
    for n in range(1, N_DOMAINS + 1):
        src = src_dir / f"domain_{n}.npy"
        a = np.load(src).astype(float)
        if not np.isfinite(a).all():
            sys.exit(f"Non-finite values in {src}")
        states.append(save_or_check(elev_dir / f"Elevation_domain_{n}.npy", to_editor_frame(a)))
        sources[n] = dict(source=str(src), source_sha256=sha256(src))

    vintage = ROAD_LINE_FOR_YEAR[year_for_product(args.start)]
    masks, road_sources = {}, {}
    for n in range(1, N_DOMAINS + 1):
        src = Path(ROAD_RASTER_ROOT) / f"{vintage}/masks/domain_{n}_road_{vintage}.npy"
        m = np.squeeze(np.load(src))
        masks[f"domain_{n}"] = to_editor_frame(np.isfinite(m) & (m > 0))
        road_sources[n] = dict(source=str(src), source_sha256=sha256(src))
    road_path = road_dir / f"nc12_{vintage}_masks.npz"
    if road_path.exists():
        with np.load(road_path) as old:
            if set(old.files) != set(masks) or any(not np.array_equal(old[k], v) for k, v in masks.items()):
                sys.exit(f"Refusing: {road_path} exists and differs; remove it first.")
        road_state = "checked"
    else:
        np.savez_compressed(road_path, **masks)
        road_state = "written"

    meta = elev_dir / "SOURCE.json"
    if not meta.exists():
        meta.write_text(json.dumps(dict(
            made_by=str(_HERE.relative_to(_SCRIPTS.parent)), made=datetime.now().isoformat(timespec="seconds"),
            start=args.start,
            transform="np.rot90(domain_N, 1)[:, ::-1]: (50, 200) ocean right -> (200, 50) ocean top, "
                      "alongshore reversed as the extractor's ALONGSHORE_FLIP",
            units="m NAVD88, as stored; no-data -10.0 left in place",
            road=dict(file=str(road_path), vintage=vintage, transform="the same, on the 0/1 road mask",
                      sources=road_sources),
            domains=sources), indent=2) + "\n")
    print(f"{args.start}: elevation {states.count('written')} written, {states.count('checked')} checked -> {elev_dir}")
    print(f"{args.start}: NC-12 {vintage} masks {road_state} -> {road_path}")


if __name__ == "__main__":
    main()
