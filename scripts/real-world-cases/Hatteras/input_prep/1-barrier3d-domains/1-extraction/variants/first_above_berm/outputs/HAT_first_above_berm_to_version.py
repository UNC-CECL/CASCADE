"""
Turn a first-above-berm export into a 1-dune-topo version the Hatteras runs can load.

    python HAT_first_above_berm_to_version.py --start 1996-start --export <export folder> --name fab_1996_pass2

Writes <start>/1-dune-topo/variants/<name>/ in v3's layout, so a run selects it with
HAT_TOPO_VERSION_1996_START=<name> (HAT_dune_collision.py: FAB_START variants):

    topography/domain_N_topography.npy   her interior, dam above MHW, ocean first (same frame as v3)
    dunes/domain_N_dune.npy              her front row D1, dam above the berm (Barrier3D copies it into both rows)
    dunes_back/domain_N_dune_back.npy    her back row D2; the run sets DuneDomain[0, :, 1] from it
    road_setback.csv                     2 rows (GIS, m), NC-12's distance behind the dune rows in THESE arrays:
                                         median over profiles of her road_to_interior_boundary_m, profiles whose
                                         road cell fell in the dune rows left out; v3's road span (GIS in
                                         RoadSetback_<year>_dunestart.csv), so the road starts and ends where it did
    SOURCE.json, README.md

Her dune file is 100 values: row 1 for profiles 0-49, then row 2. Nothing is overwritten: an existing <name>
stops the script.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-01
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(next(p for p in HERE.parents if (p / "site_layer").is_dir())))
from site_layer.hat_topo_version import (dune_topo_variant_dir, road_setback_file,  # noqa: E402
                                         year_for_product)

N_DOMAINS, ALONG = 90, 50


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--start", choices=("1996-start", "2009-start"), required=True)
    parser.add_argument("--export", type=Path, required=True, help="the editor's export folder")
    parser.add_argument("--name", required=True, help="version name, e.g. fab_1996_pass2")
    args = parser.parse_args()

    year = year_for_product(args.start)
    src = args.export.resolve()
    out = dune_topo_variant_dir(args.start, args.name)
    if out.exists():
        sys.exit(f"{out} exists; choose a new --name")
    summary = pd.read_csv(src / "summary.csv")
    if not summary.extraction_complete.all() or len(summary) != N_DOMAINS:
        sys.exit("the export has incomplete domains; fix them in the editor and export again")

    topo, dunes, back = out / "topography", out / "dunes", out / "dunes_back"
    for d in (topo, dunes, back):
        d.mkdir(parents=True)
    for g in range(1, N_DOMAINS + 1):
        interior = np.load(src / "topography" / f"Elevation_domain_{g}_interior_{year}.npy")
        rows = np.load(src / "dunes" / f"Elevation_domain_{g}_dunes_{year}.npy")
        if interior.ndim != 2 or interior.shape[1] != ALONG or rows.shape != (2 * ALONG,):
            sys.exit(f"GIS {g}: unexpected shapes {interior.shape}, {rows.shape}")
        np.save(topo / f"domain_{g}_topography.npy", interior)
        np.save(dunes / f"domain_{g}_dune.npy", rows[:ALONG])
        np.save(back / f"domain_{g}_dune_back.npy", rows[ALONG:])

    # NC-12 behind the dune rows, in these arrays, over v3's road span
    v3 = np.loadtxt(road_setback_file(year), delimiter=",")
    span = v3[0].astype(int)
    road = pd.read_csv(src / "road_locations.csv")
    kept = road[road.road_cell_retained & (road.road_to_interior_boundary_m >= 0)]
    med = kept.groupby("domain").road_to_interior_boundary_m.median()
    lost = road[~road.road_cell_retained].groupby("domain").size()
    setback = np.array([float(med.get(g, np.nan)) for g in span])
    if np.isnan(setback).any():
        sys.exit(f"no retained road cells in GIS {span[np.isnan(setback)].tolist()}")
    np.savetxt(out / "road_setback.csv", np.vstack([span, setback]), delimiter=",", fmt="%.3f")

    (out / "SOURCE.json").write_text(json.dumps(dict(
        made=datetime.now().isoformat(timespec="seconds"), script=Path(__file__).name, start=args.start,
        export=str(src), exclusions_sha256=sha(src / "exclusions.json"),
        review_progress=str(src / "review_progress.json") if (src / "review_progress.json").exists() else None,
        road_setback_from="median road_to_interior_boundary_m over retained profiles, v3's road span",
        road_profiles_in_dune_rows=lost.to_dict(),
        v3_setback_m=dict(zip(span.tolist(), v3[1].tolist()))), indent=2) + "\n")
    (out / "README.md").write_text(
        f"# {args.name} (test, {datetime.now():%Y-%m-%d})\n\n"
        f"Roya's first-above-berm dunes for {args.start}, hand reviewed in her editor and exported to\n"
        f"`{src}`.\nMade by `input_prep/1-barrier3d-domains/1-extraction/variants/first_above_berm/"
        f"{Path(__file__).name}`. Not CURRENT; runs select it with HAT_TOPO_VERSION_{args.start.upper().replace('-', '_')}"
        f"={args.name} (HAT_dune_collision.py FAB_START variants), which also load dunes_back/ and road_setback.csv.\n",
        encoding="utf-8")
    d = setback - v3[1]
    print(f"wrote {out}\n  road setback vs v3 over GIS {span[0]}-{span[-1]}: median {np.median(d):+.0f} m, "
          f"range {d.min():+.0f} to {d.max():+.0f} m; road in the dune rows on some profiles of GIS {lost.index.tolist()}")


if __name__ == "__main__":
    main()
