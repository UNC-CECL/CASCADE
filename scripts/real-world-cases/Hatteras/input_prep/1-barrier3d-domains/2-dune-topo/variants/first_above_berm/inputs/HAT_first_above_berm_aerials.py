"""
Aerial photo for each domain on the first-above-berm editor's grid, shown above its elevation map.

    python HAT_first_above_berm_aerials.py --start 1996-start     (open_editor.py runs it when missing)

Each domain's 10 m grid is north-up EPSG:3725 (origin from 0-elevation's resample_audit.csv), so the photo
is warped onto the same box at 1 m (10 pixels per cell) and then turned and flipped exactly as
HAT_first_above_berm_inputs.py turns the elevation (np.rot90, then the ALONGSHORE_FLIP reversal), so a
pixel sits under its elevation cell. Writes <first_above_berm>/aerial/aerial_domain_N.png (2000 x 500,
ocean at top) and SOURCE.json. Photos never change any data.

    1996-start: USGS Henderson 1996 frames (gis_sources/aerial_imagery/1996/usgs_henderson/frames), the
                frames used for the no-data audit; where frames overlap, the one covering most of the
                domain is used first and the others fill its gaps.
    2009-start: NOAA NGS 2008 natural colour mosaic, flown 2008-03-26/27 (2008/2008_full_aerial.tif).
                The 2009 photos are Google Earth screenshots, mostly not georeferenced.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-01
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import Affine
from rasterio.warp import Resampling, reproject, transform_bounds
from rasterio.windows import from_bounds

HERE = Path(__file__).resolve().parent
DOMAIN_EPSG = 3725
CELL_M, PX_PER_CELL = 10, 10
ROWS, COLS = 50, 200          # raw domain grid: 50 alongshore (north-south) x 200 cross-shore
N_DOMAINS = 90


def imagery(start, gis_root):
    root = gis_root / "aerial_imagery"
    if start == "1996-start":
        return "USGS Henderson 1996 frames", sorted((root / "1996" / "usgs_henderson" / "frames").glob("*.tif"))
    return "NOAA NGS 2008-03 natural colour mosaic", [root / "2008" / "2008_full_aerial.tif"]


def warp_domain(paths, origin):
    """RGB (3, 500, 2000) of the domain box at 1 m; 0 where no photo."""
    ox, oy = origin
    res = CELL_M / PX_PER_CELL
    shape = (ROWS * PX_PER_CELL, COLS * PX_PER_CELL)
    dst_t = Affine(res, 0, ox, 0, -res, oy)
    box = (ox, oy - ROWS * CELL_M, ox + COLS * CELL_M, oy)
    pieces = []
    for path in paths:
        with rasterio.open(path) as s:
            l, b, r, t = transform_bounds(f"EPSG:{DOMAIN_EPSG}", s.crs, *box)
            if r < s.bounds.left or l > s.bounds.right or t < s.bounds.bottom or b > s.bounds.top:
                continue
            win = from_bounds(l, b, r, t, s.transform).round_offsets().round_lengths()
            src = s.read([1, 2, 3], window=win, boundless=True, fill_value=0)
            src_t = s.window_transform(win)
            out = np.zeros((3, *shape), np.uint8)
            reproject(src, out, src_transform=src_t, src_crs=s.crs, src_nodata=0,
                      dst_transform=dst_t, dst_crs=f"EPSG:{DOMAIN_EPSG}", dst_nodata=0,
                      resampling=Resampling.bilinear)
            cover = float((out.max(0) > 12).mean())
            if cover > 0:
                pieces.append((cover, path.name, out))
    pieces.sort(key=lambda p: -p[0])
    rgb = np.zeros((3, *shape), np.uint8)
    used = []
    for cover, name, out in pieces:
        gap = rgb.max(0) <= 12
        fill = gap & (out.max(0) > 12)
        if fill.any():
            rgb[:, fill] = out[:, fill]
            used.append(name)
        if not (rgb.max(0) <= 12).any():
            break
    return rgb, used


def to_editor_frame(rgb):
    """(3, 500, 2000) raw orientation -> (2000, 500, 3), the turn and flip of HAT_first_above_berm_inputs."""
    img = np.moveaxis(rgb, 0, -1)
    return np.rot90(img, 1)[:, ::-1]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--start", choices=("1996-start", "2009-start"), required=True)
    parser.add_argument("--domains", type=int, nargs="*", help="only these (default: all 90)")
    args = parser.parse_args()

    os.environ["HAT_FAB_START"] = args.start
    sys.path.insert(0, str(HERE.parent / "editor"))  # run_first_above_berm.py
    import run_first_above_berm as runner  # noqa: E402  (its BASE is the first_above_berm folder)
    from site_layer.hat_gis_root import GIS_ROOT  # noqa: E402
    from site_layer.hat_elevation_products import product  # noqa: E402
    from matplotlib.image import imsave  # noqa: E402

    # Same domain grid in every elevation product (checked 2026-12-01)
    with product("2009-2014-1996").audit_10m.open() as f:
        origins = {int(r["domain"]): (float(r["origin_x"]), float(r["origin_y"])) for r in csv.DictReader(f)}
    label, paths = imagery(args.start, GIS_ROOT)
    out_dir = runner.BASE / "aerial"
    out_dir.mkdir(parents=True, exist_ok=True)
    record = {}
    for n in args.domains or range(1, N_DOMAINS + 1):
        rgb, used = warp_domain(paths, origins[n])
        img = to_editor_frame(rgb)
        imsave(out_dir / f"aerial_domain_{n}.png", np.ascontiguousarray(img))
        record[str(n)] = dict(photos=used, covered=round(float((img.max(-1) > 12).mean()), 3))
        print(f"domain {n}: {record[str(n)]['covered']:.0%} covered from {len(used)} photo(s)", flush=True)
    source = out_dir / "SOURCE.json"
    old = json.loads(source.read_text()) if source.exists() else {}
    old.update(imagery=label, files=[str(p) for p in paths[:1]] if len(paths) == 1 else str(paths[0].parent),
               grid=f"EPSG:{DOMAIN_EPSG}, 1 m, turned and flipped onto the editor frame (ocean at top)",
               script=Path(__file__).name, domains={**old.get("domains", {}), **record})
    source.write_text(json.dumps(old, indent=2) + "\n")


if __name__ == "__main__":
    main()
