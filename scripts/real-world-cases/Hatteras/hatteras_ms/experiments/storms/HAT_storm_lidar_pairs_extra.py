"""
More storm lidar pairs for the C1/C2 dune-loss fit: Irene 2011, Sandy 2012, Matthew 2016, Florence 2018 (2017 pair).

    python scripts/real-world-cases/Hatteras/hatteras_ms/experiments/storms/HAT_storm_lidar_pairs_extra.py [--storm irene]

Hannah, 2026-12-10: "yes download the Post-Ida lidar and add the other pairs" (Post-Ida was already on disk; Nor'Ida
and the island-wide Isabel 2001->2004 pair are built by HAT_storm_lidar_runup.py). Same method as that script
(10 m cells, back-barrier datum shift, classify()), with two differences:
  - the dune toe is re-picked on each pair's pre-storm survey: the first cell from the ocean at or above the berm
    (1.7 m NAVD88), not the 1996 fab_manual pick, which is 15-20 years old by these surveys;
  - the pairs are months to years apart, so the storm window is the whole interval between the flights and Rhigh the
    largest event in it (Long et al. 2014 used pairs up to three years apart, e.g. Ike).
Pairs (D:/research/UNC/ch1_hatteras/gis_sources/elevation):
    irene     USACE NCMP Aug 2009 (survey cache)          -> NOAA NGS Post-Irene lidar 28-29 Aug 2011 (laz)
    sandy     NOAA NGS Post-Irene 28-29 Aug 2011 (laz)    -> USGS Post-Sandy lidar Nov 2012 (laz)
    matthew   NOAA Post-Sandy DEM Nov 2013-Jun 2014 (1 m) -> USACE Post-Matthew DEM Oct-Dec 2016 (1 m)
    florence  USACE NCMP DEM Jun-Sep 2017 (1 m)           -> USACE Post-Florence DEM 2-15 Oct 2018 (1 m)
Writes 2-water-levels/3-lidar-runup/tables/<storm>_lidar_pair_profiles.csv (columns as <storm>_lidar_runup_profiles)
and <storm>_lidar_pair_datum.csv.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-10
"""
from __future__ import annotations

import argparse
import glob
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import from_bounds

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("L", HERE / "HAT_storm_lidar_runup.py")
L = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(L)

# --- CONFIG ------------------------------------------------------------------
EL = Path("D:/research/UNC/ch1_hatteras/gis_sources/elevation")
LAZ_2011 = EL / "lidar/2011/noaa_2011_post_irene_NC_J1437890"
LAZ_2012 = EL / "lidar/2012/noaa_2012_usgs_postsandy_2488"
DEM_2014 = sorted(glob.glob(str(EL / "dem/2014/noaa_2014_NOAA_Post_Sandy_DEM_Job1076021/*_0*_0*.tif")))
DEM_2016 = sorted(glob.glob(str(EL / "dem/2016/noaa_2016_USACE_post_matthew_Job1076022/2016_USACE*_0*_0*.tif")))
DEM_2017 = sorted(glob.glob(str(EL / "dem/2017/noaa_usace2017_east_coast_dem_Job1076023/usace2017*_0*_0*.tif")))
DEM_2018 = sorted(glob.glob(str(EL / "dem/2018/noaa_usace2018_post_florence_dem_Job1076024/usace2018*_0*_0*.tif")))
PAIRS = {   # storm: (pre source, post source, interval between the flights = the Rhigh window, label)
    "irene": (("cache", 2009), ("laz", LAZ_2011), ("2009-08-25", "2011-08-29"), "Irene 2011 (Aug 2009 -> Aug 2011)"),
    "sandy": (("laz", LAZ_2011), ("laz", LAZ_2012), ("2011-08-30", "2012-11-10"), "Sandy 2012 (Aug 2011 -> Nov 2012)"),
    "matthew": (("dem", DEM_2014), ("dem", DEM_2016), ("2014-06-01", "2016-10-15"), "Matthew 2016 (2014 -> Oct 2016)"),
    "florence": (("dem", DEM_2017), ("dem", DEM_2018), ("2017-09-16", "2018-10-02"), "Florence 2018 (2017 -> Oct 2018)"),
}
BERM_MHW = 1.7 - L.MHW      # m above MHW: the toe is the first cell from the ocean at or above it
CHUNK = 5_000_000
# -----------------------------------------------------------------------------


def grids():
    clips = L.product(L.S.STARTS[L.P.START][0]).gapfill_1m
    return {g: L.S.clip_grid(clips / f"clip_domain_{g}_filled.tif") for g in range(1, 91)}


def bounds(grid):
    t, (h, w), _ = grid
    xs, ys = (t.c, t.c + w * t.a), (t.f, t.f + h * t.e)
    return min(xs), min(ys), max(xs), max(ys)


def laz_points(folder, gr):
    """Ground (class 2) points inside any domain's clip, read in chunks (else all but noise)."""
    import laspy
    bb = np.array([bounds(g) for g in gr.values()])
    out = []
    for f in sorted(folder.glob("*.laz")):
        with laspy.open(f) as fh:
            for pts in fh.chunk_iterator(CHUNK):
                x, y, z = np.asarray(pts.x), np.asarray(pts.y), np.asarray(pts.z)
                c = np.asarray(pts.classification)
                keep = (c == 2) if (c == 2).any() else (c != 7)
                inside = np.zeros(len(x), bool)
                for x0, y0, x1, y1 in bb:
                    inside |= (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1)
                m = keep & inside
                if m.any():
                    out.append(np.column_stack([x[m], y[m], z[m]]))
    return np.vstack(out) if out else np.empty((0, 3))


def dem_points(tiles, grid):
    """The DEM's 1 m cells inside the domain's clip as points (x, y, z m NAVD88)."""
    x0, y0, x1, y1 = bounds(grid)
    out = []
    for f in tiles:
        with rasterio.open(f) as r:
            b = r.bounds
            if b.right < x0 or b.left > x1 or b.top < y0 or b.bottom > y1:
                continue
            win = from_bounds(max(x0, b.left), max(y0, b.bottom), min(x1, b.right), min(y1, b.top), r.transform)
            win = win.round_offsets().round_lengths()
            z = r.read(1, window=win, masked=True).astype(float).filled(np.nan)
            if r.nodata is not None:
                z[z == r.nodata] = np.nan
            z[(z < -50) | (z > 50)] = np.nan
            tr = r.window_transform(win)
            rr, cc = np.nonzero(np.isfinite(z))
            out.append(np.column_stack([tr.c + (cc + .5) * tr.a, tr.f + (rr + .5) * tr.e, z[rr, cc]]))
    return np.vstack(out) if out else np.empty((0, 3))


def side(src, gr):
    """{gis: array on the domain grid, m MHW} for one survey."""
    kind, what = src
    if kind == "cache":
        arrays = dict(np.load(L.P.CACHE))
        return {g: arrays[f"{what}_{g}"].astype(float) for g in gr}
    if kind == "laz":
        print(f"  reading {what.name} ...", flush=True)
        pts = laz_points(what, gr)
        print(f"  {len(pts):,} points", flush=True)
        return {g: L.on_domain(pts, gr[g]) for g in gr}
    return {g: L.on_domain(dem_points(what, gr[g]), gr[g]) for g in gr}


def toe_of(pre_row):
    """First cell from the ocean at or above the berm, with a finite value."""
    ok = np.isfinite(pre_row) & (pre_row >= BERM_MHW)
    return int(np.argmax(ok)) if ok.any() else None


def run(storm):
    pre_src, post_src, window, label = PAIRS[storm]
    print(f"\n{storm}: {label}", flush=True)
    gr = grids()
    pre, post = side(pre_src, gr), side(post_src, gr)
    rows, datum = [], []
    for g in gr:
        a, b = pre[g], post[g]
        if not np.isfinite(a).any() or not np.isfinite(b).any():
            continue
        toes = {j: toe_of(a[j]) for j in range(a.shape[0])}
        toes = {j: t for j, t in toes.items() if t is not None}
        back = np.zeros_like(a, bool)
        for j, t in toes.items():
            back[j, t + L.DATUM_FROM:] = True
        both = back & np.isfinite(a) & np.isfinite(b)
        own = float(np.median((b - a)[both])) if both.sum() >= L.DATUM_MIN_CELLS else np.nan
        datum.append(dict(gis=g, back_cells=int(both.sum()), own_shift_m=own, toes=len(toes)))
        pre[g] = (a, b, toes)
    dat = pd.DataFrame(datum)
    island = float(dat.own_shift_m.median())
    dat["post_minus_pre_m"] = dat.own_shift_m.fillna(island)
    print(f"  post minus pre on the back-barrier: island median {island:+.2f} m", flush=True)
    sh = dat.set_index("gis").post_minus_pre_m
    for g in sh.index:
        a, b, toes = pre[g]
        for j, t in toes.items():
            r = L.classify(a[j], b[j] - sh[g], t)
            if r:
                rows.append(dict(gis=g, profile=j, **r))
    t = pd.DataFrame(rows)
    out = L.LIDAR_DIR / "tables"
    out.mkdir(parents=True, exist_ok=True)
    t.to_csv(out / f"{storm}_lidar_pair_profiles.csv", index=False, float_format="%.3f")
    dat.to_csv(out / f"{storm}_lidar_pair_datum.csv", index=False, float_format="%.3f")
    print(f"  {len(t)} profiles, GIS {t.gis.min()}-{t.gis.max()}: " +
          ", ".join(f"{k} {int((t.regime == k).sum())}" for k in ("overwash", "collision", "swash")), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--storm", choices=list(PAIRS))
    a = ap.parse_args()
    for s in ([a.storm] if a.storm else list(PAIRS)):
        run(s)


if __name__ == "__main__":
    main()
