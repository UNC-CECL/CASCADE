"""
The aerial photographs of a stretch of domains through the hindcast years, to judge whether overwash happened there.

    python HAT_first_above_berm_overwash_aerials.py                    # GIS 63-67
    python HAT_first_above_berm_overwash_aerials.py --gis 60 70

Each year's photographs (gis_sources/aerial_imagery; site_layer.hat_aerial_imagery), turned a quarter (north to the right, the ocean at
the bottom, as the overwash GIF), with the domain outlines (gis_sources/domains.geojson): north-south strips, as the model's grids are cut from north-up clips with
east-west profiles, so they lean against the coast where it turns (10-15 degrees here). Years: the USGS scans of the USACE flights of Oct 1995-1998 and 18 Oct 2002 (the last
before Isabel; the 2002 frames are read inside their delivery zips, nothing extracted), Hannah's Google Earth mosaic of
25 May 2004 (eight months after Isabel) and the NOAA mosaic of Mar 2008. The 2009 Google Earth captures are not
georeferenced here and are left out. Under each photo, the overwash both module-off runs made since the photo before
(calendar years, so approximate at the edges): cal_step2_growth_noscrape_v3ref (original dunes) and
cal_step2_growth_noscrape_fab2 (first above the berm, pass 2). Writes a PDF (all years on page 1, then one page each)
to <workspace>/output/raw_runs/experiments/2026-12-02-dunes-first-above-berm-start/figures/
4-overwash-check/.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-03
"""
from __future__ import annotations

import argparse
import glob
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import rasterio  # noqa: E402
from affine import Affine  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from rasterio.warp import Resampling, reproject, transform_bounds  # noqa: E402
from shapely.geometry import box  # noqa: E402

HERE = Path(__file__).resolve().parent
_HAT = next(p for p in HERE.parents if (p / "site_layer").is_dir())
sys.path.insert(0, str(_HAT))
sys.path.insert(0, str(HERE))
from site_layer.hat_aerial_imagery import AERIAL_ROOT, year_files  # noqa: E402
from site_layer.hat_gis_root import GIS_ROOT  # noqa: E402

ZIP_2002 = AERIAL_ROOT / "_delivered" / "usgs_henderson_2025_draft" / "Hatteras_Georeferenced_DRAFT" / "2002" / "2002_georef_TIF"
# (year, date shown, source); the dates from aerial_imagery/README.md
YEARS = ((1995, "18 Oct 1995", "USGS scan, USACE flight"), (1996, "14 Oct 1996", "USGS scan, USACE flight"),
         (1997, "12 Oct 1997", "USGS scan, USACE flight"), (1998, "2 Oct 1998", "USGS scan, USACE flight"),
         (2002, "18 Oct 2002", "USGS scan, USACE flight: last before Isabel"),
         (2004, "25 May 2004", "Google Earth mosaic: eight months after Isabel"),
         (2008, "26–27 Mar 2008", "NOAA orthomosaic"))
MONTH = {1995: 10, 1996: 10, 1997: 10, 1998: 10, 2002: 10, 2004: 5, 2008: 3}
NAMED = {1999: "Dennis", 2003: "Isabel", 2006: "Nov nor'easter"}
RES_M, PAD_M = 1.5, 120.0
OUTLINE_C = "#ffd60a"


def files_for(year):
    if year == 2002:
        return [f"/vsizip/{z}/{Path(z).stem}.tif" for z in sorted(glob.glob(str(ZIP_2002 / "*.zip")))]
    return [str(p) for p in year_files(year)]


def frame(polys, crs):
    """The domains turned a quarter (Hannah, 2026-12-03): north to the right, the ocean (east) at the bottom, as the
    overwash GIF. An exact 90 degree turn, so the domain boxes (north-south strips, east-west profiles, as the model's
    grids) stay upright rectangles. Returns the affine, size, map -> plot km, window."""
    pts = np.vstack([np.array(p.exterior.coords) for p in polys])
    x0, y0 = pts.min(0) - PAD_M
    x1, y1 = pts.max(0) + PAD_M
    t = Affine(0.0, RES_M, x0, RES_M, 0.0, y0)   # column -> north, row -> east (row 0 the west edge, at the top)
    W, H = int((y1 - y0) / RES_M), int((x1 - x0) / RES_M)
    to_uv = lambda xy: np.c_[xy[:, 1] - y0, x1 - xy[:, 0]]
    return t, W, H, to_uv, box(x0, y0, x1, y1)


def read(files, t, W, H, crs, win):
    """(H, W, 3) uint8 on the grid; earlier files win (a mosaic first, frames fill its gaps)."""
    out = np.zeros((3, H, W), np.uint8)
    filled = np.zeros((H, W), bool)
    for p in files:
        try:
            src = rasterio.open(p)
        except rasterio.errors.RasterioIOError:
            continue
        with src:
            if src.crs is None or not box(*transform_bounds(src.crs, crs, *src.bounds)).intersects(win):
                continue
            sb = transform_bounds(crs, src.crs, *win.bounds)
            w = src.window(*sb).round_offsets().round_lengths()
            try:
                w = w.intersection(rasterio.windows.Window(0, 0, src.width, src.height))
            except rasterio.errors.WindowError:
                continue
            unit = 0.3048 if "foot" in str(src.crs).lower() or "feet" in str(src.crs).lower() else 1.0
            step = max(1, int(RES_M / 2 / (src.res[0] * unit)))
            oh, ow = max(1, int(w.height // step)), max(1, int(w.width // step))
            arr = src.read(window=w, out_shape=(src.count, oh, ow), resampling=Resampling.average)
            st = src.window_transform(w) * Affine.scale(w.width / ow, w.height / oh)
            arr = np.repeat(arr, 3, 0) if arr.shape[0] == 1 else arr[:3]
            tmp = np.zeros((3, H, W), np.uint8)
            reproject(arr, tmp, src_transform=st, src_crs=src.crs, dst_transform=t, dst_crs=crs,
                      resampling=Resampling.bilinear)
            new = (tmp.max(0) > 0) & ~filled
            out[:, new] = tmp[:, new]
            filled |= new
    rgba = np.dstack([np.moveaxis(out, 0, -1), np.where(filled, 255, 0).astype(np.uint8)])  # no photo: see-through
    return rgba, filled.mean()


def model_overwash(lo, hi):
    """{year: (v3, pass 2)} each calendar year's overwash, mean of the domains (m3/m)."""
    import HAT_first_above_berm_overwash_gif as G
    from cascade_pipeline.domains import DEFAULT_DOMAINS
    models = [G.load(run) for run, *_ in G.CASES]
    geo = DEFAULT_DOMAINS.for_total(len(models[0].barrier3d))
    n_t = len(models[0].barrier3d[geo.gis_to_pad(lo)].QowTS)
    return {G.START_YEAR + t: tuple(np.mean([m.barrier3d[geo.gis_to_pad(g)].QowTS[t] for g in range(lo, hi + 1)])
                                    for m in models) for t in range(1, n_t)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--gis", type=int, nargs=2, default=(63, 67), metavar=("FIRST", "LAST"))
    args = ap.parse_args()
    lo, hi = args.gis
    import geopandas as gpd
    from hatteras_paths import WORKSPACE
    d = gpd.read_file(GIS_ROOT / "domains.geojson")
    d = d[d.domain_id.between(lo, hi)].sort_values("domain_id")
    crs = d.crs
    polys = list(d.geometry)
    t, W, H, to_uv, win = frame(polys, crs)
    qow = model_overwash(lo, hi)

    panels = []
    prev = None
    for year, date, source in YEARS:
        img, cover = read(files_for(year), t, W, H, crs, win)
        print(f"{year}: {cover:.0%} of the frame covered")
        note = ""
        if prev is not None:
            yrs = [y for y in range(prev + 1, year + 1) if y in qow and not (y == year and MONTH[year] < 7)]
            v3, f2 = (sum(qow[y][k] for y in yrs) for k in (0, 1))
            named = ", ".join(NAMED[y] for y in yrs if y in NAMED)
            span = f"{yrs[0]}" if len(yrs) == 1 else f"{yrs[0]}–{yrs[-1]}" if yrs else ""
            note = (f"Model overwash {span}{' (' + named + ')' if named else ''}, mean of domains {lo}–{hi}: "
                    f"original dunes {v3:.0f}, pass 2 {f2:.0f} m³/m") if yrs else ""
        panels.append((year, date, source, img, note))
        prev = year

    def draw(ax, year, date, source, img, note, big=False):
        ax.imshow(img, extent=(0, W * RES_M / 1000, 0, H * RES_M / 1000), interpolation="bilinear")
        ax.set_facecolor("0.88")  # no photograph
        for g, p in zip(d.domain_id, polys):
            uv = to_uv(np.array(p.exterior.coords)) / 1000
            ax.plot(uv[:, 0], uv[:, 1], color=OUTLINE_C, lw=1.4 if big else .9)
            c = to_uv(np.array(p.centroid.coords))[0] / 1000
            ax.text(c[0], uv[:, 1].max() + .02, str(g), color=OUTLINE_C, ha="center", va="bottom",
                    fontsize=12 if big else 9, fontweight="bold")
        ax.set_title(f"{date}  ·  {source}", loc="left", fontsize=13 if big else 10, fontweight="bold")
        if note:
            ax.text(0, -.07 if big else -.12, note, transform=ax.transAxes, fontsize=11 if big else 8.5, color="0.25",
                    va="top")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlim(0, W * RES_M / 1000)
        ax.set_ylim(0, H * RES_M / 1000)

    import HAT_first_above_berm_overwash_gif as G
    out = G.OUT_DIR / f"aerials_gis{lo}-{hi}_1995_2008.pdf"
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "Arial"})
    aspect = H / W
    title = f"Domains {lo}–{hi} in the aerial photographs, 1995–2008: did overwash reach here?"
    with PdfPages(out) as pdf:
        rows = int(np.ceil(len(panels) / 2))
        fig, axes = plt.subplots(rows, 2, figsize=(16, rows * 8 * aspect + 2.2))
        for ax, p in zip(axes.flat, panels):
            draw(ax, *p)
        for ax in list(axes.flat)[len(panels):]:
            ax.axis("off")
        fig.suptitle(title, x=.02, ha="left", fontsize=15, fontweight="bold")
        fig.text(.02, .005, f"Turned a quarter: north to the right, ocean (east) at the bottom, sound (west) at the top. Grey: no photograph. Yellow: the "
                 f"model domains (500 m alongshore each). Model overwash: the module-off hindcast runs of 2026-12-03, "
                 f"calendar-year totals between photographs.", fontsize=9, color="0.35")
        fig.tight_layout(rect=(0, .02, 1, .97), h_pad=3.2)
        pdf.savefig(fig)
        fig.savefig(out.with_name(out.stem + "_overview.png"), dpi=130)
        plt.close(fig)
        for p in panels:
            fig, ax = plt.subplots(figsize=(16, 16 * aspect + 1.4))
            draw(ax, *p, big=True)
            fig.tight_layout(rect=(0, .04, 1, 1))
            pdf.savefig(fig)
            plt.close(fig)
    print(f"wrote {out} (overview + {len(panels)} pages) and {out.stem}_overview.png")


if __name__ == "__main__":
    main()
