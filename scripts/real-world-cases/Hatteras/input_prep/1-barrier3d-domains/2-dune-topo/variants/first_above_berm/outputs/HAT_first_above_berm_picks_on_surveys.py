"""
The 1996 starting dune picks (fab_manual, was fab_1996_pass2) drawn on every lidar survey of the 1996-2009 hindcast, one page per domain.

    python HAT_first_above_berm_picks_on_surveys.py              # all 90 domains
    python HAT_first_above_berm_picks_on_surveys.py --gis 9 13   # a range
    python HAT_first_above_berm_picks_on_surveys.py --rebuild    # re-read the surveys (else the cache)

To see what the dune at the picks did as the island evolved: did it stay, erode, roll landward, flatten (Isabel),
or get rebuilt elsewhere (Buxton after NC-12 moved in 1999)? A viewing tool, not a score (Hannah, 2026-12-04, after
the dune height figure was put on hold).

Each page: the 1996 start (the 10 m arrays the picks were made on) and the nine surveys of the 1996-start table
(1996-2005 coarse grids, 2009 1 m), each on the start's 10 m domain grid exactly as HAT_survey_dune_crests.py puts
them (its STARTS, vertical offsets and unit detection; 1 m clip -> 10 m), oriented as the picks were made (ocean
first, profiles NOT straightened), so the picks sit on the same cells in every panel. Fixed markers: the pass 2 front
row D1 (black) and back row D2 (red), from the export's dune_source_rows.csv. m above MHW on the review's colour
scale, ocean at the bottom, grey where a survey has no data. Cropped across the shore to the dune zone (10 cells
seaward of the most seaward D1 to 45 cells landward of the most landward D2), the same for every panel.

Writes picks_on_surveys_fab_manual.pdf (or _gis<a>-<b>.pdf) into the version's folder,
2-dune-topo/2-first-above-berm/fab_manual; the survey arrays are cached in the editor workspace's
first_above_berm_review/outlier_review/first_above_berm/picks_on_surveys/supporting/.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-04
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
_HAT = next(p for p in HERE.parents if (p / "site_layer").is_dir())
sys.path.insert(0, str(_HAT))
sys.path.insert(0, str(_HAT / "input_prep" / "1-barrier3d-domains" / "3-survey-crests"))
import HAT_survey_dune_crests as S  # noqa: E402
from site_layer.hat_topo_version import dune_topo_variant_dir, version_dir  # noqa: E402

START = "1996-start"
VERSION = "fab_manual"                 # was fab_1996_pass2
# The editor workspace, wherever it is (variants/first_above_berm or 2-first-above-berm/review since 2026-12-04)
EXPORT = (dune_topo_variant_dir(START, "first_above_berm") / "first_above_berm_review" / "outlier_review"
          / "first_above_berm" / "exports" / "20261203_172054_pass2_update")
# The PDF goes in the version's own folder, beside the dunes it shows (Hannah, 2026-12-04); the survey cache stays
# in the editor workspace
OUT_DIR = version_dir(START, VERSION)
CACHE = EXPORT.parent.parent / "picks_on_surveys" / "supporting" / "survey_arrays_1996_start.npz"
MHW = S.X.MHW_M
VMIN, VMAX = -3.0, 11.37          # the review PDF's terrain scale, m above MHW
D1_C, D2_C = "black", "#e31a1c"
SEAWARD, LANDWARD = 10, 45        # crop, cells beyond the picks
SHORT = {1996: "coarse grid", 1999: "after Dennis", 2001: "unclassified",
         2004: "after Isabel", 2009: "1 m DEM"}


def orient(arr_navd):
    """The picks' frame: ocean first, profiles as stored (not straightened); m above MHW, nodata NaN."""
    a = S.X.orient_ocean_right(np.asarray(arr_navd, float), S.X.OCEAN_LOC)[:, ::-1]
    a = np.where(np.isfinite(a) & (a > S.X.RAW_NODATA_MAX_NAVD), a, np.nan)
    return a - MHW


def build_cache():
    """{f'{year}_{gis}': (50, n_cross) m MHW} for the start and every survey, as HAT_survey_dune_crests.py reads them."""
    import rasterio
    from site_layer.hat_elevation_products import product
    prod, surveys = S.STARTS[START]
    clips = product(prod).gapfill_1m
    grids = {g: S.clip_grid(clips / f"clip_domain_{g}_filled.tif") for g in range(1, 91)}
    offsets = S.SURVEY_VERTICAL_OFFSET_M.get(START, {})
    out = {f"start_{g}": orient(np.load(S.tv.npy_dirs(START)[0] / f"domain_{g}.npy")) for g in range(1, 91)}
    for year, (kind, path, flown, state, note) in surveys.items():
        files = sorted(path.parent.glob(path.name)) if "*" in path.name else [path]
        srcs = [rasterio.open(f) for f in files]
        try:
            unit = "m" if kind == "mosaic" else S.unit_of(srcs, START, grids)[0]
            scale = S.US_FT if unit == "ft" else 1.0
            for g in range(1, 91):
                on = S.mosaic_on_clip(srcs[0], grids[g]) if kind == "mosaic" else S.raster_on_clip(srcs, grids[g])
                out[f"{year}_{g}"] = orient(S.downsample(on * scale + offsets.get(year, 0.0))).astype(np.float32)
        finally:
            for s in srcs:
                s.close()
        print(f"  {year}: {kind}, {unit}, offset {offsets.get(year, 0.0):+.2f} m", flush=True)
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CACHE, **out)
    return dict(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--gis", type=int, nargs=2, default=(1, 90), metavar=("FIRST", "LAST"))
    ap.add_argument("--rebuild", action="store_true")
    args = ap.parse_args()
    lo, hi = args.gis
    arrays = dict(np.load(CACHE)) if CACHE.exists() and not args.rebuild else build_cache()
    _, surveys = S.STARTS[START]
    picks = pd.read_csv(EXPORT / "dune_source_rows.csv")

    # Check: the start read here must give the export's own elevations at the picks
    worst = 0.0
    for g, d in picks.groupby("domain"):
        a = arrays[f"start_{g}"]
        v = a[d.alongshore_profile.to_numpy(), d.full_source_row_zero_based.to_numpy()]
        worst = max(worst, float(np.nanmax(np.abs(v - d.source_elevation_MHW_m.to_numpy()))))
    print(f"start check: largest difference from the export at the picks {worst:.4f} m")
    if worst > 0.01:
        raise SystemExit("the start arrays do not reproduce the picks' elevations")

    panels = [("start", "1996 start\nthe 10 m arrays the picks were made on")] + [
        (str(y), f"{y} survey\nflown {flown.replace(' to ', '–')}" + (f", {SHORT[y]}" if y in SHORT else ""))
        for y, (_, _, flown, _, _) in surveys.items()]
    cmap = plt.get_cmap("terrain").copy()
    cmap.set_bad("0.75")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / (f"picks_on_surveys_{VERSION}.pdf" if (lo, hi) == (1, 90)
                     else f"picks_on_surveys_{VERSION}_gis{lo}-{hi}.pdf")
    plt.rcParams.update({"font.family": "Arial"})
    with PdfPages(out) as pdf:
        for g in range(lo, hi + 1):
            d = picks[picks.domain == g]
            d1, d2 = d[d.dune_row == 1], d[d.dune_row == 2]
            n_cross = arrays[f"start_{g}"].shape[1]
            r0 = max(0, int(d1.full_source_row_zero_based.min()) - SEAWARD)
            r1 = min(n_cross, int(d2.full_source_row_zero_based.max()) + LANDWARD + 1)
            fig, axes = plt.subplots(2, 5, figsize=(17, 9.2), sharex=True, sharey=True,
                                     gridspec_kw=dict(hspace=.28, wspace=.06))
            for ax, (key, title) in zip(axes.flat, panels):
                a = arrays[f"{key}_{g}"]
                im = ax.imshow(a[:, r0:r1].T, cmap=cmap, vmin=VMIN, vmax=VMAX, origin="lower", aspect="auto",
                               interpolation="nearest", extent=(-0.5, 49.5, r0 - 0.5, r1 - 0.5))
                ax.scatter(d2.alongshore_profile, d2.full_source_row_zero_based, s=7, color=D2_C, lw=0, zorder=3)
                ax.scatter(d1.alongshore_profile, d1.full_source_row_zero_based, s=7, color=D1_C, lw=0, zorder=4)
                ax.set_title(title, fontsize=8.5, loc="left")
                ax.set_xlim(-0.5, 49.5)
                ax.set_ylim(r0 - 0.5, r1 - 0.5)
            for ax in axes[1]:
                ax.set_xlabel("alongshore profile (10 m)", fontsize=9)
            for ax in axes[:, 0]:
                ax.set_ylabel("cross-shore cell (10 m), ocean at the bottom", fontsize=9)
            cb = fig.colorbar(im, ax=axes, shrink=.85, pad=.012)
            cb.set_label("m above MHW (grey: no data)", fontsize=9)
            fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, color=D1_C, label="1996 front row (D1)"),
                                Line2D([], [], ls="", marker="o", ms=4, color=D2_C, label="1996 back row (D2)")],
                       loc="upper right", ncol=2, fontsize=9, frameon=False, bbox_to_anchor=(.9, .975))
            fig.suptitle(f"GIS {g}: the 1996 dune picks ({VERSION}) on every survey, 1996–2009", x=.125, ha="left",
                         y=.975, fontsize=13, fontweight="bold")
            fig.text(.125, .935, "The picks stay where they were made in 1996, so a dune that moved, eroded or was "
                     "rebuilt shows as ground changing under the dots. 1996–2005 are coarse grids (3–9 m): dunes look "
                     "smoother and lower than in the 1 m start.", fontsize=8.5, color="0.35")
            pdf.savefig(fig)
            plt.close(fig)
            if g % 10 == 0:
                print(f"  page GIS {g}", flush=True)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
