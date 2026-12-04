# first_above_berm - a colleague's dune pick, run on Hatteras (test, 2026-11-30)

Her method, kept as close to hers as possible: on each raw (not straightened) profile,
from the ocean landward, the front dune row D1 is the first cell strictly above the berm
(1.7 m NAVD88) and the back row D2 is the next cell landward; the interior starts after D2.
Dune height = cell elevation minus the berm, 0.1 m where that is negative. Picks can be
corrected by hand in her editor (pick a D1, or exclude cells). The editor writes to its own
review folder and never changes its inputs or v3.

## Files (folders by step since 2026-12-02)

| folder / file | whose | what |
|---|---|---|
| **`editor/`** | | **picking and reviewing** |
| `editor/open_editor.py` + `open_editor_1996.bat`, `_2009.bat`, `_1996_window.bat`, `_2009_window.bat` | ours | one-click launch (replaces her Mac `.command`, kept in `original/`); makes the inputs first if missing |
| `editor/interactive_first_above_berm.py` | hers, adapted | the editor (Tk window or `--browser`), `--export` writes a run |
| `editor/run_first_above_berm.py` | hers, adapted | settings, two-row export, figures |
| `editor/hat_road_masks.py` | ours | NC-12 from the road masks, in place of her `road_geojson.py` |
| **`inputs/`** | | **once per start, on D:** |
| `inputs/HAT_first_above_berm_inputs.py` | ours | your arrays and NC-12 masks into her layout |
| `inputs/HAT_first_above_berm_aerials.py` | ours | aerial photo per domain on the editor grid (1996: USGS 1996 frames; 2009: NOAA 2008-03 mosaic) |
| **`outputs/`** | | **from a finished review** |
| `outputs/HAT_first_above_berm_to_version.py` | ours | an export -> a 2-dune-topo version the runs load (`variants/fab_1996_pass2`: topography, front row, `dunes_back/`, `road_setback.csv`) |
| `outputs/HAT_first_above_berm_review_pdf.py` | ours | the review as one PDF for a peer: island map, five 9 km sections, one page per domain, Table S1, methods and data sources |
| `outputs/HAT_first_above_berm_start_atlas.py` | ours | one PDF page per domain: v3 and the new version's starting island side by side, the road, dune heights |
| `outputs/HAT_first_above_berm_island_grids.py` | ours | island-grid figures of a version |
| `outputs/HAT_first_above_berm_template_zip.py` | ours | rebuilds the lab template's zip (code from `../first_above_berm_template/`, example data from D:) |
| `original/` | hers, unchanged | both scripts and her Mac launcher as she sent them |

The general lab version (no Hatteras paths, `1_site_config.py`, scripts numbered by step) is `../first_above_berm_template/`.

## Run

Double-click `editor/open_editor_1996_window.bat` (or `_2009`, or the browser `.bat`), or
`python editor/open_editor.py --start 1996 --window [--domain N]`. It makes the
start's inputs if missing, reopens the review (marks kept), lists the domains still missing a D1 or D2
and opens on the first. 1996 is on http://127.0.0.1:8988, 2009 on 8989, so both can be open at once.
Press **N** to jump to the next domain to look at. `ALSO_CHECK` in `open_editor.py` lists picks that
are wrong but complete (GIS 85 profile 10, the Rodanthe pier), which N cannot find.

By hand:

    # once per start: inputs to <start>/2-dune-topo/variants/first_above_berm/{elevation,road}/ on D:
    python inputs/HAT_first_above_berm_inputs.py --start 1996-start

    # the editor; HAT_FAB_START picks the start (PowerShell: $env:HAT_FAB_START = "2009-start")
    HAT_FAB_START=1996-start python editor/interactive_first_above_berm.py \
        --source-directory D:/.../1996-start/2-dune-topo/variants/first_above_berm/elevation --dataset-year 1996 --browser

    # later sessions reopen the review: drop --source-directory
    # write a run without opening a window:
    HAT_FAB_START=1996-start python editor/interactive_first_above_berm.py \
        --source-directory D:/.../elevation --dataset-year 1996 \
        --export <review>/outlier_review/first_above_berm/exports/<time>_passN
    # then the version the runs load:
    python outputs/HAT_first_above_berm_to_version.py --start 1996-start --export <that folder> --name fab_1996_passN

The review folder is `<start>/2-dune-topo/variants/first_above_berm/first_above_berm_review/`.

**Reviewing with a peer (2026-12-01).** Every panel has a letter (a-f) to point at, units, NAVD88 beside
MHW, ocean/sound labels and 100 m scale bars; the title line says the domain, the start, whether it is
reviewed and what was edited. Under the plots:
- **Reason for edits** buttons (keys **1-4**: spike, pier / structure, data gap,
  other), saved per domain with the note in `review_progress.json` (`tags`); the PDF counts them.
- **Line** mode (key **L**): click where a stretch of dune line starts and where it ends; D1 is set on every
  profile between, on the straight line (water cells skipped). One U undoes the whole line.
- **Wide view** (key **Z**): map, aerial and profile reach 250 m behind D1, the map filling its column.
- **Save figure (PNG)**: the current view without the controls, 200 dpi, to
  `outlier_review/first_above_berm/figures/<year>_GIS<nn>_profile<nn>_<time>.png`.
- `python outputs/HAT_first_above_berm_review_pdf.py [--start 2009] [--label "pass 2"] [--domains 21 45] [--summary-only]`
  (restyled 2026-12-03): page 1 the island (lidar with the crests above, model domains below, at the BRIE offsets;
  villages one grey shade, NCDOT hot spots in dark red dashed boxes, NC-12 magenta); five 9 km section pages (each
  profile aligned on its shoreline, crests as black/red dots, crest heights alongshore; `--no-sections`); one page per
  domain (aerial, lidar, dune zoom, model domain, ten profiles; ocean at the bottom, `--domain-ocean top` for the
  lab's orientation); Table S1; a methods and data page with the 1996 sources from `gis_sources/DATA_CITATIONS.md`.
  Running footer with page numbers; distances in metres. Writes `outlier_review/first_above_berm/review_pdf/`. Reads only.
- `--headless-preview out.png --clean` draws one domain the same way without opening a window.

## Orientation

Her arrays are (200, 50) with the ocean at the top; ours are (50, 200), ocean on the right,
and `HAT_dune_topo_extractor.py` reverses the alongshore order (`ALONGSHORE_FLIP = True`).
The inputs script turns each array (`np.rot90`) and applies the same flip, so her outputs
line up profile for profile with v3 (island width per profile vs v3: r = 0.96-1.00).
Her outputs are ocean-first cross-shore, like ours.

## What was changed in her code (every change is marked `# HAT:`)

- 40 domains -> `N_DOMAINS = 90` everywhere (loops, the domain box, Next/Previous wrap).
- Paths: `SOURCE`, `ROAD`, `POLYGONS`, the default review folder -> the D: folders above;
  `YEAR` 2011 -> the start year (file names only); `--dataset-year` also accepts 2009.
- Berm 2.0 -> 1.7 m NAVD88 in the runner (her editor already defaulted to 1.7).
- Road: `hat_road_masks.load_road_line` (centre of the NC-12 mask cells per profile) replaces
  her GeoJSON + domain polygon reader; `POLYGONS` points at the same mask file.
- Her Nov11 extractor (`dune_topo_extractor_v4_Nov11.py`) is not here; it is used only by
  the `window_max` rule. Without it the checksum guards the runner file itself, so editing
  the runner (or adding her extractor) makes an existing review refuse to open: start a new one.
- Matplotlib's config folder: her Mac `/private/tmp` path -> the system temp folder.
- Dune rule unchanged: her first cell above the berm, checked domain by domain by hand (Roya, 2026-12-01:
  "first cell above the berm, then quality check for random high dunes or spikes"). Her 2000 Pea Island hand
  picks (read from her `all_domains.pdf`) sit at the seaward foot of the foredune, which on her lidar is the
  first cell above the berm; on Hatteras's wide beach it can be a berm crest or the upper beach. A skip rule
  for cells with wet sand or water behind them was tried 2026-12-01 and removed to keep her method.
- Middle column redrawn (`draw_check_panels`): the selected profile zoomed on beach and dune; D1's cross-shore
  row along all 50 profiles with the shoreline; D1/D2 height above the berm along all 50. Click a dot to select.
  Matplotlib's P (pan) and Left/Right (view history) keys are turned off.
- Review aids: R / button marks a domain reviewed, a note box per domain (both in
  `first_above_berm_review/outlier_review/first_above_berm/review_progress.json`, beside her marks file);
  orange rings flag a D1 more than 2 cells seaward of the median D1 of 3 profiles each side, or sticking up
  more than 1 m above the cell behind it and the same cell on both neighbouring profiles;
  N visits incomplete and flagged-unreviewed domains. Flags change nothing.
- Aerial panel above the elevation map (`draw_aerial`), same cells, zoom and pan; clicks work on it too.
- Editor conveniences: N key / `--first-incomplete` (jump to domains still missing a D1 or D2),
  title colour 1996 dark blue `#2166ac`, 2009 light blue `#6baed6` (hers: blue / orange).
- Markers (2026-12-03): D1 black dot, D2 red dot, hand-picked D1 a black ring, D1 before edits an open grey
  circle (hers: D1 red star, D2 open red circle, hand pick red star); `D1_C`/`D2_C` in the editor, which
  restyles the runner's map dots (`restyle_map_dots`): the runner is hash-locked by the review, never edit it.
- Figure titles say Hatteras. Her `window_max` batch (`run_first_above_berm.py main`, the
  `choose_run` caps for domains 34-40) is Pea Island specific and was left alone.

Same as ours, unchanged: MHW 0.36 m NAVD88, water -3.0 m MHW, beach threshold 0.5 m MHW,
10 m cells, 50 profiles, output in dam above MHW (dunes in dam above the berm).

## Output differs from v3 in two ways the runs will need

- The dune file has 100 values (row 1 profiles 0-49, then row 2); Barrier3D's input here is
  50 values copied into both rows, so a run needs the back row set separately, as
  `HAT_dune_collision.py` does for `MAXMED_START`.
- A domain with a profile lacking a real D1 or D2 goes to `incomplete/domain_<N>/` with a
  `status.json`, not to the model-ready folders; fix it in the editor before exporting.

## Running it (1996)

**Pass 2 (2026-12-02, current).** All 90 domains re-picked and reviewed (Line tool on most profiles), exported
to `exports/20261202_001154_pass2/` and made into the version `1996-start/2-dune-topo/variants/fab_1996_pass2`.
D1 median 1.30 m above the berm (pass 1: 0.39), D2 2.67 m (pass 1: 1.04); D1 moved a median 30 m landward of
the rule's cell. Review PDF in `first_above_berm_review/outlier_review/first_above_berm/review_pdf/`.
**Updated 2026-12-03** (same name, no new version): domains 35, 49, 50, 63-66 and 81 re-picked after reading the
section pages (D1 a median 40-60 m seaward; 81 10 m), exported to `exports/20261203_172054_pass2_update/` and
`fab_1996_pass2` rebuilt from it; the 2 December version is kept as `variants/_archive/fab_1996_pass2_20261202`. Only
those eight domains' dunes, interior and road setback changed. Review notes reworded the same day (backups beside
the live files: `*.pass2_before_redo_20261203.json`, `review_progress.before_note_rewrite_20261203.json`). The model
runs on it (`_fab2`) are still to do.


**Pass 1 (kept, not right).** Hannah judged these first picks wrong and is selecting again. Pass 1 is the
version `fab_1996_pass1` (renamed from `fab_1996`), its picks kept beside the live review as
`exclusions.pass1.json` and `review_progress.pass1.json` (and in its export folder); the `_fab` runs below used
it. The live review was cleared for pass 2, to be exported as `fab_1996_pass2`.

The 1996 pass 1 review (90/90 reviewed, 83 exclusions in 42 domains, 56 hand picks) was exported to
`first_above_berm_review/outlier_review/first_above_berm/exports/20261201_090919_027753/` and made into the version
`1996-start/2-dune-topo/variants/fab_1996_pass1` with `HAT_first_above_berm_to_version.py`. `HAT_dune_collision.py` runs it
as `cal_step2_growth_noscrape_fab` (no collision) and `cal_toeberm_cs2_fab` (lower both rows): the topo version is
pinned to fab_1996_pass1, the back row set from `dunes_back/` (`fab_start`), and NC-12's setback taken from the version's
`road_setback.csv`, measured in these arrays (median road distance behind the dune rows; v3's road span). Against v3
the road sits a median 50 m further behind the dune line; less at GIS 84-86 (the 1996 road crosses her dune rows on
some profiles) and 160-235 m more at GIS 33-35 and 65-67 (her D1 well seaward of v3's dune).


## Hindcast tests (`hindcast_tests/`, 2026-12-04)

Starting-dune testing, not collision testing: the module-off 1996-2009 runs on v3, pass 1 and pass 2 and their
figures live in the experiments study `output/raw_runs/experiments/topography-and-domains/2026-12-02-first-above-berm-start/`
(its README). `HAT_first_above_berm_position.py` (position change; moved out of `HAT_collision_on_off_position.py`),
`HAT_first_above_berm_overwash_gif.py` and `HAT_first_above_berm_overwash_aerials.py` write there. The runs are still
launched by `HAT_dune_collision.py` (its `FAB_TEST` variants), which now writes them to the study.
