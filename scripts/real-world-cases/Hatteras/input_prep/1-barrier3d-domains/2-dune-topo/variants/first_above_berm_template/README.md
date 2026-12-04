# First-above-berm dune editor (template)

An interactive editor for picking the two dune rows that start a CASCADE / Barrier3D run, one domain at a time,
with a hand check of every pick and a review PDF to go through with a colleague.

**The method (Roya's):** on each raw cross-shore profile, read from the ocean landward, the front dune row **D1**
is the first cell strictly above the berm, and the back row **D2** is the next cell landward. The interior starts
behind D2. Dune height is the cell elevation minus the berm. Every domain is then checked by hand: where the rule
caught a spike, a pier or structure, a data gap or a low ridge in front of the dune, you re-pick D1 or exclude the
bad cell.

Original editor and method: Roya. Template, review tools and figures: Hannah A. Henry, Coastal Environmental
Change Lab, UNC Chapel Hill (hahenry@unc.edu). Version 2026-12-02.

## Order

| step | run | what |
|---|---|---|
| 1 | edit `1_site_config.py` | point it at your island's elevation files; set the domains, MHW and berm (once) |
| 2 | `python 2_interactive_first_above_berm.py` | pick and check the dunes, domain by domain; mark each reviewed (R). Close and rerun as often as you like: every click is saved |
| 3 | `python 3_review_pdf.py --label "pass 1"` | the review PDF; go through it with a colleague, fix anything in step 2 |
| 4 | `python 2_interactive_first_above_berm.py --export` | write the reviewed dune rows and interiors for CASCADE |

`run_first_above_berm.py` is never run on its own; the editor uses it.

## Quick start (example data)

Needs Python 3.10+ with `numpy` and `matplotlib` (tested on Python 3.12, numpy 2.0, matplotlib 3.9; Tk comes
with the python.org installer).

    python 2_interactive_first_above_berm.py

The settings already point at `example_data/` (3 domains of Hatteras Island, 1996 lidar), so a window opens on
domain 1. Try a few picks, then close it.

## Your island

1. **Your data.** Make one folder per island and start year, e.g. `my_island_2010/elevation/`, holding
   `Elevation_domain_<N>.npy` for N = 1 ... number of domains. Each array:
   - shape (cross-shore cells, alongshore profiles): (200, 50) by default, 10 m cells
   - **row 0 is the ocean**, rows run landward; each column is one shore-normal profile
   - elevation in **m NAVD88**, every value finite (put no-data as a low number such as -10; anything below
     -3 m MHW is treated as water)
   - the same frame CASCADE uses, so the exported rows and interiors line up with your other inputs
2. **Optional:** a road file (`road_masks.npz`, one boolean mask per domain with keys `domain_<N>`, same shape as
   the elevation; see the road section of `run_first_above_berm.py`) and aerial photos (`aerial/aerial_domain_<N>.png`, cut to the same cells).
   Without them the editor simply leaves out the road and the aerial panel.
3. **Edit `1_site_config.py`:** `SITE`, `DATA_YEAR`, `DATA_DIR` (your folder), `N_DOMAINS`, `MHW_M`,
   `BERM_ELEV_NAVD_M`, and the grid size if yours differs. That is the only file to edit.
4. Run `python 2_interactive_first_above_berm.py`.

For a second island or start year, copy the whole folder and change `1_site_config.py` (give it another
`BROWSER_PORT` if you want both open in the browser at once).

## Using the editor

    python 2_interactive_first_above_berm.py               # desktop window, domain 1
    python 2_interactive_first_above_berm.py --domain 12   # open on domain 12
    python 2_interactive_first_above_berm.py --browser     # in the browser instead
    python 2_interactive_first_above_berm.py --export      # write the reviewed dunes and interiors (no window)

**Every click saves.** Close the window to stop and run it again to carry on. When it opens, the terminal lists
the domains still to look at (flagged or incomplete) and how many are reviewed.

The figure, left to right: (a) aerial photo, (b) elevation map with the picks (red star D1, red circle D2),
(c) the selected profile, (d) where D1 sits along the shore, (e) dune height along the shore, (f) the two dune
rows the model gets, (g) the model grid. Grey open stars / dashed grey lines show where the rule put D1 before your
edits. Orange rings flag profiles worth a look (D1 well seaward of its neighbours, or sticking up above every cell
around it); flags only point and change nothing.

| key | what |
|---|---|
| **P** | Pick dune: click a cell on the map to make it D1 on that profile (D2 is the next landward cell) |
| **L** | Line: click a start cell and an end cell; D1 is set on every profile between, on a straight line (one undo) |
| **E** | Exclude: click a bad cell (a spike); the rule then skips it |
| **I** | Inspect: click to select a profile without changing anything |
| **U** | Undo |
| **Z** | Wide view: see further inland (the map shows 250 m behind the dunes) |
| **1-4** | Reason for the edits: Spike, Pier / structure, Data gap, Other |
| **R** | Mark the domain reviewed |
| **N** | Next domain to look at; **F** next flagged profile in this domain |
| **Left / Right** | Previous / next domain |
| **S** | Save (clicks already autosave) |

Type a note in the Note box and press Enter. **Save figure (PNG)** writes the current domain without the controls
(for slides or a meeting) to the review's `figures/` folder.

## Outputs

Everything goes in `<your folder>/first_above_berm_review/`; your elevation files are never changed.

- `outlier_review/first_above_berm/exclusions.json`: your picks and excluded cells (the live review)
- `outlier_review/first_above_berm/review_progress.json`: reviewed, notes, reasons
- `outlier_review/first_above_berm/exports/<time>/` (from `--export`): per domain
  `topography/Elevation_domain_<N>_interior_<year>.npy` (the interior behind D2, decametres above MHW) and
  `dunes/Elevation_domain_<N>_dunes_<year>.npy` (100 values, decametres above the berm: row 1 for profiles 0-49,
  then row 2), plus `locations/` (D1 rows), `road_locations.csv`, `summary.csv`, `settings.json`.
  Domains still missing a D1 or D2 go in `incomplete/` instead.
- `outlier_review/first_above_berm/figures/`: Save figure PNGs
- `outlier_review/first_above_berm/review_pdf/`: the review PDF

## Review PDF (to go through with a colleague)

    python 3_review_pdf.py --label "pass 1"
    python 3_review_pdf.py --summary-only     # just page 1, quick
    python 3_review_pdf.py --domains 3 7 12   # only these domain pages

Page 1 is a journal-style summary: crest heights along the island (reviewed and by the rule alone), how far the
review moved D1, how much was edited, the reasons given, a stats table and a caption. Then a table of the domains to
talk about, then one page per domain. Shade village or hot-spot stretches by setting `HOT_SPOTS` in
`1_site_config.py`.

## Files

| file | what |
|---|---|
| `1_site_config.py` | your island's settings: the only file to edit |
| `2_interactive_first_above_berm.py` | the editor: run this (Roya's, extended) |
| `run_first_above_berm.py` | the pick rule, two-row export, checks and the optional road (Roya's) |
| `3_review_pdf.py` | the review PDF |
| `example_data/` | 3 Hatteras domains to try it on |

## Notes

- A review remembers the exact elevation files it was made from (checksums). If you change an elevation file,
  the editor refuses to reopen the old review: start a new one by renaming the old `first_above_berm_review/`.
- To start the picks over but keep the old ones, copy `exclusions.json` and `review_progress.json` aside first.
- Datum labels say NAVD88 and MHW; set `MHW_M` for your site.
