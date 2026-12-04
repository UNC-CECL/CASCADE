"""
Step 1 of 4 (order in README.md): your island's settings, the only file to edit.

Every other script reads these values. Change them here, not in the scripts. The defaults point at the small
example in example_data/ (3 domains cut from Hatteras Island, 1996 lidar), so the editor runs straight away.

For your island:
  1. Put one elevation array per domain in ELEVATION_DIR as Elevation_domain_<N>.npy, N = 1..N_DOMAINS
     (see README.md, "Your data", for the array layout).
  2. Set N_DOMAINS, DATA_YEAR, MHW_M and BERM_ELEV_NAVD_M below.
  3. Optional: a road (ROAD_FILE) and aerial photos (AERIAL_DIR). Leave the paths as they are if you have none;
     the editor then draws no road / no aerial panel.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-02
"""
from pathlib import Path

HERE = Path(__file__).resolve().parent

# --- where things are -----------------------------------------------------------------------------------------
SITE = "Example island"                          # shown in the review PDF title
DATA_YEAR = 1996                                 # the lidar / start year, shown in every title and file name
DATA_DIR = HERE / "example_data"                 # your island's folder; everything below sits inside it
ELEVATION_DIR = DATA_DIR / "elevation"           # Elevation_domain_<N>.npy, one per domain
ROAD_FILE = DATA_DIR / "road" / "road_masks.npz"  # optional: keys domain_<N>, boolean, same shape as the elevation
AERIAL_DIR = DATA_DIR / "aerial"                 # optional: aerial_domain_<N>.png on the same cells as the elevation
# The review (your picks, notes, exports, figures, the PDF) goes in ELEVATION_DIR.parent / first_above_berm_review

# --- the domains ----------------------------------------------------------------------------------------------
N_DOMAINS = 3            # domains numbered 1..N_DOMAINS
CROSS_SHORE_CELLS = 200  # rows of each array, ocean first (row 0)
ALONG_COLS = 50          # columns of each array: the profiles, alongshore
CELL_SIZE_M = 10         # m per cell (both directions)

# --- the pick ---------------------------------------------------------------------------------------------------
MHW_M = 0.36             # mean high water, m NAVD88
BERM_ELEV_NAVD_M = 1.7   # berm, m NAVD88: D1 is the first cell strictly above this on each profile
WATER_M = -3.0           # m above MHW; anything lower is treated as water (keep as is)

# --- looks --------------------------------------------------------------------------------------------------------
TITLE_COLOR = "#2166ac"  # figure titles (dark blue)
HOT_SPOTS = {}           # optional: {"Village": (first domain, last domain)}, shaded on the review PDF summary
BROWSER_PORT = 8988      # for --browser; give a second island another port to run both at once
