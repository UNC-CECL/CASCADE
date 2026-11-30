# ==============================================================================
# Hatteras CASCADE Dune & Topography Extractor
# INPUT  : numpy array shape = (alongshore_rows, cross_shore_cols)
# OUTPUT : topography_dunes and dune, in decameters (dam)
# ==============================================================================

import os, copy
from pathlib import Path
import numpy as np
from execnet import multi
from matplotlib import pyplot as plt
from scipy import stats
import pickle

# from tools.plot_GIS_vs_casc_domains_with_dunes import berm_elev_mMHW


def remove_water_cols(domain_array, w_elev):
    n_cols = np.shape(domain_array)[1]
    c_list = []
    for c in range(n_cols):
        if not np.all(domain_array[:, c] == w_elev):
            c_list.append(c)
    min_c = min(c_list)
    max_c = max(c_list)
    domain = domain_array[:, min_c:max_c + 1]

    return domain

def remove_water_rows(domain_array, w_elev):
    n_rows = np.shape(domain_array)[0]
    r_list = []
    for r in range(n_rows):
        if not np.all(domain_array[r, :] == w_elev):
            r_list.append(r)
    min_r = min(r_list)
    max_r = max(r_list)
    domain = domain_array[min_r:max_r + 1, :]

    return domain


def process_domain_file(
        in_path: Path,
        topo_out_dir: Path,
        dune_out_dir: Path,
        MHW_M=0.421,
        BERM_ELEV_NAVD_M=1.95,
        BEACH_START_THR_M=0.75,
        DUNE_WINDOW_PX=15,
        SENTINEL_WATER_M=-3.0,
        TOPO_ROWS=200,
        ALONG_COLS=50,
        OCEAN_LOC="bottom",
        use_const_interior=False,
        year=2020,
        dune_loc_dict = {},
        interior_loc_dict = {},
        set_dune_row_start=False,
        dune_row_start=5,
        dune_rows=1,
        dunes_method="auto",
        manual_dunes_ind = [],     # array of dune indices to change, needs to be same size as dune rows
        manual_dunes_values = [],  # corresponding values for the dunes, must be same length as manual_dunes_ind
        manual_dunes_shift = [],   # OR corresponding shift to apply to selected dunes. must also be same length as ind
        ):
    """Process a single domain elevation array and write topography and dune outputs."""
    arr = np.load(in_path).astype(float, copy=False)
    if arr.ndim != 2:
        print(f"[skip] {in_path.name}: expected 2D array, got {arr.ndim}D")
        return

    # flip domains so that the ocean is on the right since that is how the code was written and I dont have time to
    # change it right now
    if OCEAN_LOC == "left":
        arr = np.flip(arr)
    elif OCEAN_LOC == "bottom":
        arr = np.rot90(arr)
    elif OCEAN_LOC == "top":
        arr = np.flip(arr)  # now it is the same orientation as "bottom"
        arr = np.rot90(arr)

    # Subtract MHW and clamp <-1 m to -3.0 m (MHW-relative) before any slicing
    # note: lexi edited this since we are keeping the marsh cells which are between 0 and -3 m MHW
    arr = arr - MHW_M
    arr[arr < -3.0] = SENTINEL_WATER_M
    # remove columns that are all water (need to keep rows so that alongshore length is always 50)
    arr = remove_water_cols(arr, -3)

    n_along, n_cross = arr.shape
    TOPO_ROWS = n_cross

    # Messages
    if n_along < ALONG_COLS:
        print(
            f"[warn] {in_path.name}: alongshore={n_along} < {ALONG_COLS}; "
            f"trailing output cols remain sentinel."
            )
    elif n_along > ALONG_COLS:
        print(
            f"[warn] {in_path.name}: alongshore={n_along} > {ALONG_COLS}; "
            f"only first {ALONG_COLS} profiles used."
            )

    # Allocate fixed-size outputs
    topo_m = np.full((TOPO_ROWS, ALONG_COLS), fill_value=SENTINEL_WATER_M, dtype=float)
    dune_m = np.full((ALONG_COLS,), fill_value=SENTINEL_WATER_M, dtype=float)

    # dunes are oriented as two cols with first col (left) closest to the ocean and last col (right) closest to land
    dune_loc_array = np.ones([n_along, dune_rows], dtype=int) * np.nan  # lexi added to track chosen dune rows
    dune_elev_array = np.ones([n_along, dune_rows]) * np.nan
    start_interior_array = np.ones([1, n_along]) * np.nan

    # Process up to ALONG_COLS alongshore profiles
    n_cols_to_fill = min(ALONG_COLS, n_along)
    for i in range(n_cols_to_fill):
        # Profile as stored (land ... ocean-right)
        prof_lr = arr[i, :]  # this is now one column with marsh/back-barrier on top, ocean on bottom
        # Ensure index 0 == ocean
        prof = np.flip(prof_lr)  # ocean is now on top

        # 1) First index where z > 0.5 m (MHW-relative) OR z > specified beach elevation
        idx = np.where(prof > BEACH_START_THR_M)[0]
        if idx.size == 0 and set_dune_row_start is False:
            # there are no cells above the beach threshold
            dune_loc_array[i,:] = np.nan  # just make the dune cell nan
        else:
            # either use the beach width or set dune row to locate dunes
            if set_dune_row_start:
                # set the search window based on the input dune row
                start_beach = dune_row_start
            else:
                start_beach = int(idx[0])

            # 2) n-pixel window landward of that point OR specified dune window size
            end_beach = min(start_beach + DUNE_WINDOW_PX, prof.size)
            if end_beach <= start_beach:
                continue

            # 3) Dune elevation = max in the window
            window = prof[start_beach:end_beach]
            if window.size == 0:
                continue

            # 4) determine the dune location(s)
            # if we only have 1 dune row OR we are using mode with only 1 dune row, find the max in the window
            if dune_rows==1 or (dunes_method == "mode-1" and use_const_interior):
                dune_elev = float(np.max(window))
                dune_elev_array[i] = dune_elev

                # Dune location = first index in ENTIRE profile equal to dune_elev
                matches = np.where(prof == dune_elev)[0]
                if matches.size == 0:
                    continue

                dune_loc = int(matches[0])
                dune_loc_array[i] = dune_loc

            # if we have multiple rows,
            elif dunes_method == "auto" or dunes_method == "mode-2" or not use_const_interior:
                dune_elev = float(np.max(window))
                dune_elev_array[i,-1] = dune_elev  # this is the cell closest to the land

                matches = np.where(prof == dune_elev)[0]
                if matches.size == 0:
                    continue

                dune_loc = int(matches[0])
                dune_loc_array[i,-1] = dune_loc
                # get the other indices and their elevations
                for n in range(2, dune_rows+1):
                    col = dune_rows-n
                    dune_loc -= 1  # previous row
                    dune_loc_array[i,col] = dune_loc
                    dune_elev = prof[dune_loc]
                    dune_elev_array[i,col] = dune_elev
            elif dunes_method == "berm":
                # after locating the first cell above the berm, decide the other dune cell
                # if the cell behind it is higher, use that as the second cell
                dune_elev = float(np.max(window))
                matches = np.where(prof == dune_elev)[0]  # index of first cell above berm
                if matches.size == 0:
                    continue
                dune_loc = int(matches[0])
                # if the cell behind the first is higher, use that as the second dune cell
                if prof[dune_loc+1] > prof[dune_loc]:
                    dune_loc_array[i, 0] = dune_loc
                    dune_elev_array[i, 0] = dune_elev  # the cell closest to the water will be the one right above the berm
                    for n in range(1, dune_rows):  # the remaining dune cells will be chosen as the indices AFTER
                        col = n
                        dune_loc += 1  # next row
                        dune_loc_array[i, col] = dune_loc
                        dune_elev = prof[dune_loc]
                        dune_elev_array[i, col] = dune_elev
                # otherwise, use the cell in front of it
                else:
                    dune_loc_array[i, -1] = dune_loc
                    dune_elev_array[i, -1] = dune_elev  # the cell farthest from the water will be the one right above the berm
                    # get the other indices and their elevations
                    for n in range(2, dune_rows+1):
                        col = dune_rows-n
                        dune_loc -= 1  # previous row
                        dune_loc_array[i,col] = dune_loc
                        dune_elev = prof[dune_loc]
                        dune_elev_array[i,col] = dune_elev

            # if we are applying manual edits to non-constant interior cells, update them now so the interior cells are
            # chosen correctly
            if i in manual_dunes_ind and not use_const_interior:
                # option 1, replace with set indices/values
                if len(manual_dunes_values) > 0:
                    dune_loc_array[i] = manual_dunes_values
                # option 2, shift based on already selected indices/values
                elif len(manual_dunes_shift) > 0:
                    dune_loc_array[i] += manual_dunes_shift[np.where(i==manual_dunes_ind)[0][0]]
                    dune_elev_array[i] = prof[dune_loc_array[i].astype(int)]

            # 5) Dune height above berm, min 0.1 m
            dune_m = dune_elev_array - (BERM_ELEV_NAVD_M - MHW_M)  # meters above the berm
            dune_m[dune_m < 0] = 0.1

            # 6) Island interior starts immediately landward of the dune
            start_island = int(np.max(dune_loc_array[i]) + 1)  # if there is more than one dune row, use the max from this column
            # start_interior_array.append(start_island)  # note this is filled left to right with ocean on top
            start_interior_array[0,i] = start_island
            use_elev = (
                prof[start_island:-1]
                if start_island < (prof.size - 1)
                else np.array([], dtype=float)
            )


            # 7) Write interior into rows (top-down); truncate/pad to TOPO_ROWS
            # if "use_constant_interior" is set to True, the topo_m array gets over-ridden below
            if use_elev.size > 0:
                rows_to_copy = min(TOPO_ROWS, use_elev.size)
                topo_m[0:rows_to_copy, i] = use_elev[:rows_to_copy]
                # remaining rows stay as sentinel

    # if using mode for dune methods, we need to assign all dune cells first, then choose the rows
    # (we override the current dune array)
    if (dunes_method == "mode-1" or dunes_method == "mode-2") and use_const_interior:
        # find the rows with the most dune cells
        dune_loc_array_nonan = dune_loc_array[~np.isnan(dune_loc_array)]
        unique_values, counts = np.unique(dune_loc_array_nonan, return_counts=True)
        dune_row_assignment = []
        for d in range(dune_rows):
            if len(unique_values) > 0:
                max_count_index = np.argmax(counts)  # index of the most values
                max_value = unique_values[max_count_index]  # corresponding row number
                dune_row_assignment.append(int(max_value))
                # drop those values from the arrays and repeat
                counts = np.delete(counts, max_count_index)
                unique_values = np.delete(unique_values, max_count_index)
            else:  # default to the previous row if we run out of rows
                max_value -= 1
                dune_row_assignment.append(int(max_value))
        # update dune_loc_array
        dune_row_assignment = np.sort(dune_row_assignment)  # make sure the rows are ordered correctly
        # (smallest value should be first since that is the row closest to the ocean)
        dune_loc_array = np.ones([n_along, dune_rows]) * dune_row_assignment
        # re-set the dune domain
        arr_ocean_top = np.rot90(arr)  # arr is in m MHW
        dunes = arr_ocean_top[dune_row_assignment, :]  # m MHW
        dune_m = dunes - (BERM_ELEV_NAVD_M - MHW_M)  # meters above the berm
        dune_m[dune_m < 0] = 0.1
        dune_m = np.transpose(dune_m)

    # if providing manual edits to the dunes, we want to apply them after all the other options in case we are just
    # changing a few cells, but if we are not using a constant interior, we need to apply these edits earlier
    if len(manual_dunes_ind) > 0 and use_const_interior:
        # option 1, replace with set indices/values
        if len(manual_dunes_values) > 0:
            dune_loc_array[manual_dunes_ind] = manual_dunes_values
        # option 2, shift based on already selected indices/values
        elif len(manual_dunes_shift) > 0:
            dune_loc_array[manual_dunes_ind] += manual_dunes_shift
            # re-set the dune domain
            arr_ocean_top = np.rot90(arr)  # arr is in m MHW
            for d in range(dune_rows):
                index = (dune_loc_array[:,d]).astype(int)
                dune_elev_array[:,d] = arr_ocean_top[index, np.arange(0,len(index))]  # m MHW
            dune_m = dune_elev_array - (BERM_ELEV_NAVD_M - MHW_M)  # meters above the berm
            dune_m[dune_m < 0] = 0.1
            # dune_m = np.transpose(dune_m)


    # is use_constant_interior is True, we start the interior domain at the same row across the alongshore rather than varying by dune location
    # this helps keep the back-barrier aligned properly
    if use_const_interior:
        arr_ocean_top = np.rot90(arr)
        max_dune_loc = np.nanmax(dune_loc_array)
        start_island = int(max_dune_loc + 1)
        topo_m = arr_ocean_top[start_island:, :]
        start_interior_array = np.ones([1,n_along])*start_island

    # remove rows that are all water cells
    topo_m = remove_water_rows(topo_m, -3)

    # convert to decameters (dune already in height above berm)
    topo_dm = topo_m * 0.1
    dune_dm = dune_m * 0.1

    # Save
    stem = in_path.stem  # e.g., "domain_7"
    dune_loc_dict[stem] = dune_loc_array
    interior_loc_dict[stem] = start_interior_array
    topo_out = Path(topo_out_dir) / f"{stem}_interior_{year}.npy"
    dune_out = Path(dune_out_dir) / f"{stem}_dunes_{year}.npy"
    np.save(topo_out, topo_dm)
    np.save(dune_out, dune_dm)
    print(
        f"[ok] wrote {topo_out.name} (shape {topo_dm.shape}), "
        f"{dune_out.name} (len {dune_dm.size})"
        )

    return topo_m, dune_m, dune_loc_dict, interior_loc_dict


############################################################################################
# main script
############################################################################################
plt.rcParams["font.size"] = 14

# --- PATHS --------------------------------------------------------------
version = "2dunerows_v6"  # save version to append to folder name
year = 2014
# lexi update 11/16/2026: copied and renamed the 2004_domainscopy_GIS_shrubs_npys folder
# for consistency with other years
LOAD_PATH = r"C:\Users\agfig\model\final_domains\{0}_final_GIS_npys".format(year)
TOPO_SAVE_PATH = r"C:\Users\agfig\model\final_domains\cascade_domains\domains_{0}_{1}".format(year, version)
DUNE_SAVE_PATH = r"C:\Users\agfig\model\final_domains\cascade_domains\dunes_{0}_{1}".format(year, version)
dict_save_path = r"C:\Users\agfig\model\final_domains\cascade_domains"

os.makedirs(TOPO_SAVE_PATH, exist_ok=True)
os.makedirs(DUNE_SAVE_PATH, exist_ok=True)

# --- CONSTANTS ----------------------------------------------------
MHW_M = 0.421              # meters (NAVD88)
BERM_ELEV_NAVD_M = 2.0     # meters (NAVD88)
SENTINEL_WATER_M = -3.0    # meters (MHW-relative)
TOPO_ROWS = 200            # number of inland rows to write
ALONG_COLS = 50            # number of alongshore profiles
OCEAN_LOC = "bottom"       # "top", "bottom", "left", or "right"
set_dune_row_start = False
dune_row_start = 0

# updates for choosing 2 dune rows
# options for method
# "auto" - (v1) after choosing the main dune cell, just select the rows immediately preceding it for the remained rows
# "mode-1" - (v3) uses the row indices that contain the highest number of dune cells (do not use if use_constant_interior is False)
    # only based on the single highest cells in window (equivalent to setting dune rows to 1, then finding the rows with the most dunes)
# "mode-2" - (v2) finding the most common rows based on all dune rows (do not use if use_constant_interior is False)
n_dunes_rows = 2

# -------------------------------------------------
# dictionaries for dune locations and interior locations
# dictionary will contain domain as key, dune or interior cells as values
dune_dict = {}
interior_dict = {}

# load the data and make the directories for saving
load_dir = Path(LOAD_PATH)
topo_dir = Path(TOPO_SAVE_PATH)
dune_dir = Path(DUNE_SAVE_PATH)
topo_dir.mkdir(parents=True, exist_ok=True)
dune_dir.mkdir(parents=True, exist_ok=True)

# Process domain elevation arrays: domain_#.npy
names = sorted(
    [
        n for n in os.listdir(load_dir)
        if n.endswith(".npy") and n.startswith("domain_")
        ]
    )
print(f"[info] Found {len(names)} domain file(s) in {load_dir}")

# names = ["domain_4.npy", "domain_6.npy", "domain_12.npy", "domain_14.npy", "domain_17.npy", "domain_20.npy", "domain_22.npy", "domain_23.npy", "domain_24.npy", "domain_25.npy"]  # 2004, v4
# names = ["domain_3.npy", "domain_6.npy", "domain_8.npy", "domain_12.npy", "domain_13.npy", "domain_14.npy", "domain_18.npy", "domain_20.npy", "domain_21.npy", "domain_22.npy", "domain_23.npy", "domain_24.npy"]  # 2014, v4
# names = ["domain_20.npy",]  # 2014 v5
# names = ["domain_3.npy", "domain_14.npy", "domain_18.npy", "domain_20.npy", "domain_21.npy", "domain_22.npy", "domain_23.npy", "domain_24.npy", "domain_25.npy"]  # 2020, v4


# --------------------------- METHODS FOR BREAKING UP THE DUNES AND INTERIOR ------------------------------
# you can define different methods for different domains below
# original: use a beach elevation to define where to start looking for dunes
# BEACH_START_THR_M = 0.5    # meters (MHW-relative), strict '>' comparison
# new options:
# use_const_interior (True/False): define a row to start the interior rather than varying by dune location (selects the row after the most landward dune cell)
# set_dune_row_start (True/False): instead of using beach elevation to look for dunes, specify a row in the domain (AFTER WATER CELLS HAVE BEEN REMOVED)
# dune_row_start: domain row to use to start searching for dunes AFTER WATER CELLS HAVE BEEN REMOVED
for name in names:

    # ----- 2020 ---------------------------------------------------------------------------------------------
    if year == 2020:
        BEACH_START_THR_M = 0.5
        if "_23" in name or "_24" in name or "_25" in name:  # v5, original method, dune window 5
            use_const_interior = False  # select a start row for the interior (most landward dune cell + 1)
            DUNE_WINDOW_PX = 5
            set_dune_row_start = False
            dune_row_start = 0
        elif "_20" in name or "_21" in name: # v7, dune window 5, constant interior TRUE (2020)
            use_const_interior = True  # select a start row for the interior (most landward dune cell + 1)
            DUNE_WINDOW_PX = 4
            # DUNE_WINDOW_PX = 5
            set_dune_row_start = False
            dune_row_start = 0
        elif "_11" in name :
            use_const_interior = True  # select a start row for the interior (most landward dune cell + 1)
            DUNE_WINDOW_PX = 3
            set_dune_row_start = False
            dune_row_start = 0
        elif "_14" in name:
            use_const_interior = True  # select a start row for the interior (most landward dune cell + 1)
            DUNE_WINDOW_PX = 2
            set_dune_row_start = True
            dune_row_start = 16
        elif "_3" in name:
            use_const_interior = True  # select a start row for the interior (most landward dune cell + 1)
            DUNE_WINDOW_PX = 3
            set_dune_row_start = True
            dune_row_start = 35
        elif "_19" in name:
            use_const_interior = True  # select a start row for the interior (most landward dune cell + 1)
            DUNE_WINDOW_PX = 3
            set_dune_row_start = True
            dune_row_start = 17
        elif "_22" in name:
            use_const_interior = False
            DUNE_WINDOW_PX = 10
            set_dune_row_start = False
            dune_row_start = 0
        else:  # v7, dune window 10, constant interior TRUE
            use_const_interior = True  # select a start row for the interior (most landward dune cell + 1)
            DUNE_WINDOW_PX = 10
            set_dune_row_start = False
            dune_row_start = 0
        if "_3" in name:
            multi_dunes_method = "mode-2"
            manual_dunes_ind = np.arange(0,13,1)
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
            manual_dunes_shift[0:11, :] = 2
        elif "_14" in name:
            multi_dunes_method = "mode-2"
            manual_dunes_ind = np.arange(0,15,1)
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        elif "_18" in name:
            multi_dunes_method = "auto"
            manual_dunes_ind = np.concatenate([np.arange(0,8,1), np.array([37, 38, 44, 46])])
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        elif "_20" in name:
            use_const_interior = False
            multi_dunes_method = "auto"
            manual_dunes_ind = np.concatenate([np.arange(0,5,1), np.arange(13,31,1), np.array([6, 7, 33])])
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        elif "_21" in name:
            multi_dunes_method = "auto"
            manual_dunes_ind = np.arange(0,40,1)
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
            manual_dunes_shift[0:2, :] = 0
        elif "_22" in name:
            multi_dunes_method = "auto"
            manual_dunes_ind = np.array([0, 15, 31, 32, 33, 45, 46, 47, 48, 49])
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        elif "_23" in name:
            multi_dunes_method = "auto"
            manual_dunes_ind = np.concatenate([np.arange(0,24), np.array([35, 36, 45, 47, 48, 49])])
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
            manual_dunes_shift[7:11, :] = 2
            manual_dunes_shift[14] = 2
            manual_dunes_shift[-4] = -1  # col 45
            manual_dunes_shift[-3:-1, :] = -1  # cols 47, 48
        elif "_24" in name:
            multi_dunes_method = "auto"
            manual_dunes_ind = np.arange(0,50, 1)
            manual_dunes_shift = np.zeros([len(manual_dunes_ind), n_dunes_rows])  # lots of shifting needed and will be easier if the indices line up with the cols
            manual_dunes_shift[0:3, :] = 1
            manual_dunes_shift[4] = -1
            manual_dunes_shift[5:7, :] = 1
            manual_dunes_shift[8] = 1
            manual_dunes_shift[10:14, :] = -1
            manual_dunes_shift[16:34, :] = 1
            manual_dunes_shift[37] = 1
            manual_dunes_shift[42] = 1
            manual_dunes_shift[44:48, :] = 1
        elif "_25" in name:
            multi_dunes_method = "auto"
            manual_dunes_ind = np.arange(0,50, 1)
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])  # lots of shifting needed and will be easier if the indices line up with the cols
            manual_dunes_shift[0] = -1
            manual_dunes_shift[2] = 0
            manual_dunes_shift[4:6, :] = -1
            manual_dunes_shift[6:8, :] = -2
            manual_dunes_shift[9] = -2
            manual_dunes_shift[11] = -2
            manual_dunes_shift[23:25, :] = 0
            manual_dunes_shift[26:28, :] = 0
            manual_dunes_shift[29] = 0
            manual_dunes_shift[36] = 0
            manual_dunes_shift[39] = 0
            manual_dunes_shift[46] = 0
            manual_dunes_shift[47] = -2
        else:
            manual_dunes_ind = []
            manual_dunes_shift = []

    # ----- 2014 ---------------------------------------------------------------------------------------------
    elif year == 2014:
        # try a run where we only use berm elevation to choose the dune cells
        BEACH_START_THR_M = 0.5
        if "_23" in name or "_24" in name or "_25" in name:  # v5, original method, dune window 5
            BEACH_START_THR_M = 0.5
            use_const_interior = False  # select a start row for the interior (most landward dune cell + 1)
            DUNE_WINDOW_PX = 5
            set_dune_row_start = False
            dune_row_start = 0
        elif "_22" in name:
            BEACH_START_THR_M = 0.5
            use_const_interior = False
            DUNE_WINDOW_PX = 9
            set_dune_row_start = True
            dune_row_start = 18
        else:  # use the berm elevation and a search window of 1 cell to choose the dune cell
            BEACH_START_THR_M = BERM_ELEV_NAVD_M - MHW_M  # has to be m MHW relative
            use_const_interior = True  # select a start row for the interior (most landward dune cell + 1)
            DUNE_WINDOW_PX = 1
            set_dune_row_start = False
            dune_row_start = 0
        # manual edits
        # shifts are in reference to the row index values, so shifting "up" a row based on the figure
        # corresponds to a lower row value (negative shift)
        manual_dunes_ind = []
        manual_dunes_shift = []
        # multi_dunes_method = "auto"  # v5
        multi_dunes_method = "berm"  # v6
        # if "_3" in name:
        #     # multi_dunes_method = "mode-2"
        #     # manual_dunes_ind = np.arange(35,50,1)
        #     # manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows]) * -1  # shift all up 1
        #     multi_dunes_method = "auto"
        #     manual_dunes_ind = np.arange(46,50,1)
        #     manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])  * -2  # shift all up 1
        # elif "_6" in name:
        #     multi_dunes_method = "mode-2"
        #     manual_dunes_ind = np.arange(16,50,1)
        #     manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        # elif "_8" in name:
        #     multi_dunes_method = "mode-2"
        #     manual_dunes_ind = np.arange(0,14,1)
        #     manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        # elif "_12" in name:
        #     multi_dunes_method = "auto"
        #     manual_dunes_ind = np.arange(36,39,1)
        #     manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        # elif "_13" in name:
        #     multi_dunes_method = "mode-2"
        #     manual_dunes_ind = np.arange(0, 17, 1)
        #     manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        # elif "_14" in name:
        #     multi_dunes_method = "mode-1"
        #     manual_dunes_ind = np.concatenate([np.arange(0,15,1), np.arange(45,50,1)])
        #     manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        #     manual_dunes_shift[15:] = -1
        # elif "_18" in name:
        #     multi_dunes_method = "mode-1"
        #     manual_dunes_ind = np.arange(24,50,1)
        #     manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        # elif "_20" in name:
        #     use_const_interior=False  # comment or set to True for v5
        #     multi_dunes_method = "auto"
        #     manual_dunes_ind = np.concatenate([np.arange(0, 17, 1), np.arange(19, 34, 1), np.arange(34, 40, 1)])
        #     manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        # elif "_21" in name:
        #     # use_const_interior=False  # comment or set to True for v5
        #     multi_dunes_method = "auto"
        #     manual_dunes_ind = np.array([0,29,37, 38, 40, 41, 42,49])
        #     manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        # elif "_22" in name:
        #     multi_dunes_method = "auto"
        #     manual_dunes_ind = np.array([0,31,32])
        #     manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        # elif "_23" in name:
        #     multi_dunes_method = "auto"
        #     manual_dunes_ind = np.arange(0,50,1)
        #     manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        #     manual_dunes_shift[3:5, :] = 0
        #     manual_dunes_shift[10:13, :] = 2
        #     manual_dunes_shift[21:23, :] = 2
        #     manual_dunes_shift[30:37, :] = 2
        #     manual_dunes_shift[43:47, :] = 2
        # elif "_24" in name:
        #     multi_dunes_method = "auto"
        #     manual_dunes_ind = np.array([8, 9, 10, 11, 19, 20, 21, 22, 25, 26, 35])
        #     manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        # else:
        #     manual_dunes_ind = []
        #     manual_dunes_shift = []


    # ----- 2004 ---------------------------------------------------------------------------------------------
    elif year == 2004:
        if "_3" in name:
            BEACH_START_THR_M = 0.5
            use_const_interior = True  # select a start row for the interior (most landward dune cell + 1)
            DUNE_WINDOW_PX = 3
            set_dune_row_start = True
            dune_row_start = 9
        elif "_4" in name:
            use_const_interior = True
            DUNE_WINDOW_PX = 5
            BEACH_START_THR_M = 0.5
            set_dune_row_start = False
            dune_row_start = 0
        elif "_10" in name or "_11" in name:
            use_const_interior = True
            DUNE_WINDOW_PX = 2
            BEACH_START_THR_M = 0.5
            set_dune_row_start = True
            dune_row_start = 5
        elif "_12" in name:
            use_const_interior = True
            DUNE_WINDOW_PX = 10
            BEACH_START_THR_M = 0.5
            set_dune_row_start = False
            dune_row_start = 0
        elif "_14" in name:  # decided not to use for simplicity
            use_const_interior = True
            DUNE_WINDOW_PX = 3
            BEACH_START_THR_M = 0.5
            set_dune_row_start = True
            dune_row_start = 6
        elif "_18" in name:
            BEACH_START_THR_M = 0.5
            use_const_interior = True
            DUNE_WINDOW_PX = 2
            set_dune_row_start = True
            dune_row_start = 9
        elif "_19" in name:
            BEACH_START_THR_M = 0.5
            use_const_interior = True
            DUNE_WINDOW_PX = 2
            set_dune_row_start = True
            dune_row_start = 7
        elif "_20" in name:
            BEACH_START_THR_M = 0.5
            use_const_interior = True
            DUNE_WINDOW_PX = 3
            set_dune_row_start = True
            dune_row_start = 9
        elif "_21" in name:
            BEACH_START_THR_M = 0.5
            use_const_interior = True
            DUNE_WINDOW_PX = 4
            set_dune_row_start = True
            dune_row_start = 8
        elif "_22" in name:  # v2
            use_const_interior = False
            # DUNE_WINDOW_PX = 3
            DUNE_WINDOW_PX = 5
            BEACH_START_THR_M = 1.24
            set_dune_row_start = False
            dune_row_start = 0
        elif "_23" in name:
            use_const_interior = False
            DUNE_WINDOW_PX = 2
            BEACH_START_THR_M = 1.6
            set_dune_row_start = False
            dune_row_start = 0
        elif "_24" in name:
            use_const_interior = False
            DUNE_WINDOW_PX = 2  # v2 used 2, v3 used 5
            BEACH_START_THR_M = 1.5  # v2 used 1.3, v3 used 1.0
            set_dune_row_start = False
            dune_row_start = 0
        elif "_25" in name:
            use_const_interior = False
            DUNE_WINDOW_PX = 3
            BEACH_START_THR_M = 1.1
            set_dune_row_start = False
            dune_row_start = 0
        else:  # v2
            use_const_interior = True
            DUNE_WINDOW_PX = 3
            BEACH_START_THR_M = 0.5
            set_dune_row_start = False
            dune_row_start = 0
        # manual edits and method for selecting second row
        # shifts are in reference to the row index values, so shifting "up" a row based on the figure
        # corresponds to a lower row value (negative shift)
        if "_4" in name:
            multi_dunes_method = "auto"
            manual_dunes_ind = np.array([ 0, 1, 3, 14, 16,17, 19,20,21])
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])  # we want to shift by 1, so this works
        elif "_6" in name:
            multi_dunes_method = "mode-2"
            manual_dunes_ind = np.arange(21,50,1)
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])  # we want to shift by 1, so this works
        elif "_12" in name:
            multi_dunes_method = "auto"
            manual_dunes_ind = np.array([8,9,10,19,27])
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])  # we want to shift by 1, so this works
        elif "_14" in name:
            multi_dunes_method = "auto"
            manual_dunes_ind = np.array([3,5,6,18,19,20,21,22,30,31])
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        elif "_17" in name:
            # multi_dunes_method = "mode-2"
            # manual_dunes_ind = np.arange(25,50,1)
            # manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])  # we want to shift by 1, so this works
            multi_dunes_method = "auto"
            manual_dunes_ind = np.arange(0,50, 1)
            manual_dunes_shift = np.zeros([len(manual_dunes_ind), n_dunes_rows])
            # shift cells 10-18, 35-39 down 1
            manual_dunes_shift[10:19, :] = 1
            # manual_dunes_shift[35:40, :] = 1
            # shift cells 40,42,43,44 up 1
            manual_dunes_shift[40] = -2
            manual_dunes_shift[42:45, :] = -1
        elif "_20" in name:
            multi_dunes_method = "mode-2"
            manual_dunes_ind = np.arange(40,50,1)
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
        elif "_22" in name:
            multi_dunes_method = "mode-2"
            manual_dunes_ind = np.array([0, 5, 12, 13, 18, 46])
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
            manual_dunes_shift[2:4, :] = 2
        elif "_23" in name:
            multi_dunes_method = "mode-2"
            manual_dunes_ind = np.array([20, 24, 30])
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
            manual_dunes_shift[1:,:] = -1  # shift up when looking at figure (decrease row)
        elif "_24" in name:
            multi_dunes_method = "mode-2"
            manual_dunes_ind = np.array([7, 8, 9, 13, 15, 36, 48])
            # shift down 1 (positive): 7, 13, 15, 38
            # shift up 1 (negative): 36
            # shift up 2 (negative): 8
            # shift up 3 (negative): 9
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
            manual_dunes_shift[1,:] = -2
            manual_dunes_shift[2,:] = -3
            manual_dunes_shift[5,:] = -1
        elif "_25" in name:
            multi_dunes_method = "mode-2"
            manual_dunes_ind = np.array([0, 1, 17, 35, 37, 44, 45])
            manual_dunes_shift = np.ones([len(manual_dunes_ind), n_dunes_rows])
            manual_dunes_shift[0] = 2
        else:
            manual_dunes_ind = []
            manual_dunes_shift = []
            # v2
            if "_5" in name or "_7" in name or "_13" in name or "_19" in name:
                multi_dunes_method = "mode-2"
            # v3
            elif "_9" in name:
                multi_dunes_method = "mode-1"
            # v1 - domains 3, 8, 10, 11, 12?, 14?, 15, 18?, 21
            else:
                multi_dunes_method = "auto"



    # create the domains
    topo_domain, dune_domain, dune_dict, interior_dict = process_domain_file(
        load_dir / name,
        topo_dir,
        dune_dir,
        MHW_M=MHW_M,
        BERM_ELEV_NAVD_M=BERM_ELEV_NAVD_M,
        BEACH_START_THR_M=BEACH_START_THR_M,
        DUNE_WINDOW_PX=DUNE_WINDOW_PX,
        SENTINEL_WATER_M=SENTINEL_WATER_M,
        TOPO_ROWS=TOPO_ROWS,
        ALONG_COLS=ALONG_COLS,
        OCEAN_LOC=OCEAN_LOC,
        use_const_interior=use_const_interior,
        year=year,
        dune_loc_dict=dune_dict,
        interior_loc_dict=interior_dict,
        set_dune_row_start=set_dune_row_start,
        dune_row_start=dune_row_start,
        dune_rows=n_dunes_rows,
        dunes_method=multi_dunes_method,
        manual_dunes_ind=manual_dunes_ind,
        manual_dunes_shift=manual_dunes_shift
        )

# save the dictionaries with dune and interior locations
dunes = os.path.join(dict_save_path, "dunes_loc_{0}_{1}.pkl".format(year, version))
with open(dunes, 'wb') as file:  # "wb" for write, binary mode
    pickle.dump(dune_dict, file)
    print('dunes dictionary saved successfully to file: {}'.format(dunes))
interior = os.path.join(dict_save_path, "interior_loc_{0}_{1}.pkl".format(year, version))
with open(interior, 'wb') as file:  # "wb" for write, binary mode
    pickle.dump(interior_dict, file)
    print('interior dictionary saved successfully to file: {}'.format(interior))