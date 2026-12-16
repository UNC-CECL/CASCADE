"""
Hatteras CASCADE Dune Offset Pipeline
====================================

This script:
1. Reads a single raw dune–baseline intersection CSV (1984).
2. Calculates the relative dune offset per domain (meters, baseline = minimum).
3. Pads the result for CASCADE with 15 buffer domains on each side,
   using a smooth linear transition between the last and first real domains
   (i.e., the buffer domains "bridge" the edge-domain values for wrap-around
   alongshore sediment transport).

Inputs:
    - One raw CSV exported from ArcGIS, with at least:
        'domain_id' : integer domain ID
        'ORIG_LEN'  : distance from baseline to dune (m)
        'LineID'    : transect ID within each domain

Outputs (in OUTPUT_DIR):
    - <OUTPUT_BASENAME>_CASCADE_Input_unpadded.csv
        Domain_ID + relative offsets (m)
    - <OUTPUT_BASENAME>_CASCADE_Input.csv
        Offset column only (no Domain_ID), unpadded
    - <OUTPUT_BASENAME>_PADDED_<TARGET_LENGTH>.csv
        Offset column only, padded with smooth edge-domain bridges

Author: Hannah A. Henry (smooth wrap-around buffer version)
Edited by: Lexi (Van Blunk) Fiegelist 9/21/2026
"""
import math
import os
import pandas as pd
import numpy as np

# =============================================================================
# 1. FUNCTIONS
# =============================================================================

def calculate_relative_offset(file_path, year, col_map, grids, transect_points):
    """
    Perform the absolute-to-relative offset calculation for a single year.

    Steps:
        1. Load raw CSV.
        2. Extract domain, distance, transect columns.
        3. For each domain in `grids`:
           - Identify all transects present.
           - For each transect, keep the first record.
           - Compute mean distance across transects.
        4. Compute relative offsets by subtracting the minimum mean distance.
        5. Return DataFrame with ['Domain_ID', '<year>'].
    """
    print(f"\n--- Processing {year} ---")
    print(f"Input file: {file_path}")

    try:
        raw_df = pd.read_csv(file_path)
    except FileNotFoundError:
        print(f"ERROR: File not found: {file_path}")
        return None

    # Check columns
    for key, col in col_map.items():
        if col not in raw_df.columns:
            print(f"ERROR: Expected column '{col}' for '{key}' not found in {file_path}.")
            return None

    # Standardize columns for internal use
    data_df = pd.DataFrame({
        "B3D_Grid": raw_df[col_map["Domain_ID"]],
        "Distance": raw_df[col_map["Distance"]],
        "Transect": raw_df[col_map["Transect"]],
    })

    # subtract "distances" from the first point at each transects
    # point IDs do not correspond with distance yet
    for tid in transect_points.keys():
        if tid in data_df["Transect"].values:
            point_ref = transect_points[tid]  # key is transetc ID, value is point ID
            transect_df = data_df[data_df["Transect"]==tid]
            indeces = transect_df.index.tolist()
            new_vals = transect_df["Distance"].values - point_ref
            # replace values in main dataframe
            data_df.loc[indeces, "Distance"] = new_vals

    mean_distances = []
    seen_domains = []

    # Loop over the target domain IDs
    for grid_id in grids:
        subset = data_df[data_df["B3D_Grid"] == int(grid_id)]

        if subset.empty:
            print(f"  Warning: No data for domain {grid_id} in year {year}.")
            continue

        # Determine transect ID range
        try:
            min_transect = int(subset["Transect"].min())
            max_transect = int(subset["Transect"].max())
        except ValueError:
            print(f"  Warning: Invalid transect data for domain {grid_id} (year {year}). Skipping.")
            continue

        transects = range(min_transect, max_transect + 1)

        # Collect first record per transect
        distances = []
        for t_id in transects:
            t_vals = subset[subset["Transect"] == t_id]
            if not t_vals.empty:
                distances.append(t_vals.iloc[0]["Distance"])

        if not distances:
            print(f"  Warning: No valid transect distances for domain {grid_id} (year {year}). Skipping.")
            continue

        mean_distance = float(np.mean(distances))
        mean_distances.append(mean_distance)
        seen_domains.append(grid_id)

    if not mean_distances:
        print(f"FATAL: No valid domains processed for year {year}.")
        return None

    baseline = min(mean_distances)
    relative_offsets = np.subtract(mean_distances, baseline)

    print(f"Year {year}: {len(mean_distances)} domains processed.")
    print(f"Year {year}: baseline distance = {baseline:.3f} m (min mean).")

    out_df = pd.DataFrame({
        "Domain_ID": seen_domains,
        str(year): relative_offsets,
    })

    return out_df


def pad_for_cascade_linear_bridge(df, padding_zeros, target_length):
    """
    Pad a DataFrame of offset values for CASCADE using a smooth bridge
    between the last and first real domains.

    Structure of the padded array (alongshore order):
        [15 left buffers] + [real domains 1–N] + [15 right buffers]

    Wrap-around path for sediment transport:
        Domain N → right buffers (15) → wrap → left buffers (15) → Domain 1

    The 30 buffer domains are constructed by linear interpolation between
    the last real domain (Domain N) and the first real domain (Domain 1):

        - Compute 30 intermediate rows between last_row and first_row.
        - Right buffers (after Domain N) use the first 15 interpolated rows
          (closest to Domain N).
        - Left buffers (before Domain 1) use the last 15 interpolated rows
          (closest to Domain 1).

    This yields a smooth transition between edge domains with no sharp jumps.

    Parameters
    ----------
    df : pd.DataFrame
        Single offset column for real domains, ordered from Domain 1 to Domain N.
    padding_zeros : int
        Number of buffer rows to add at top and bottom (e.g., 15).
    target_length : int
        Required length after padding (real + 2 * padding_zeros).

    Returns
    -------
    pd.DataFrame or None
    """
    data_columns = list(df.columns)
    current_length = len(df)
    expected_total_padding = target_length - current_length

    if expected_total_padding < 0:
        print(
            f"Warning: current length ({current_length}) > target ({target_length}). "
            f"No padding applied."
        )
        return None

    if expected_total_padding != padding_zeros * 2:
        print(
            f"Warning: To reach length {target_length}, total padding needed is "
            f"{expected_total_padding}, but padding_zeros * 2 = {padding_zeros * 2}."
        )

    print(f"Unpadded length: {current_length} rows.")
    print(
        f"Padding with {padding_zeros} smoothly interpolated rows on the left "
        f"and {padding_zeros} smoothly interpolated rows on the right."
    )

    # First and last real domains (as 1D arrays)
    first_row = df.iloc[0].to_numpy(dtype=float)   # Domain 1
    last_row = df.iloc[-1].to_numpy(dtype=float)   # Domain N

    # Total number of buffer rows (both sides combined)
    n_buf_total = padding_zeros * 2  # e.g., 30

    # Parameter t for linear interpolation between last_row (t=0) and first_row (t=1)
    t = np.arange(1, n_buf_total + 1, dtype=float) / (n_buf_total + 1.0)  # shape (30,)

    # Build full buffer array: shape (n_buf_total, ncols)
    buffer_array = (1.0 - t[:, None]) * last_row[None, :] + t[:, None] * first_row[None, :]

    # Right buffers (after Domain N): closest to last_row (small t)
    # Left buffers (before Domain 1): closest to first_row (large t)
    right_block = pd.DataFrame(buffer_array[:padding_zeros, :], columns=data_columns)
    left_block  = pd.DataFrame(buffer_array[padding_zeros:, :],  columns=data_columns)

    # Assemble: [left buffers] + [real domains] + [right buffers]
    padded = pd.concat(
        [left_block, df[data_columns], right_block],
        ignore_index=True,
    )

    final_length = len(padded)
    print(f"Padded length: {final_length} rows.")

    if final_length != target_length:
        print(
            f"ERROR: Final length {final_length} != target {target_length}. "
            f"Check domain range and padding configuration."
        )
        return None

    return padded


def pad_for_cascade_hermite_bridge(df, padding_zeros, target_length, slope_window=2):
    """
    Pad a DataFrame of offset values for CASCADE using a cubic Hermite bridge
    between the last and first real domains.

    Structure of the padded array (alongshore order):
        [15 left buffers] + [real domains 1–N] + [15 right buffers]

    Wrap-around path for sediment transport:
        Domain N → right buffers (15) → wrap → left buffers (15) → Domain 1

    The 30 buffer domains are a cubic Hermite curve from Domain N to Domain 1
    that matches both the values and the slopes at each end:

        - Slope leaving Domain N equals the slope of the last `slope_window`
          real domains (so the profile continues smoothly out of the real data).
        - Slope arriving at Domain 1 equals the slope of the first
          `slope_window` real domains (so it flows smoothly into the real data).

    Right buffers use the first 15 bridge rows (closest to Domain N); left
    buffers use the last 15 (closest to Domain 1).

    Parameters
    ----------
    df : pd.DataFrame
        Single offset column for real domains, ordered from Domain 1 to Domain N.
    padding_zeros : int
        Number of buffer rows to add at top and bottom (e.g., 15).
    target_length : int
        Required length after padding (real + 2 * padding_zeros).
    slope_window : int
        Number of edge rows used to estimate each end slope (>= 2). 2 gives a
        simple finite difference; larger values smooth noisy edges.

    Returns
    -------
    pd.DataFrame or None
    """
    data_columns = list(df.columns)
    current_length = len(df)
    expected_total_padding = target_length - current_length

    if expected_total_padding < 0:
        print(
            f"Warning: current length ({current_length}) > target ({target_length}). "
            f"No padding applied."
        )
        return None

    if expected_total_padding != padding_zeros * 2:
        print(
            f"Warning: To reach length {target_length}, total padding needed is "
            f"{expected_total_padding}, but padding_zeros * 2 = {padding_zeros * 2}."
        )

    if slope_window < 2 or slope_window > current_length:
        print(f"Warning: slope_window must be between 2 and {current_length}.")
        return None

    print(f"Unpadded length: {current_length} rows.")
    print(
        f"Padding with {padding_zeros} Hermite-bridged rows on the left "
        f"and {padding_zeros} on the right."
    )

    values = df[data_columns].to_numpy(dtype=float)
    first_row = values[0]    # Domain 1  (bridge end,   t = 1)
    last_row = values[-1]    # Domain N  (bridge start, t = 0)

    # Edge slopes in units of "offset per domain index"
    x = np.arange(slope_window, dtype=float)
    m_start = np.polyfit(x, values[-slope_window:], 1)[0]  # slope at Domain N
    m_end = np.polyfit(x, values[:slope_window], 1)[0]  # slope at Domain 1

    n_buf_total = padding_zeros * 2
    h = n_buf_total + 1.0  # bridge spans h index steps from Domain N to Domain 1

    # Normalized parameter along the bridge, shape (30, 1)
    t = (np.arange(1, n_buf_total + 1, dtype=float) / h)[:, None]

    # Cubic Hermite basis functions
    h00 = 2 * t**3 - 3 * t**2 + 1
    h10 = t**3 - 2 * t**2 + t
    h01 = -2 * t**3 + 3 * t**2
    h11 = t**3 - t**2

    # Slopes must be scaled by h because t is normalized to [0, 1]
    buffer_array = (
        h00 * last_row[None, :]
        + h10 * h * m_start[None, :]
        + h01 * first_row[None, :]
        + h11 * h * m_end[None, :]
    )

    right_block = pd.DataFrame(buffer_array[:padding_zeros, :], columns=data_columns)
    left_block = pd.DataFrame(buffer_array[padding_zeros:, :], columns=data_columns)

    padded = pd.concat(
        [left_block, df[data_columns], right_block],
        ignore_index=True,
    )

    final_length = len(padded)
    print(f"Padded length: {final_length} rows.")

    if final_length != target_length:
        print(
            f"ERROR: Final length {final_length} != target {target_length}. "
            f"Check domain range and padding configuration."
        )
        return None

    return padded


def pad_for_cascade_linear_per_side(df, padding_zeros, target_length):
    """
    Pad a DataFrame of offset values for CASCADE using the slopes for the
     last and first real domains.

    Structure of the padded array (alongshore order):
        [15 left buffers] + [real domains 1–N] + [15 right buffers]

    Wrap-around path for sediment transport:
        Domain N → right buffers (15) → wrap → left buffers (15) → Domain 1

    The 30 buffer domains are constructed by finding the slope between the
    first and second real domains (left side) and the last and second to last
     (right side) real domains:

        - Compute 15 intermediate rows on both sides of the domain.
        - Right buffers (after Domain N) use the slope for the right side
        - Left buffers (before Domain 1) use the last 15 interpolated rows
          (closest to Domain 1).

    This yields a smooth transition between edge domains with a sharp jump in the middle of the buffers.

    Parameters
    ----------
    df : pd.DataFrame
        Single offset column for real domains, ordered from Domain 1 to Domain N.
    padding_zeros : int
        Number of buffer rows to add at top and bottom (e.g., 15).
    target_length : int
        Required length after padding (real + 2 * padding_zeros).

    Returns
    -------
    pd.DataFrame or None
    """
    data_columns = list(df.columns)
    current_length = len(df)
    expected_total_padding = target_length - current_length

    if expected_total_padding < 0:
        print(
            f"Warning: current length ({current_length}) > target ({target_length}). "
            f"No padding applied."
        )
        return None

    if expected_total_padding != padding_zeros * 2:
        print(
            f"Warning: To reach length {target_length}, total padding needed is "
            f"{expected_total_padding}, but padding_zeros * 2 = {padding_zeros * 2}."
        )

    print(f"Unpadded length: {current_length} rows.")
    print(
        f"Padding with {padding_zeros} smoothly interpolated rows on the left "
        f"and {padding_zeros} smoothly interpolated rows on the right."
    )

    # First and last real domains (as 1D arrays)
    first_row = df.iloc[0].to_numpy(dtype=float)[0]   # Domain 1
    second_row = df.iloc[1].to_numpy(dtype=float)[0]  # Domain 2
    last_row = df.iloc[-1].to_numpy(dtype=float)[0]   # Domain N
    last_row2 = df.iloc[-2].to_numpy(dtype=float)[0]  # Domain N - 1

    # slope calcs per domain (so not per length of domain)
    # trend is towards the end, so edge is always the first point in the slope calc so that negative corresponds to
    # downward trend
    left_slope = (first_row - second_row) / 1  # divide by 1 just to show it is m = dy/dx
    right_slope = (last_row - last_row2) / 1

    # Right buffers (after Domain N): closest to last_row
    # Left buffers (before Domain 1): closest to first_row
    right_array = last_row + right_slope * np.arange(1, padding_zeros+1, 1)
    left_array  = first_row + left_slope * np.arange(1, padding_zeros+1, 1)
    # we have to reverse the left array so that the first position is furthest from the edge
    left_array = np.flip(left_array)
    right_block = pd.DataFrame(right_array, columns=data_columns)
    left_block  = pd.DataFrame(left_array,  columns=data_columns)

    # Assemble: [left buffers] + [real domains] + [right buffers]
    padded = pd.concat(
        [left_block, df[data_columns], right_block],
        ignore_index=True,
    )

    final_length = len(padded)
    print(f"Padded length: {final_length} rows.")

    if final_length != target_length:
        print(
            f"ERROR: Final length {final_length} != target {target_length}. "
            f"Check domain range and padding configuration."
        )
        return None

    return padded

def pad_for_cascade_linear_calc_domain(df, min_buf):
    """
    Pad a DataFrame of offset values for CASCADE using the slopes for the
     last and first real domains.

    Structure of the padded array (alongshore order):
        [n left buffers] + [real domains 1–N] + [m right buffers]

    Wrap-around path for sediment transport:
        Domain N → right buffers → wrap → left buffers → Domain 1

    The buffer domains are constructed by finding the slope and linear equation
    between the first and second real domains (left side) and the last and
    second to last (right side) real domains, then finding where they intersect:

        - Compute slope and equations on each side.
        - Right buffers (after Domain N) use the slope for the right side
        - Left buffers (before Domain 1) use the last interpolated rows
          (closest to Domain 1).

    This yields a smooth transition between edge domains with a smooth transition between the buffers.

    Parameters
    ----------
    df : pd.DataFrame
        Single offset column for real domains, ordered from Domain 1 to Domain N.
    min_buf: int
        The minimum number of buffers for one side. the other will be extended until it intersects

    Returns
    -------
    pd.DataFrame or None
    """
    data_columns = list(df.columns)
    current_length = len(df)

    print(f"Unpadded length: {current_length} rows.")

    # First and last real domains (as 1D arrays)
    y1 = df.iloc[0].to_numpy(dtype=float)[0]   # Domain 1, y1/x1 in left linear equation
    x1 = 1
    y2 = df.iloc[1].to_numpy(dtype=float)[0]  # Domain 2, y2/x2
    x2 = 2
    y4 = df.iloc[-1].to_numpy(dtype=float)[0]   # Domain N, y2/x2 in right linear equation
    x4 = current_length
    # x4 = 2
    y3 = df.iloc[-2].to_numpy(dtype=float)[0]  # Domain N - 1, y1/x1
    x3 = current_length - 1
    # x3 = 1
    # slope calcs per domain (so not per length of domain)
    left_slope = (y1-y2) / (x1-x2)  # m = (y1-y2)/(x1-x2)
    right_slope = (y3-y4) / (x3-x4)  # m = (y1-y2)/(x1-x2)
    left_intercept = y1 - left_slope * x1  # b = y1-m*x1 OR b = y2-m*x2
    right_intercept = y3 - right_slope * x3
    # check - should get same b with other set of points
    left_intercept2 = y2 - left_slope * x2  # b = y2-m*x2
    right_intercept2 = y4 - right_slope * x4  # b = y2-m*x2
    if left_intercept != left_intercept2:
        print("left slope or intercept calculation is incorrect")
    if right_intercept != right_intercept2:
        print("right slope or intercept calculation is incorrect")

    # the side with the steeper slope will have the min buffers
    if abs(left_slope) > abs(right_slope):
        left_array = y1 + left_slope * np.arange(-min_buf, 0, 1)  # orient array with right side matching left edge of real domains
        y_intersect = min(left_array) # where we need to intersect with the right side
        # find where right line intersects min y
        x_intersect = (y_intersect - right_intercept) / right_slope
        right_array = y4 + right_slope * np.arange(math.floor(x_intersect), 0, 1)
    else:
        right_array = y4 + right_slope * np.arange(1, min_buf+1, 1)
        y_intersect = min(right_array)
        # find where left line intersects min y
        x_intersect = (y_intersect - left_intercept) / left_slope
        left_array = y1 + left_slope * np.arange(math.floor(x_intersect), 0, 1)

    # buffers
    right_block = pd.DataFrame(right_array, columns=data_columns)
    left_block  = pd.DataFrame(left_array,  columns=data_columns)

    # Assemble: [left buffers] + [real domains] + [right buffers]
    padded = pd.concat(
        [left_block, df[data_columns], right_block],
        ignore_index=True,
    )

    final_length = len(padded)
    print(f"Padded length: {final_length} rows.")

    left_buffers = len(left_array)
    right_buffers = len(right_array)


    return padded, final_length, left_buffers, right_buffers


# =============================================================================
# 2. USER CONFIGURATION
# =============================================================================

# Year and input file
YEAR = 2003
# RAW_FILE = r"C:\Users\agfig\model\calibration\offsets\dune_offsets_{0}_raw.csv".format(YEAR)
RAW_FILE = r"C:\Users\agfig\model\calibration\offsets\coastsat_2003\coastsat_offsets_{0}_raw.csv".format(YEAR)  # coastsat
# Output directory
OUTPUT_DIR = r"C:\Users\agfig\model\calibration\offsets\coastsat_2003_test"
# Base name for output files
OUTPUT_BASENAME = "Island_CoastSat_Offsets_{0}".format(YEAR)

# Real domains included in this run (whole-island)
START_DOMAIN = 3
END_DOMAIN = 25
B3D_GRIDS = list(range(START_DOMAIN, END_DOMAIN + 1))

# Buffer settings (15 left + 15 right)
PADDING_ZEROS = 10   # number of buffer domains on each side
TARGET_LENGTH = (END_DOMAIN - START_DOMAIN + 1) + 2 * PADDING_ZEROS  # 90 + 30 = 120
method = "hermite_bridge"  # method for interpolation between edges or for each edge
# linear_bridge: linearly interpolates between each edge position for the number of buffers chosen
# linear_per_side: extends each side based on their individual slopes
# linear_per_side_calc_domains: extends each side based on their individual slopes, but calculate the domains needed to intersect
# hermite_bridge: uses a hermite polynomial interpolation between the domain edges

# Column mapping from raw CSV → standardized names
COL_MAP = {
    "Domain_ID": "FID_domains",  # Domain ID
    "Distance": "FID_offshore_datum_line_points",    # Distance baseline → dune (m)
    "Transect": "transectID",      # Transect ID within each domain
}

# csv file that has the first few points of every transect
# this is needed to reference the first transect point to the dune points so we can calc distance between them
# not sure if Hannah/Roya's code for generating transects re-started numbering at each new transect, but mine did not
transect_points_ref = pd.read_csv(r"C:\Users\agfig\model\calibration\offsets\offshore_datum_points.csv")
transect_dict = {}  # create empty dictionary
# group by transect ID and find the minimum value
groups = transect_points_ref.groupby("transectID")
for transect_id, group in groups:
    point_id = min(group["pointID"].values)
    transect_dict[transect_id] = point_id  # transect ID (key), point ID (value)

# Ensure output directory exists
os.makedirs(OUTPUT_DIR, exist_ok=True)


# =============================================================================
# 3. CALCULATE OFFSETS
# =============================================================================
result = calculate_relative_offset(
    file_path=RAW_FILE,
    year=YEAR,
    col_map=COL_MAP,
    grids=B3D_GRIDS,
    transect_points=transect_dict
)

if result is None:
    print("Offset calculation failed. Exiting.")


# =============================================================================
# 4. SAVE RESULTS
# =============================================================================
# Save unpadded file with Domain_ID
unpadded_path = os.path.join(OUTPUT_DIR, f"{OUTPUT_BASENAME}_CASCADE_Input_unpadded.csv")
result.to_csv(unpadded_path, index=False)
print(f"\nUnpadded offsets saved to:\n  {unpadded_path}")

# CASCADE-format: offset column only (no Domain_ID)
cascade_df = result[[str(YEAR)]].copy()

cascade_unpadded_path = os.path.join(OUTPUT_DIR, f"{OUTPUT_BASENAME}_CASCADE_Input.csv")
cascade_df.to_csv(cascade_unpadded_path, index=False)
print(f"Unpadded CASCADE-format file saved to:\n  {cascade_unpadded_path}")

# --- 3.2. Pad for CASCADE with smooth edge-domain buffers ---
if method == "linear_bridge":
    padded_df = pad_for_cascade_linear_bridge(
        df=cascade_df,
        padding_zeros=PADDING_ZEROS,
        target_length=TARGET_LENGTH,
    )
elif method == "linear_per_side":
    padded_df = pad_for_cascade_linear_per_side(
        df=cascade_df,
        padding_zeros=PADDING_ZEROS,
        target_length=TARGET_LENGTH,
)
elif method == "linear_per_side_calc_domains":
    padded_df, total_buffers, left_buffers, right_buffers = pad_for_cascade_linear_calc_domain(
        df=cascade_df,
        min_buf=PADDING_ZEROS
    )
    TARGET_LENGTH = total_buffers
elif method == "hermite_bridge":
    padded_df = pad_for_cascade_hermite_bridge(
        df=cascade_df,
        padding_zeros=PADDING_ZEROS,
        target_length=TARGET_LENGTH,
        slope_window=2
    )

if padded_df is None:
    print("Padded output not created due to errors.")


padded_path = os.path.join(OUTPUT_DIR, f"{OUTPUT_BASENAME}_PADDED_{TARGET_LENGTH}_{method}.csv")
padded_df.to_csv(padded_path, index=False)
print(f"\nSUCCESS: Padded CASCADE input saved to:\n  {padded_path}")
print(f"Columns: {', '.join(padded_df.columns)}")
print(f"Total rows: {len(padded_df)}")

