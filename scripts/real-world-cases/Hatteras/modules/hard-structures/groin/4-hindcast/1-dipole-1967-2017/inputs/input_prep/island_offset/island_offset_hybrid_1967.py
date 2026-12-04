"""
The 1967 island offset for the groin domains D2-D12: relative dune offset per domain, padded with hybrid slope-and-bridge buffers.

    python island_offset_hybrid_1967.py

Reads the 1967 raw dune-line offset CSV (data/hatteras_init/2-brie-offset/
raw_offsets/); writes the unpadded, CASCADE-format and padded CSVs and a
buffer diagnostic figure to OUTPUT_DIR. Needs numpy, pandas, matplotlib.
Details: README.md beside this script.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-10-01
"""
from pathlib import Path

import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --- CONFIG ------------------------------------------------------------------
# Hatteras/ holds the scripts; data/ and output/ live in the workspace on D: (hatteras_paths)
import sys as _hat_sys  # noqa: E402
_HAT_DIR = next(_p for _p in Path(__file__).resolve().parents if (_p / "hatteras_paths.py").exists())
if str(_HAT_DIR) not in _hat_sys.path:
    _hat_sys.path.insert(0, str(_HAT_DIR))
from hatteras_paths import WORKSPACE as _PATH_REPO  # noqa: E402

YEAR = 1967
RAW_FILE = str(_PATH_REPO / "data" / "hatteras_init" / "2-brie-offset" / "raw_offsets" / "1967_duneline_offset_raw.csv")

OUTPUT_DIR      = str(_PATH_REPO / "output" / "modules" / "hard-structures" / "groin" / "4-hindcast" / "1-dipole-1967-2017" / "inputs" / "groin_init" / "island_offset")
OUTPUT_BASENAME = "Island_Dune_Offsets_1967_D2_D12"

# Domain range for this run (contiguous subset of the 1-90 island grid)
START_DOMAIN = 2
END_DOMAIN   = 12
B3D_GRIDS    = list(range(START_DOMAIN, END_DOMAIN + 1))

N_REAL = END_DOMAIN - START_DOMAIN + 1                     # 11

PADDING_ZEROS = 15                                          # buffers per side
TARGET_LENGTH = N_REAL + 2 * PADDING_ZEROS                  # 11 + 30 = 41

EXTRAP_FIT_DOMAINS = 5   # real domains per edge for the slope fit; clamped to N_REAL

SLOPE_BUFFER_DOMAINS = 5   # buffers per side on the slope; the rest are the bridge

CLIP_BUFFERS_AT_ZERO = False   # off: the north buffer may go negative (README)

RE_REFERENCE_PADDED = True   # shift the padded array so its minimum is 0 (README)

COL_MAP = {
    "Domain_ID": "domain_id",
    "Distance":  "ORIG_LEN",
    "Transect":  "LineID",
}

# Community zones on the full island, clipped to the run window for the figure
COMMUNITY_ZONES = [
    (1,   6,  "Cape Point"),
    (7,   8,  "Buxton"),
    (9,  20,  "Buxton–Avon"),
    (21, 31,  "Avon"),
    (32, 67,  "Avon–Tri-Village"),
    (68, 83,  "Tri-Village"),
    (84, 90,  "Pea Island NWR"),
]
# -----------------------------------------------------------------------------


# Mean relative dune offset per domain (baseline = run minimum), every transect present
def calculate_relative_offset(file_path, year, col_map, grids):
    print(f"\n--- Processing {year} ---")
    print(f"Input file: {file_path}")

    try:
        # utf-8-sig strips the BOM ArcGIS writes on the first column header
        raw_df = pd.read_csv(file_path, encoding="utf-8-sig")
    except FileNotFoundError:
        print(f"ERROR: File not found: {file_path}")
        return None

    for key, col in col_map.items():
        if col not in raw_df.columns:
            print(f"ERROR: Column '{col}' not found.")
            return None

    data_df = pd.DataFrame({
        "B3D_Grid": raw_df[col_map["Domain_ID"]],
        "Distance": raw_df[col_map["Distance"]],
        "Transect": raw_df[col_map["Transect"]],
    })

    mean_distances = []
    seen_domains   = []
    n_transects    = []

    for grid_id in grids:
        subset = data_df[data_df["B3D_Grid"] == int(grid_id)]
        if subset.empty:
            print(f"  Warning: No data for domain {grid_id}.")
            continue

        # Whatever transects are present, so gaps and thin edge domains still work
        transect_ids = sorted(subset["Transect"].dropna().unique())
        if not transect_ids:
            print(f"  Warning: No valid transect IDs for domain {grid_id}. Skipping.")
            continue

        distances = []
        for t_id in transect_ids:
            t_vals = subset[subset["Transect"] == t_id]
            if not t_vals.empty:
                distances.append(t_vals.iloc[0]["Distance"])

        if not distances:
            continue

        mean_distances.append(float(np.mean(distances)))
        seen_domains.append(grid_id)
        n_transects.append(len(distances))

    if not mean_distances:
        print(f"FATAL: No valid domains processed for year {year}.")
        return None

    baseline         = min(mean_distances)
    relative_offsets = np.subtract(mean_distances, baseline)

    print(f"  {len(mean_distances)} domains processed "
          f"(requested {len(grids)}: D{grids[0]}–D{grids[-1]}).")
    print(f"  Baseline distance = {baseline:.3f} m "
          f"(min mean, at domain {seen_domains[int(np.argmin(mean_distances))]}).")

    # Per-domain transect coverage, flagging thin edge domains
    print("\n  Domain  n_transects   mean_dist (m)   rel_offset (m)")
    for d, n, md, ro in zip(seen_domains, n_transects, mean_distances, relative_offsets):
        flag = "  <- thin" if n < 3 else ""
        print(f"  {d:>6}  {n:>11}   {md:>13.2f}   {ro:>14.2f}{flag}")

    return pd.DataFrame({"Domain_ID": seen_domains, str(year): relative_offsets})


# Pad for CASCADE: slope buffers anchored on each real edge, a linear bridge between them (README)
def pad_for_cascade(df, padding_zeros, target_length,
                    extrap_fit_domains=5, slope_buffer_domains=5,
                    clip_at_zero=True, re_reference=True, start_domain=1):
    data_columns = list(df.columns)
    col          = data_columns[0]
    values       = df[col].to_numpy(dtype=float)   # shape (n_real,)
    n_real       = len(values)

    # Guards, which matter for short subset runs
    if slope_buffer_domains >= padding_zeros:
        raise ValueError(
            f"slope_buffer_domains ({slope_buffer_domains}) must be < "
            f"padding_zeros ({padding_zeros}); no room left for the bridge."
        )

    if extrap_fit_domains > n_real:
        print(f"  Warning: EXTRAP_FIT_DOMAINS ({extrap_fit_domains}) > number of "
              f"real domains ({n_real}). Clamping to {n_real}.")
        extrap_fit_domains = n_real

    if extrap_fit_domains < 2:
        raise ValueError("extrap_fit_domains must be >= 2 to fit a slope.")

    if extrap_fit_domains > n_real // 2:
        print(f"  Note: EXTRAP_FIT_DOMAINS ({extrap_fit_domains}) covers more than "
              f"half of the {n_real} real domains — the two edge slope fits "
              f"overlap and are not independent.")

    d_first = start_domain
    d_last  = start_domain + n_real - 1

    # Local slope at each edge
    x_fit = np.arange(extrap_fit_domains, dtype=float)

    # Left edge slope (fit the first `extrap_fit_domains`, anchor at values[0])
    m_left, _ = np.polyfit(x_fit, values[:extrap_fit_domains], 1)

    # Right edge slope (fit the last `extrap_fit_domains`, anchor at values[-1])
    m_right, _ = np.polyfit(x_fit, values[-extrap_fit_domains:], 1)

    # Left slope segment, steps -1 (next to D_first) to -slope_buffer_domains
    left_slope_steps  = np.arange(-1, -(slope_buffer_domains + 1), -1, dtype=float)
    left_slope_raw    = values[0] + m_left * left_slope_steps
    left_slope_values = np.clip(left_slope_raw, 0.0, None) if clip_at_zero else left_slope_raw

    # Right slope segment, next to D_last outward
    right_slope_steps  = np.arange(1, slope_buffer_domains + 1, dtype=float)
    right_slope_raw    = values[-1] + m_right * right_slope_steps
    right_slope_values = np.clip(right_slope_raw, 0.0, None) if clip_at_zero else right_slope_raw

    n_clip_left  = int(np.sum(left_slope_raw  < 0.0)) if clip_at_zero else 0
    n_clip_right = int(np.sum(right_slope_raw < 0.0)) if clip_at_zero else 0

    # Linear bridge: one linspace between the two slope tails, split into the outer blocks
    n_bridge_each = padding_zeros - slope_buffer_domains

    full_bridge = np.linspace(
        left_slope_values[-1],      # L: left slope tail
        right_slope_values[-1],     # R: right slope tail
        n_bridge_each * 2 + 1,      # includes both endpoints
    )

    # Left bridge:  [fb[n-1], ..., fb[0]]  — outermost to innermost
    left_bridge_values  = full_bridge[n_bridge_each - 1::-1]

    # Right bridge: [fb[2n], ..., fb[n+1]] — innermost to outermost
    right_bridge_values = full_bridge[2 * n_bridge_each:n_bridge_each:-1]

    # Full buffers: left outermost-first, right D_last-first
    left_full  = np.concatenate([left_bridge_values, left_slope_values[::-1]])
    right_full = np.concatenate([right_slope_values, right_bridge_values])

    left_block  = pd.DataFrame({col: left_full})
    right_block = pd.DataFrame({col: right_full})

    # Assemble buffers and real domains
    padded = pd.concat(
        [left_block, df[[col]], right_block],
        ignore_index=True,
    )

    # Re-reference to the padded minimum, a uniform shift that keeps every gradient
    shift = 0.0
    if re_reference and padded[col].min() < 0.0:
        shift = float(-padded[col].min())
        padded[col] = padded[col] + shift
        left_full  = left_full  + shift
        right_full = right_full + shift
        values     = values     + shift

    print(f"\nPadding summary (hybrid slope + bridge):")
    print(f"  Real domains           : D{d_first}–D{d_last} ({n_real} domains)")
    print(f"  Slope domains per side : {slope_buffer_domains}  "
          f"(slope fit on {extrap_fit_domains} real domains)")
    print(f"  Bridge domains per side: {n_bridge_each}")
    print(f"  Edge slopes            : m_left={m_left:+.2f} m/domain  "
          f"m_right={m_right:+.2f} m/domain")
    # Boundary step should be one slope step |m|, not zero (README)
    step_left  = abs(left_full[-1] - values[0])
    step_right = abs(right_full[0] - values[-1])
    print(f"  D{d_first} boundary step       : buffer={left_full[-1]:.2f}  "
          f"D{d_first}={values[0]:.2f}  step={step_left:.2f} m "
          f"(expected |m_left|={abs(m_left):.2f})")
    print(f"  D{d_last} boundary step      : buffer={right_full[0]:.2f}  "
          f"D{d_last}={values[-1]:.2f}  step={step_right:.2f} m "
          f"(expected |m_right|={abs(m_right):.2f}{', reduced by 0-clip' if n_clip_right else ''})")
    print(f"  Left  buffer range : {left_full.min():.2f} – {left_full.max():.2f} m")
    print(f"  Right buffer range : {right_full.min():.2f} – {right_full.max():.2f} m")
    print(f"  Padded length      : {len(padded)} (target: {target_length})")

    if n_clip_left or n_clip_right:
        print(f"  NOTE: clipped at 0 — left slope: {n_clip_left}/{slope_buffer_domains} "
              f"domains, right slope: {n_clip_right}/{slope_buffer_domains} domains. "
              f"The outward extrapolation went negative there (expected when an "
              f"edge domain holds the run minimum); those buffers are flat at 0.")

    if shift > 0.0:
        print(f"  RE-REFERENCED: padded array shifted by +{shift:.2f} m so the "
              f"minimum is 0 (uniform translation; no gradient changed).")
        print(f"    -> D{d_first}={values[0]:.2f} m, D{d_last}={values[-1]:.2f} m in the PADDED file.")
        print(f"    -> The unpadded files keep the original D{d_last}=0 reference.")
    elif padded[col].min() < 0.0:
        print(f"  NOTE: padded array contains negative offsets "
              f"(min={padded[col].min():.2f} m) and RE_REFERENCE_PADDED is off.")

    if len(padded) != target_length:
        raise ValueError(
            f"Length mismatch: got {len(padded)}, expected {target_length}. "
            f"Check START_DOMAIN/END_DOMAIN vs PADDING_ZEROS."
        )

    diag = {
        "left_values":          left_full,             # outermost→D_first
        "real_values":          values,                # D_first→D_last
        "right_values":         right_full,            # D_last→outermost
        "slope_buffer_domains": slope_buffer_domains,
        "extrap_fit_domains":   extrap_fit_domains,
        "m_left":               m_left,
        "m_right":              m_right,
        "start_domain":         d_first,
        "end_domain":           d_last,
        "shift":                shift,
    }

    return padded, diag


# Full-island zones clipped to the run's domain window
def clip_zones_to_run(community_zones, start_domain, end_domain):
    out = []
    for d_start, d_end, label in community_zones:
        s = max(d_start, start_domain)
        e = min(d_end, end_domain)
        if s <= e:
            out.append((s, e, label))
    return out


# Diagnostic figure: the full padded profile, buffers shaded, zones on top, zooms on each edge
def plot_buffer_diagnostic(diag, year, padding_zeros, community_zones,
                           output_dir, output_basename):
    lv = diag["left_values"]     # outermost first
    rv = diag["real_values"]     # D_first → D_last
    rb = diag["right_values"]    # D_last-adjacent first

    n_slope  = diag["slope_buffer_domains"]
    n_bridge = padding_zeros - n_slope
    n_real   = len(rv)
    d_first  = diag["start_domain"]
    d_last   = diag["end_domain"]
    shift    = diag.get("shift", 0.0)

    # Full padded array in plot order (index 0 = leftmost buffer)
    full = np.concatenate([lv, rv, rb])

    left_buf_x  = np.arange(padding_zeros)
    real_x      = np.arange(padding_zeros, padding_zeros + n_real)
    right_buf_x = np.arange(padding_zeros + n_real, len(full))

    r_start = padding_zeros + n_real

    left_bridge_x  = np.arange(0, n_bridge)
    left_slope_x   = np.arange(n_bridge, padding_zeros)
    right_slope_x  = np.arange(r_start, r_start + n_slope)
    right_bridge_x = np.arange(r_start + n_slope, r_start + padding_zeros)

    left_bridge_v  = full[left_bridge_x]
    left_slope_v   = full[left_slope_x]
    right_slope_v  = full[right_slope_x]
    right_bridge_v = full[right_bridge_x]

    # Figure layout
    fig = plt.figure(figsize=(18, 7), facecolor="white")
    ref_note = (f"  |  re-referenced +{shift:.0f} m" if shift > 0 else "")
    fig.suptitle(
        f"Buffer Diagnostic — Dune Offset Profile  |  {year}  |  "
        f"Real: D{d_first}–D{d_last} ({n_real})  |  "
        f"Slope: ±{n_slope} domains  |  Bridge: {n_bridge} domains each side"
        f"{ref_note}",
        fontsize=13, fontweight="bold", color="#1a1a2e", y=0.98,
    )

    ax_main  = fig.add_axes([0.05, 0.18, 0.68, 0.68])
    ax_left  = fig.add_axes([0.76, 0.55, 0.21, 0.32])
    ax_right = fig.add_axes([0.76, 0.13, 0.21, 0.32])

    BUF_COLOR    = "#f4a582"   # salmon  — slope segment
    BRIDGE_COLOR = "#b2abd2"   # purple  — linear bridge
    REAL_COLOR   = "#2166ac"   # blue    — real domains
    ZOOM_COLOR   = "#d6604d"   # red     — inset

    # Main plot
    ax_main.axvspan(left_buf_x[0]  - 0.5, left_buf_x[-1]  + 0.5,
                    color=BUF_COLOR, alpha=0.10, zorder=0)
    ax_main.axvspan(right_buf_x[0] - 0.5, right_buf_x[-1] + 0.5,
                    color=BUF_COLOR, alpha=0.10, zorder=0)

    for xv in [padding_zeros - 0.5, padding_zeros + n_real - 0.5]:
        ax_main.axvline(xv, color="#444444", lw=1.0, ls="--", zorder=2)

    # Bridge segments (outer, purple dashed)
    ax_main.plot(left_bridge_x,  left_bridge_v,  "s--", color=BRIDGE_COLOR,
                 ms=4, lw=1.5, zorder=3,
                 label=f"Bridge ({n_bridge} domains/side, linear connect)")
    ax_main.plot(right_bridge_x, right_bridge_v, "s--", color=BRIDGE_COLOR,
                 ms=4, lw=1.5, zorder=3)

    # Slope segments (inner, salmon solid)
    ax_main.plot(left_slope_x,  left_slope_v,  "o-", color=BUF_COLOR,
                 ms=6, lw=2.0, zorder=4,
                 label=f"Slope (±{n_slope} domains, local coastline trend)")
    ax_main.plot(right_slope_x, right_slope_v, "o-", color=BUF_COLOR,
                 ms=6, lw=2.0, zorder=4)

    # Real domains
    ax_main.plot(real_x, rv, "o-", color=REAL_COLOR,
                 ms=4, lw=1.8, zorder=5,
                 label=f"Real domains (D{d_first}–D{d_last})")

    # Community zone annotations along the top
    span_v = full.max() - full.min()
    ax_main.set_ylim(bottom=min(-0.5, full.min() - 0.04 * span_v))
    if full.min() < 0:
        ax_main.axhline(0.0, color="#999999", lw=0.8, ls=":", zorder=1)
    _, ymax = ax_main.get_ylim()
    zone_colors = ["#e8e8f0", "#d8d8ec"] * 10

    zones = clip_zones_to_run(community_zones, d_first, d_last)
    for zi, (d_start, d_end, label) in enumerate(zones):
        px_start = (d_start - d_first) + padding_zeros
        px_end   = (d_end   - d_first) + padding_zeros
        ax_main.axvspan(px_start - 0.5, px_end + 0.5,
                        color=zone_colors[zi], alpha=0.35, zorder=1)
        span = px_end - px_start + 1
        ax_main.text((px_start + px_end) / 2, ymax * 0.97, label,
                     ha="center", va="top", fontsize=7.5,
                     color="#333355", rotation=90 if span < len(label) * 0.6 else 0,
                     clip_on=True)

    ax_main.set_xlabel(
        f"Padded domain index  (0–{len(full) - 1};  "
        f"real = {padding_zeros}–{padding_zeros + n_real - 1})", fontsize=11)
    ax_main.set_ylabel("Dune raw_offset (m)", fontsize=11)
    ax_main.set_xlim(-0.5, len(full) - 0.5)
    ax_main.legend(fontsize=9, loc="upper center", framealpha=0.9)

    # Top axis: real domain numbers, tick spacing scaled to run length
    ax2 = ax_main.twiny()
    ax2.set_xlim(ax_main.get_xlim())
    step = 1 if n_real <= 15 else (2 if n_real <= 30 else 10)
    real_tick_padded = [padding_zeros + i for i in range(0, n_real, step)]
    real_tick_labels = [str(d_first + i) for i in range(0, n_real, step)]
    ax2.set_xticks(real_tick_padded)
    ax2.set_xticklabels(real_tick_labels, fontsize=8)
    ax2.set_xlabel(f"Real domain (D{d_first} south → D{d_last} north)",
                   fontsize=9, labelpad=4)

    for spine in ["top", "right"]:
        ax_main.spines[spine].set_visible(False)

    # Left buffer zoom
    n_zoom_real = min(n_slope + 3, n_real)
    zoom_real_x = real_x[:n_zoom_real]
    zoom_real_v = rv[:n_zoom_real]

    ax_left.plot(zoom_real_x,   zoom_real_v,   "o-",  color=REAL_COLOR,   ms=5, lw=2,   label="Real")
    ax_left.plot(left_slope_x,  left_slope_v,  "o-",  color=ZOOM_COLOR,   ms=6, lw=2,   label=f"Slope (±{n_slope})")
    ax_left.plot(left_bridge_x, left_bridge_v, "s--", color=BRIDGE_COLOR, ms=5, lw=1.5, label="Bridge")
    ax_left.axvline(padding_zeros - 0.5, color="#444444", lw=1.0, ls="--")
    ax_left.axvline(padding_zeros - n_slope - 0.5, color=BRIDGE_COLOR, lw=0.8, ls=":", alpha=0.7)
    ax_left.axvspan(left_buf_x[0] - 0.5, left_buf_x[-1] + 0.5, color=BUF_COLOR, alpha=0.12)
    ax_left.set_title(f"Left buffer (S of D{d_first})", fontsize=9, fontweight="bold")
    ax_left.set_xlabel("Padded index", fontsize=8)
    ax_left.set_ylabel("Offset (m)", fontsize=8)
    ax_left.tick_params(labelsize=8)
    ax_left.legend(fontsize=7)
    for spine in ["top", "right"]:
        ax_left.spines[spine].set_visible(False)

    # Right buffer zoom
    zoom_real_x2 = real_x[-n_zoom_real:]
    zoom_real_v2 = rv[-n_zoom_real:]

    ax_right.plot(zoom_real_x2,   zoom_real_v2,   "o-",  color=REAL_COLOR,   ms=5, lw=2,   label="Real")
    ax_right.plot(right_slope_x,  right_slope_v,  "o-",  color=ZOOM_COLOR,   ms=6, lw=2,   label=f"Slope (±{n_slope})")
    ax_right.plot(right_bridge_x, right_bridge_v, "s--", color=BRIDGE_COLOR, ms=5, lw=1.5, label="Bridge")
    ax_right.axvline(padding_zeros + n_real - 0.5, color="#444444", lw=1.0, ls="--")
    ax_right.axvline(padding_zeros + n_real + n_slope - 0.5, color=BRIDGE_COLOR, lw=0.8, ls=":", alpha=0.7)
    ax_right.axvspan(right_buf_x[0] - 0.5, right_buf_x[-1] + 0.5, color=BUF_COLOR, alpha=0.12)
    ax_right.set_title(f"Right buffer (N of D{d_last})", fontsize=9, fontweight="bold")
    ax_right.set_xlabel("Padded index", fontsize=8)
    ax_right.set_ylabel("Offset (m)", fontsize=8)
    ax_right.tick_params(labelsize=8)
    ax_right.legend(fontsize=7)
    for spine in ["top", "right"]:
        ax_right.spines[spine].set_visible(False)

    # Save
    fig_path = os.path.join(output_dir, f"{output_basename}_buffer_diagnostic.png")
    fig.savefig(fig_path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"\nDiagnostic figure saved to:\n  {fig_path}")
    return fig_path


# Run: relative offsets, write unpadded, pad, write padded, draw the diagnostic
def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # Relative offsets
    result = calculate_relative_offset(
        file_path=RAW_FILE,
        year=YEAR,
        col_map=COL_MAP,
        grids=B3D_GRIDS,
    )

    if result is None:
        print("Offset calculation failed. Exiting.")
        return

    # Stop if a domain is missing: a short array misaligns every CASCADE domain
    if len(result) != N_REAL:
        missing = sorted(set(B3D_GRIDS) - set(result["Domain_ID"]))
        print(f"\nERROR: expected {N_REAL} domains (D{START_DOMAIN}–D{END_DOMAIN}), "
              f"got {len(result)}. Missing: {missing}")
        print("Exiting rather than writing a misaligned array.")
        return

    # Save unpadded file with Domain_ID
    unpadded_path = os.path.join(OUTPUT_DIR, f"{OUTPUT_BASENAME}_CASCADE_Input_unpadded.csv")
    result.to_csv(unpadded_path, index=False)
    print(f"\nUnpadded offsets saved to:\n  {unpadded_path}")

    # CASCADE-format: raw_offset column only
    cascade_df = result[[str(YEAR)]].copy()
    cascade_unpadded_path = os.path.join(OUTPUT_DIR, f"{OUTPUT_BASENAME}_CASCADE_Input.csv")
    cascade_df.to_csv(cascade_unpadded_path, index=False)
    print(f"Unpadded CASCADE-format file saved to:\n  {cascade_unpadded_path}")

    # Pad with hybrid slope and linear bridge buffers
    padded_df, diag = pad_for_cascade(
        df=cascade_df,
        padding_zeros=PADDING_ZEROS,
        target_length=TARGET_LENGTH,
        extrap_fit_domains=EXTRAP_FIT_DOMAINS,
        slope_buffer_domains=SLOPE_BUFFER_DOMAINS,
        clip_at_zero=CLIP_BUFFERS_AT_ZERO,
        re_reference=RE_REFERENCE_PADDED,
        start_domain=START_DOMAIN,
    )

    padded_path = os.path.join(OUTPUT_DIR, f"{OUTPUT_BASENAME}_PADDED_{TARGET_LENGTH}.csv")
    padded_df.to_csv(padded_path, index=False)
    print(f"\nSUCCESS: Padded CASCADE input saved to:\n  {padded_path}")

    # Diagnostic figure
    plot_buffer_diagnostic(
        diag=diag,
        year=YEAR,
        padding_zeros=PADDING_ZEROS,
        community_zones=COMMUNITY_ZONES,
        output_dir=OUTPUT_DIR,
        output_basename=OUTPUT_BASENAME,
    )


if __name__ == "__main__":
    main()
