"""
Hatteras Island site config: the real domains, periods, forcing files, presets and management events.

    from site_layer.hatteras_site_config import HATTERAS_DOMAINS, HATTERAS_PERIODS, HATTERAS_ANNOTATIONS

Fills cascade_pipeline's generic dataclasses with Hatteras content; a new site writes a sibling
module in this shape. The calibrated source/sink table is edited as text by 7-source-sink/2-calibrate. Details: scripts/site_layer/README.md.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-09-30
"""

import csv
import os
import re

from cascade_pipeline.annotations import AnnotationConfig
from cascade_pipeline.domains import DomainGeometry
from cascade_pipeline.nourishment import BeachDuneConfig, NourishmentProject
from cascade_pipeline.roadway import (
    BridgeEvent, DuneLoweringEvent, DuneRelocationEvent, InteriorRidgeEvent, RelocationEvent, RoadRidgeEvent,
    load_road_setbacks)

# hat_topo_version owns the data root and the year -> input pairings (topography, road line, setback file)
from site_layer.hat_topo_version import (INIT_ROOT, ROAD_LINE_FOR_YEAR,  # noqa: F401
                              YEAR_PRODUCT, road_setback_relpath)
# The other 4-mgmt-forcings paths (road elevation, relocation) come from hat_topo_version too
from site_layer import hat_topo_version as _tv_mgmt  # noqa: E402
# The storm series, from 3-env-forcings (2026-09-18).
from site_layer import hat_env_forcings as _env  # noqa: E402
from site_layer.hat_extension_domains import (BASE_GEOMETRY, gis_bounds,  # noqa: F401
                                   geometry_label, is_extended)

# GIS 1-90 plus 30 buffers a side (15 until 2026-10-21: the ring closure over 15 bent 4 deg a domain at the
# joins and drained GIS 88-90; experiments/source-sink/2026-10-21-buffer-closure); HAT_GEOMETRY picks an
# extended reach (unset = base)
HATTERAS_GEOMETRY = (os.environ.get("HAT_GEOMETRY", "").strip() or BASE_GEOMETRY)

# Island offset source for this run: "shoreline" (default since 2026-10-05) or "duneline"; off-default is not a matrix run
HATTERAS_OFFSET_SOURCE = (os.environ.get("HAT_ISLAND_OFFSET_SOURCE", "").strip()
                          or _tv_mgmt.RUN_OFFSET_SOURCE)
if HATTERAS_OFFSET_SOURCE not in _tv_mgmt.OFFSET_SOURCES:
    raise SystemExit(
        f"HAT_ISLAND_OFFSET_SOURCE={HATTERAS_OFFSET_SOURCE!r} is not a known "
        f"island-offset source; known: {', '.join(_tv_mgmt.OFFSET_SOURCES)}")
HATTERAS_GEOMETRY_EXTENDED = is_extended(HATTERAS_GEOMETRY)
_FIRST_GIS, _LAST_GIS = gis_bounds(HATTERAS_GEOMETRY)
HATTERAS_DOMAINS = DomainGeometry(
    num_real_domains=_LAST_GIS - _FIRST_GIS + 1,
    num_buffer_domains=30,
    first_gis_id=_FIRST_GIS,
    domain_spacing_m=500.0,
)

# The interior score is GIS 2-89 against the surveyed CoastSat table in every geometry
SCORE_INTERIOR_GIS = (2, 89)

HATTERAS_ANNOTATIONS = AnnotationConfig(
    town_spans={
        "Buxton": (7, 8),
        "Avon": (21, 31),
        "Tri-Village": (68, 83),  # Salvo / Waves / Rodanthe
    },
    village_lines={
        "Salvo": 69, "Waves": 74, "Rodanthe": 80,
    },
    piers={
        "Avon Pier": (26, 0.76),
        "Rodanthe Pier": (79, 0.76),
    },
    groins={
        "Buxton Groin": 5.5,  # boundary between domains 5 and 6
    },
    shoal_zones={
        # Alongshore footprint of each offshore shoal outline, picked by eye (Hannah); revised 2026-10-12
        "Avon Shoals": (26, 38),
        "Wimble Shoals": (61, 74),
    },
    region_name="Hatteras Island",
    low_end_label="S | Cape Point",
    high_end_label="Pea Island | N",
    obs_source_name="CoastSat",
)


# Period forcing config

# Periods: the start year resolves every period-dependent forcing; paths are relative to data/hatteras_init

# "topo_product" is the period's Barrier3D domain folder (from YEAR_PRODUCT); offset builds resolved below
def _island_offset_file(start_year):
    """Path of the padded offset file, relative to INIT_ROOT.

    120 domains in the base geometry. An extended geometry reads its own
    build under <year>/ext/<geometry>/ (step2_raw_offsets_to_island_offset.py --geometry),
    which is not a version and does not move CURRENT; the path is returned
    unchecked because every period resolves here at import and only the
    period being run needs the file to exist -- the runner checks that.
    """
    # Every part of this path comes from hat_topo_version
    source = HATTERAS_OFFSET_SOURCE
    base = _tv_mgmt.offset_start_dir(start_year, source)
    if HATTERAS_GEOMETRY_EXTENDED:
        name = _tv_mgmt.offset_basename(start_year, source)
        return _tv_mgmt.init_relpath(
            base / "ext" / HATTERAS_GEOMETRY
            / f"{name}_PADDED_{HATTERAS_DOMAINS.total_domains}.csv")
    # The version choice lives in hat_topo_version.offset_version
    return _tv_mgmt.init_relpath(_tv_mgmt.offset_file(start_year, "padded", 120,
                                                      source=source))


def island_offset_version(start_year):
    """The version segment of the offset file this period resolves to.

    "duneline/v2" since 2026-09-22, when every build moved under the SOURCE it
    was measured from; "v2" before that, and "flat" for the unversioned layout
    older still. Recorded in run metadata and run_index.csv (2026-09-15)
    because a v1 run and a v2 run are otherwise identical on disk: the run name
    carries no offset token and the file name is the same in every version
    folder. Resolves through _island_offset_file so it can never disagree with
    the file that was read.

    READING AN OLD RUN: a token with no "/" is from before the sources were
    split, and every build then was dune-derived -- "v1" means "duneline/v1".
    """
    if HATTERAS_GEOMETRY_EXTENDED:
        return f"ext/{HATTERAS_GEOMETRY}"
    # <year>/<source>/<version>/<file>, relative to 2-brie-offset.
    parts = _island_offset_file(start_year).split("/")
    source, version = parts[2], parts[3]
    return f"{source}/{version}" if re.fullmatch(r"v\d+", version) else source


# MODEL YEARS (2026-10-04). "end_year" is the window LABEL: it names the storm file, the CoastSat
# target folder and the run folders (1996_2009, 2009_2025). "last_model_year" is the last calendar
# year the model steps through. A run covers start_year .. last_model_year inclusive, one transition
# per calendar year, so run_years(start) = last_model_year - start_year + 1, and the final saved
# state is 1 January of last_model_year + 1. Full explanation: scripts/real-world-cases/Hatteras/hatteras_ms/docs/MODEL_YEARS.md
HATTERAS_PERIODS = {
    1984: {
        "end_year": 2004,
        "last_model_year": 2003,
        # 0.00391 m/yr fitted over 1984-2004 (Duck gauge), stored to 0.001
        "sea_level_rise_rate": 0.004,
        "storm_file": _env.init_relpath(_env.storm_series_file(1984, 2004)),
        "island_offset_file": _island_offset_file(1984),
        # Measured on the 1978 NC-12 line against row 0 of 1984-start; paired with the topography version
        "road_setback_file": road_setback_relpath(1984),
        "topo_product": YEAR_PRODUCT[1984],
        "enable_nourishment": False,
        "nourishment_volume": 0,  # m^3/m
    },
    2004: {
        "end_year": 2024,
        "last_model_year": 2023,
        # 0.00639 m/yr fitted over 2004-2024; see rslr/fits/duck_rslr_rates.csv.
        "sea_level_rise_rate": 0.006,
        "storm_file": _env.init_relpath(_env.storm_series_file(2004, 2024)),
        "island_offset_file": _island_offset_file(2004),
        # Measured on the 2008 NC-12 line against row 0 of 2004-start
        "road_setback_file": road_setback_relpath(2004),
        "topo_product": YEAR_PRODUCT[2004],
        "enable_nourishment": True,  # historical BN injected per-year in the time loop
        "nourishment_volume": 100,  # m^3/m passed to Cascade init
    },

    # DEM to DEM (2026-10-05): calibrate 1996 -> 2009, test 2009 -> 2025; see MODEL YEARS above.
    # Calendar years since 2026-10-12 (advisor's setup): the key is the DEM year, the start shoreline
    # is the DEM's calendar-year mean, and the storms begin the year after (first_model_year)
    1996: {
        # 1996-2009 since 2026-10-05: ALACE 1996 to the USACE 2009 DEM (was 1996-2015, before it 1996-2010)
        "end_year": 2009,
        # Storms 1997-2009: 13 years, ending 1 Jan 2010, graded against calendar 2009.
        # Before 2026-10-12: 1996-2008, ending 1 Jan 2009
        "first_model_year": 1997,
        "last_model_year": 2009,
        # 0.00240 m/yr fitted over 1997-2009 (Duck gauge; CI +/-0.0028). 1996-2009 was 0.00252 (0.003)
        "sea_level_rise_rate": 0.002,
        "storm_file": _env.init_relpath(_env.storm_series_file(1997, 2009)),
        # Derived, not surveyed: built from the 1997 dune line
        "island_offset_file": _island_offset_file(1996),
        # Derived: the 1984 setbacks with the 1989 Pea Island relocation applied
        "road_setback_file": road_setback_relpath(1996),
        "topo_product": YEAR_PRODUCT[1996],
        # No fill falls in 1996-2008; Rodanthe 2014 is the first
        "enable_nourishment": False,
        "nourishment_volume": 0,  # m^3/m
    },
    2009: {
        # Key was 2010 until 2026-10-05: the period starts in its DEM's year (USACE 2009, flown 2009-08-10 to 08-24)
        "end_year": 2025,
        # Storms 2010-2025: 16 years, ending 1 Jan 2026, graded against calendar 2025.
        # Before 2026-10-12: 2009-2025, 17 years
        "first_model_year": 2010,
        "last_model_year": 2025,
        # 0.00569 m/yr fitted over 2010-2025 (Duck gauge, record through 2025). 2009-2025 was 0.00509 (0.005)
        "sea_level_rise_rate": 0.006,
        "storm_file": _env.init_relpath(_env.storm_series_file(2010, 2025)),
        # Derived, not surveyed: the 2009 dune line, or the CoastSat mean over 2008-08-17 to 2010-08-17
        "island_offset_file": _island_offset_file(2009),
        # A copy of the 2004 file: same topography, same road line, no relocation between
        "road_setback_file": road_setback_relpath(2009),
        "topo_product": YEAR_PRODUCT[2009],
        # Rodanthe 2014, Buxton 2017 and both 2022 projects fall inside 2009-2025; the 2026 ones do not
        "enable_nourishment": True,
        "nourishment_volume": 100,  # m^3/m passed to Cascade init
    },
}

# The last calendar year a period's run steps through; raises if end_year was changed without it
def last_model_year(start_year):
    p = HATTERAS_PERIODS[start_year]
    last = p["last_model_year"]
    if last not in (p["end_year"] - 1, p["end_year"]):
        raise ValueError(
            f"period {start_year}: last_model_year {last} does not sit at end_year {p['end_year']} "
            f"or the year before; set both when changing a window (scripts/real-world-cases/Hatteras/hatteras_ms/docs/MODEL_YEARS.md)")
    return last


# The calendar year of a period's first model step (its first storms): the key itself unless the
# period sets first_model_year (the DEM year's own storms are in the DEM; since 2026-10-12)
def first_model_year(start_year):
    return HATTERAS_PERIODS[start_year].get("first_model_year", start_year)


# Annual transitions a period's run makes: first_model_year .. last_model_year inclusive
def run_years(start_year):
    return last_model_year(start_year) - first_model_year(start_year) + 1


# Background erosion (source/sink) rates, m/yr by GIS domain

# Source/sink presets, m/yr, sparse (absent = 0.0), (-) erosion: zeroBE, edgeBE, calibBE

# "zeroBE": empty, since an absent domain is already 0.0
HATTERAS_BE_RATES_ZERO = {
    1984: {},
    2004: {},
    1996: {},
    2009: {},
}

# The edge-only domains: the first and last real domains (buffers stay 0.0)
HATTERAS_BE_EDGE_DOMAINS = (HATTERAS_DOMAINS.first_gis_id,
                            HATTERAS_DOMAINS.last_gis_id)

# "calibBE": the per-domain fit against the CoastSat LRR; edgeBE slices its GIS 1 from it
# Refit 2026-08-28 — both periods, five passes, on the current topography

# Every value below re-solved 2026-08-28 on the current topography (method and RMSE in the README)
HATTERAS_BE_RATES_CALIBRATED = {
    1984: {
          1: -42.6,  # LOCKED — end domain, LRR-solved; see the end-domain note above
          2: +0.0,  # Cape Point / Shoal Dynamics
          3: +0.0,  # Cape Point / Shoal Dynamics
          4: +0.0,  # Cape Point / Shoal Dynamics
          5: +0.0,  # Cape Point / Shoal Dynamics
          6: +0.0,  # Cape Point / Shoal Dynamics
          7: +0.0,  # Cape Point / Shoal Dynamics
          8: +3.7,  # Cape Point / Shoal Dynamics
          9: +0.0,  # Cape Point / Shoal Dynamics
         10: -3.0,  # Cape Point / Shoal Dynamics
         11: -1.4,  # Buxton–Avon Transition
         12: -1.4,  # Buxton–Avon Transition
         13: -0.7,  # Buxton–Avon Transition
         14: +0.0,  # Buxton–Avon Transition
         15: +0.0,  # Buxton–Avon Transition
         16: +0.0,  # Buxton–Avon Transition
         17: +0.0,  # Buxton–Avon Transition
         18: +0.0,  # Buxton–Avon Transition
         19: +0.0,  # Buxton–Avon Transition
         20: +0.0,  # Buxton–Avon Transition
         21: +0.0,  # Avon
         22: +0.0,  # Avon
         23: +0.0,  # Avon
         24: +0.0,  # Avon
         25: +0.0,  # Avon
         26: +0.0,  # Avon
         27: +0.9,  # Avon
         28: +1.2,  # Avon
         29: +2.4,  # Avon
         30: +3.3,  # Avon
         31: +4.1,  # Avon
         32: +3.6,  # Mid-island
         33: +2.0,  # Mid-island
         34: +0.9,  # Mid-island
         35: +0.0,  # Mid-island
         36: +0.0,  # Mid-island
         37: +0.0,  # Mid-island
         38: +0.0,  # Mid-island
         39: +0.0,  # Mid-island
         40: +0.0,  # Mid-island
         41: +0.0,  # Mid-island
         42: +0.0,  # Mid-island
         43: +0.0,  # Mid-island
         44: +0.0,  # Mid-island
         45: +0.0,  # Mid-island
         46: +0.0,  # Mid-island
         47: +0.0,  # Mid-island
         48: -1.1,  # Mid-island
         49: -1.4,  # Mid-island
         50: -2.1,  # Mid-island
         51: -2.4,  # Mid-island
         52: -2.2,  # Mid-island
         53: -2.0,  # Mid-island
         54: -1.8,  # Mid-island
         55: -1.0,  # Mid-island
         56: -1.0,  # Mid-island
         57: -0.3,  # Mid-island
         58: +0.0,  # Mid-island
         59: +0.0,  # Mid-island
         60: +0.0,  # Wimble Shoals Influence
         61: +0.0,  # Wimble Shoals Influence
         62: +0.0,  # Wimble Shoals Influence
         63: +0.0,  # Wimble Shoals Influence
         64: +0.0,  # Wimble Shoals Influence
         65: +0.0,  # Wimble Shoals Influence
         66: +0.0,  # Wimble Shoals Influence
         67: +0.0,  # Wimble Shoals Influence
         68: +0.5,  # Wimble Shoals Influence
         69: +1.6,  # Wimble Shoals Influence
         70: +2.2,  # Wimble Shoals Influence
         71: +3.4,  # Wimble Shoals Influence
         72: +4.0,  # Wimble Shoals Influence
         73: +4.2,  # Wimble Shoals Influence
         74: +3.8,  # Wimble Shoals Influence
         75: +1.9,  # Tri-Village / Rodanthe
         76: +0.0,  # Tri-Village / Rodanthe
         77: +0.0,  # Tri-Village / Rodanthe
         78: -1.2,  # Tri-Village / Rodanthe
         79: -2.1,  # Tri-Village / Rodanthe
         80: -3.5,  # Tri-Village / Rodanthe
         81: -3.8,  # Tri-Village / Rodanthe
         82: -4.2,  # Tri-Village / Rodanthe
         83: -4.8,  # Tri-Village / Rodanthe
         84: -5.3,  # Pea Island NWR
         85: -5.2,  # Pea Island NWR
         86: -4.8,  # Pea Island NWR
         87: -3.9,  # Pea Island NWR
         88: -3.0,  # Pea Island NWR
         89: -1.8,  # Pea Island NWR
         90: +32.8,  # LOCKED — end domain, LRR-solved; see the end-domain note above
    },
    2004: {
          1: +50.3,  # LOCKED — end domain, LRR-solved; see the end-domain note above
          2: +0.0,  # Cape Point / Shoal Dynamics
          3: +0.0,  # Cape Point / Shoal Dynamics
          4: +0.0,  # Cape Point / Shoal Dynamics
          5: +0.0,  # Cape Point / Shoal Dynamics
          6: +0.0,  # Cape Point / Shoal Dynamics
          7: +0.0,  # Cape Point / Shoal Dynamics
          8: +0.0,  # Cape Point / Shoal Dynamics
          9: +0.3,  # Cape Point / Shoal Dynamics
         10: +1.5,  # Cape Point / Shoal Dynamics
         11: +1.2,  # Buxton–Avon Transition
         12: +1.5,  # Buxton–Avon Transition
         13: +1.9,  # Buxton–Avon Transition
         14: +2.0,  # Buxton–Avon Transition
         15: +2.1,  # Buxton–Avon Transition
         16: +2.3,  # Buxton–Avon Transition
         17: +2.4,  # Buxton–Avon Transition
         18: +2.4,  # Buxton–Avon Transition
         19: +2.1,  # Buxton–Avon Transition
         20: +1.7,  # Buxton–Avon Transition
         21: +0.4,  # Avon
         22: -1.9,  # Avon
         23: +0.0,  # Avon
         24: +0.0,  # Avon
         25: +0.0,  # Avon
         26: +0.0,  # Avon
         27: -1.1,  # Avon
         28: +1.2,  # Avon
         29: +2.4,  # Avon
         30: +3.2,  # Avon
         31: +4.0,  # Avon
         32: +4.2,  # Mid-island
         33: +3.8,  # Mid-island
         34: +3.5,  # Mid-island
         35: +3.0,  # Mid-island
         36: +2.6,  # Mid-island
         37: +2.3,  # Mid-island
         38: +2.0,  # Mid-island
         39: +2.3,  # Mid-island
         40: +2.0,  # Mid-island
         41: +1.7,  # Mid-island
         42: +1.4,  # Mid-island
         43: +1.0,  # Mid-island
         44: +0.6,  # Mid-island
         45: +0.0,  # Mid-island
         46: +0.0,  # Mid-island
         47: +0.0,  # Mid-island
         48: +0.0,  # Mid-island
         49: +0.0,  # Mid-island
         50: -1.3,  # Mid-island
         51: -1.6,  # Mid-island
         52: -2.2,  # Mid-island
         53: -2.0,  # Mid-island
         54: -1.8,  # Mid-island
         55: -1.0,  # Mid-island
         56: +0.0,  # Mid-island
         57: +0.0,  # Mid-island
         58: +0.0,  # Mid-island
         59: +0.0,  # Mid-island
         60: +0.0,  # Wimble Shoals Influence
         61: +0.0,  # Wimble Shoals Influence
         62: +0.0,  # Wimble Shoals Influence
         63: +0.7,  # Wimble Shoals Influence
         64: +1.5,  # Wimble Shoals Influence
         65: +1.9,  # Wimble Shoals Influence
         66: +2.3,  # Wimble Shoals Influence
         67: +2.3,  # Wimble Shoals Influence
         68: +3.0,  # Wimble Shoals Influence
         69: +3.8,  # Wimble Shoals Influence
         70: +4.1,  # Wimble Shoals Influence
         71: +4.3,  # Wimble Shoals Influence
         72: +4.1,  # Wimble Shoals Influence
         73: +2.8,  # Wimble Shoals Influence
         74: +2.4,  # Wimble Shoals Influence
         75: +2.4,  # Tri-Village / Rodanthe
         76: +1.5,  # Tri-Village / Rodanthe
         77: +1.2,  # Tri-Village / Rodanthe
         78: +0.9,  # Tri-Village / Rodanthe
         79: +0.4,  # Tri-Village / Rodanthe
         80: +0.0,  # Tri-Village / Rodanthe
         81: +0.0,  # Tri-Village / Rodanthe
         82: +0.0,  # Tri-Village / Rodanthe
         83: -2.6,  # Tri-Village / Rodanthe
         84: -3.5,  # Pea Island NWR
         85: -3.8,  # Pea Island NWR
         86: -3.7,  # Pea Island NWR
         87: -3.9,  # Pea Island NWR
         88: -3.0,  # Pea Island NWR
         89: -1.8,  # Pea Island NWR
         90: +57.9,  # LOCKED — end domain, LRR-solved; see the end-domain note above
    },
}

# Falls back to the 1984 fit only if 2004 was never solved separately
if HATTERAS_BE_RATES_CALIBRATED.get(2004) is None:
    HATTERAS_BE_RATES_CALIBRATED[2004] = dict(HATTERAS_BE_RATES_CALIBRATED[1984])
    HATTERAS_BE_RATES_2004_IS_PLACEHOLDER = True
else:
    HATTERAS_BE_RATES_2004_IS_PLACEHOLDER = False

# GIS 90 is the one end value the two presets do not share; GIS 1 is shared
HATTERAS_BE_EDGE_SHARED_DOMAINS = (1,)
HATTERAS_BE_EDGE_SPLIT_DOMAINS = (90,)

# GIS 90 under edgeBE, solved on the edgeBE road_bdm base run
HATTERAS_BE_EDGE_D90 = {
    1984: +13.0,
    2004: +46.7,
}

HATTERAS_BE_RATES_EDGE = {
    period: {**{gis: rates[gis]
                for gis in HATTERAS_BE_EDGE_SHARED_DOMAINS if gis in rates},
             90: HATTERAS_BE_EDGE_D90[period]}
    for period, rates in HATTERAS_BE_RATES_CALIBRATED.items()
}

# Periods with no calibrated fit carry their two end values explicitly
HATTERAS_BE_EDGE_ONLY = {
    # (GIS 1, GIS 90), m/yr: the adopted model with split12 storms (solve history in the README)
    # Lowess-7 option a values on the pre-adoption model, superseded 2026-09-28

    # Pre-adoption option A values on the LOWESS-7 target
    # Lowess-10 option a values, superseded 2026-09-28

    # Option A values on the LOWESS-10 target
    # /10-offset solve, 1996, superseded 2026-09-27

    # 1996: 1996-2015, five Newton steps (candidate-windows experiment, 2026-10-02)
    # 1996-2009: solved 2026-10-05 on the DEM-to-DEM net change (raw GIS 1, LOWESS-7 GIS 90), five secant steps from zeroBE
    # (experiments/end-domain-boundaries-1996-2009/2026-10-05-ends-solved-on-net-change-1996_2009). 1996-2015: (+3.39, +37.60)
    # Re-solved 2026-10-09 on the calendar 2008 +/-6-month end (2007-07-01..2009-06-30), four steps, residuals -0.10 / -0.14 m
    # (experiments/end-domain-boundaries-1996-2009/2026-10-09-ends-solved-on-net-change-1996_2009). 2026-10-05: (+1.4981, +10.5659)
    # Re-solved 2026-10-12 on the +/-6-month offset (v3) and start window, five steps, residuals +0.03 / +0.10 m
    # (experiments/end-domain-boundaries-1996-2009/2026-10-12-ends-solved-on-net-change-1996_2009). 2026-10-09: (+1.4041, +10.3439)
    # Re-solved 2026-10-12 evening for the calendar-year setup (storms 1997-2009, calendar 1996 -> 2009, offset v4),
    # five steps, residuals +0.005 / -0.035 m (experiments/end-domain-boundaries-1996-2009/2026-10-12-ends-solved-on-calendar-years-1996_2009).
    # 2026-10-12 morning (v3): (+1.6765, +10.8869)
    # Re-solved 2026-10-13 for the dune settings (design height 3.94 m MHW, one island-wide Dmaxel 5.5 m NAVD88),
    # seven steps, residuals 0.000 / -0.016 m (experiments/end-domain-boundaries-1996-2009/2026-10-13-ends-solved-on-dune-settings-1996_2009).
    # 2026-10-12 evening (calendar years): (+1.6727, +10.7761)
    # Re-solved 2026-10-20 for the v3_240 storms, beach slope 0.06, Dmaxel 12.2 m with growth 0.01-0.03 and the
    # ALACE-corrected 1996 start (2-dune-topo v3), seven steps, residuals +0.03 / 0.00 m
    # (experiments/end-domain-boundaries-1996-2009/2026-10-20-ends-solved-on-corrected-start-1996_2009).
    # 2026-10-13 (dune settings): (+0.9769, +10.8017)
    # Re-solved 2026-10-21 for the quintic 30-buffer ring closure, Cape Point growth 0.10-0.20
    # (GIS 1-5) and, for 2009, growth 0.02-0.04;
    # residuals +0.001 / +0.000 m (experiments/end-domain-boundaries-1996-2009/2026-10-21-ends-solved-on-quintic-buffers-1996_2009).
    # Before (cubic 15-buffer closure): (+3.6848, +12.7633)
    # Re-solved 2026-10-21 with one dune growth rate island-wide (Cape Point's own 0.10-0.20 dropped);
    # residuals +0.043 / +0.000 m (experiments/end-domain-boundaries-1996-2009/2026-10-21-ends-solved-island-wide-dune-growth-1996_2009).
    # Before (cape growth 0.10-0.20): (+2.8879, +1.2077)
    # Re-solved 2026-10-28 on CASCADE-obx at Hs 3.0 (the default since 2026-10-29) with StormStart 1, eight steps,
    # residuals -0.019 / +0.000 m (experiments/end-domain-boundaries-1996-2009/2026-10-28-ends-solved-on-obx-hs3-1996_2009);
    # the 2026-10-29 repeat with the 8.0 m village dune cap gave the same values.
    # Hs 2.0 (island-wide dune growth): (+3.9368, +1.2077)
    # Re-solved 2026-12-15 at asymmetry 0.55 / high-angle 0.49 (the defaults since), groin off, C1/C2 25.1 / 3.97, two
    # steps, residuals -0.02 / +0.04 m (hatteras_ms/experiments/waves/HAT_groin_1996_new_ends.py).
    # Asymmetry 0.6 / high-angle 0.5: (+3.0688, +2.0647)
    # Option B (asymmetry 0.60 / high-angle 0.49) since 2026-12-17, solved the same way 2026-12-16
    # (experiments/2026-12-16-groin-refit-0p60-0p49). Asymmetry 0.55 / high-angle 0.49: (+3.3795, +1.7626)
    1996: (+3.7046, +2.2834),
    # 1996-2010 before it: (+4.3888, +19.0935), split12 storms, 2026-09-29; trim24 (+4.3509, +19.0935); adopted model, 2026-09-28; pre-adoption LOWESS-7 (+4.8394, +18.2545); LOWESS-10 +17.545; /10 (+32.2, +10.0)

    # /10-offset solve, 2010, superseded 2026-09-27

    # 2010: 2010-2026, five Newton steps (candidate-windows experiment, 2026-10-02); GIS 1 gain fell to ~0.01 near the top
    # GIS 90 re-solved 2026-10-04 after the run-length fix and the Rodanthe 82-88 / Buxton 6-16 footprints: 24.08 -> 38.3
    # (probes 28.1 -0.655, 39.0 +0.088, 37.7 -0.065, 38.3 -0.051 m/yr; the response is noise-limited near here). 1996 kept at
    # +37.60 (-0.144): probes 32.0-40.7 all scored worse, no trend (experiments/end-domain-boundaries/2026-10-04-gis90-runlength-footprints)
    # 2009-2025: solved 2026-10-06 on its own net change (raw GIS 1, LOWESS-7 GIS 90), eight secant steps from zeroBE
    # (experiments/end-domain-boundaries-2009-2025/2026-10-05-ends-solved-on-net-change-2009_2025); residuals +0.43 / +0.01 m, GIS 1
    # responds noisily (+/-1-2 m). The test of the calibration field is domainBE, which carries its own copy of set 1.
    # Before: the calibration ends (+1.4981, +10.5659), 2026-10-05. 2010-2026: (+172.89, +38.3)
    # Re-solved 2026-10-09 for the 17-yr run (2009-2025, ending 1 Jan 2026), six steps, residuals +0.29 / +0.13 m
    # (experiments/end-domain-boundaries-2009-2025/2026-10-09-ends-solved-on-net-change-2009_2025). 16-yr run, 2026-10-06: (+32.7049, +21.0679)
    # Re-solved 2026-10-12 on the +/-6-month offset (v3) and start window and the 2025 +/-6-month end (2024-07-01..2026-06-30),
    # eight steps, residuals -0.06 / -0.01 m (experiments/end-domain-boundaries-2009-2025/2026-10-12-ends-solved-on-net-change-2009_2025).
    # 2026-10-09: (+32.2422, +21.5341)
    # Re-solved 2026-10-12 evening for the calendar-year setup (storms 2010-2025, calendar 2009 -> 2025, offset v4),
    # eight steps, residuals -0.05 / +0.00 m (experiments/end-domain-boundaries-2009-2025/2026-10-12-ends-solved-on-calendar-years-2009_2025).
    # 2026-10-12 morning (v3): (+29.1320, +21.7947)
    # Re-solved 2026-10-13 for the dune settings (design height 3.94 m MHW, one island-wide Dmaxel 5.5 m NAVD88),
    # seven steps, residuals -0.118 / +0.000 m (experiments/end-domain-boundaries-2009-2025/2026-10-13-ends-solved-on-dune-settings-2009_2025).
    # 2026-10-12 evening (calendar years): (+32.4325, +21.6164)
    # Re-solved 2026-10-20 on the same settings as 1996 (the 2009 start is unchanged), step 7 of eight, residuals
    # -0.64 / 0.00 m: GIS 1 scatters about +/-0.7 m near the root, more than the 0.32 m tolerance, and step 7 sits on
    # the fitted root (+58.32). Step 8 left GIS 90 at the preset's old value and is not used
    # (experiments/end-domain-boundaries-2009-2025/2026-10-20-ends-solved-on-corrected-start-2009_2025).
    # 2026-10-13 (dune settings): (+29.6576, +20.7639)
    # Re-solved 2026-10-21 for the quintic 30-buffer ring closure, Cape Point growth 0.10-0.20
    # (GIS 1-5) and, for 2009, growth 0.02-0.04;
    # residuals +2.627 / +0.001 m (experiments/end-domain-boundaries-2009-2025/2026-10-21-ends-solved-on-quintic-buffers-2009_2025).
    # Before (cubic 15-buffer closure): (+58.3237, +29.4069)
    # Re-solved 2026-10-21 with one dune growth rate island-wide (Cape Point's own 0.10-0.20 dropped);
    # residuals -0.000 / -0.027 m (experiments/end-domain-boundaries-2009-2025/2026-10-21-ends-solved-island-wide-dune-growth-2009_2025).
    # Before (cape growth 0.10-0.20): (+55.2654, +7.5470)
    # Re-solved 2026-10-29 on CASCADE-obx at Hs 3.0 (the default since 2026-10-29) with StormStart 1 and the 8.0 m
    # village dune cap, six steps, residuals -0.290 / -0.130 m; GIS 1 still scatters (step 5, 0.16 m/yr away, missed
    # by -5.5 m) (experiments/end-domain-boundaries-2009-2025/2026-10-29-ends-solved-on-obx-hs3-2009_2025).
    # Hs 2.0 (island-wide dune growth): (+64.2148, +7.5470)
    # Re-solved 2026-12-15 at asymmetry 0.55 / high-angle 0.49 (the defaults since), groin off, residuals -0.72 / -0.02 m;
    # GIS 1 is accepted within 1 m, the model's own jitter there (hatteras_ms/experiments/waves/HAT_groin_2009_new_ends.py).
    # Asymmetry 0.6 / high-angle 0.5: (+51.0016, +10.3255)
    # Option B (asymmetry 0.60 / high-angle 0.49) since 2026-12-17, solved the same way
    # (experiments/2026-12-15-new-base). Asymmetry 0.55 / high-angle 0.49: (+16.1828, +7.5754)
    2009: (+29.5861, +8.7928),
    # before 2026-10-04: (+172.89, +24.08); 2010-2024 before it: (+8.0405, +21.2582), split12 storms, 2026-09-29; trim24 (+8.0, +21.2582) after the dune-cap fix, 2026-09-28; adopted before it (+8.0, +22.4937); pre-adoption LOWESS-7 (+18.8657, +24.2358); LOWESS-10 (+18.8, +24.535); /10 (+72.6, +31.3)
}

# Option B (2010-2024 at Hs 2.5 with its own ends): recorded, not wired
HATTERAS_WAVE_OPTION_B = {
    2010: {
        "hs": 2.5,
        "wave_period_s": 7.5,
        "wave_asymmetry": 0.6,
        "wave_angle_high_fraction": 0.5,
        "be_edge": (+8.0, +40.399),   # (GIS 1, GIS 90), m/yr
    },
}

for _period, (_d1, _d90) in HATTERAS_BE_EDGE_ONLY.items():
    if _period in HATTERAS_BE_RATES_EDGE:
        raise ValueError(
            f"period {_period} has both a calibrated fit and an entry in "
            f"HATTERAS_BE_EDGE_ONLY, so GIS 1 has two homes. Delete the "
            f"edge-only entry -- the calibrated preset is the one the "
            f"comprehension above keeps in step.")
    HATTERAS_BE_RATES_EDGE[_period] = {1: _d1, 90: _d90}

# An extended geometry keeps standing values only at domains that are still ends
if HATTERAS_GEOMETRY_EXTENDED:
    HATTERAS_BE_RATES_EDGE = {
        _period: {gis: rate for gis, rate in _rates.items()
                  if gis in HATTERAS_BE_EDGE_DOMAINS}
        for _period, _rates in HATTERAS_BE_RATES_EDGE.items()}

for _period, _rates in (() if HATTERAS_GEOMETRY_EXTENDED
                        else HATTERAS_BE_RATES_EDGE.items()):
    _absent = [gis for gis in HATTERAS_BE_EDGE_DOMAINS if gis not in _rates]
    if _absent:
        raise ValueError(
            f"edgeBE {_period}: end domains {_absent} are not in the "
            f"calibrated preset, so the edge preset would silently model them "
            f"at 0.0 m/yr. Add them to HATTERAS_BE_RATES_CALIBRATED.")

    # An edge domain present but zero is refused: edgeBE would equal zeroBE there
    _zeroed = [gis for gis in HATTERAS_BE_EDGE_DOMAINS
               if gis in _rates and _rates[gis] == 0.0]
    if _zeroed:
        raise ValueError(
            f"edgeBE {_period}: end domains {_zeroed} are present but 0.0, so "
            f"edgeBE is identical to zeroBE there and the edge secant has no "
            f"second bracket. Give them a nonzero starting value, or run "
            f"zeroBE if that is what you actually want.")

# The GIS 90 split must stay earned: each side solved against its own preset
for _period in HATTERAS_BE_RATES_CALIBRATED:
    if _period not in HATTERAS_BE_EDGE_D90:
        raise ValueError(
            f"edgeBE {_period}: GIS 90 is a SPLIT domain but has no entry in "
            f"HATTERAS_BE_EDGE_D90, so the edge preset has no value solved "
            f"against its own base run.")

# "domainBE": BE set 1 of the DEM-to-DEM plan, a rate for every domain, solved 2026-10-05 so the 1996-2009
# calibration run (solved ends, blocking groin b 0.6 f 0.6, full management, relocations off, option A waves)
# ends on the CoastSat net change (7-domain LOWESS target, GIS 1-10 raw): interior RMSE 0.49 m after 10 passes.
# Source: output/raw_runs/experiments/source-sink/2026-10-05-be-domain-solve-1996_2009/fields/be_field_step10.csv.
# Not smoothed: a 7-domain smooth raised the RMSE to 4.3 m (README there). GIS 81-85 alternate on purpose.
# The test period 2009-2025 carries the same field; its residual becomes the second set.
_BE_DOMAIN_SET1 = {
    1: +1.4974, 2: +0.0457, 3: -0.0630, 4: +0.0972, 5: +1.1596, 6: +0.2874,
    7: -1.3584, 8: -0.8644, 9: -1.0920, 10: -1.4417, 11: -1.5125, 12: -1.7676,
    13: -1.9325, 14: -0.8597, 15: +0.0916, 16: +0.6805, 17: +1.4157, 18: +1.6749,
    19: +0.0651, 20: +0.3484, 21: -0.3560, 22: -0.7386, 23: -1.0149, 24: -1.3073,
    25: -1.1731, 26: -0.2054, 27: +0.1596, 28: +1.3796, 29: +1.7011, 30: +1.7585,
    31: +1.0849, 32: +0.4925, 33: -0.0085, 34: -0.6293, 35: -1.3202, 36: -1.2606,
    37: -0.6965, 38: -0.1101, 39: +0.3490, 40: +0.5335, 41: +0.5313, 42: +0.6081,
    43: +0.7928, 44: +0.5538, 45: +0.0859, 46: +0.0109, 47: -0.2667, 48: +0.0760,
    49: -0.1685, 50: -0.1633, 51: -0.4718, 52: -0.8500, 53: -0.4355, 54: -0.2387,
    55: -0.1905, 56: -0.0350, 57: +0.5753, 58: +0.3604, 59: -0.1940, 60: +0.1275,
    61: -0.1071, 62: -0.0347, 63: -0.8589, 64: -1.4649, 65: -1.2940, 66: -0.9245,
    67: +0.5080, 68: +1.2214, 69: +1.1947, 70: +1.2657, 71: +0.7142, 72: +0.7206,
    73: +0.8418, 74: +0.4371, 75: -0.6250, 76: -0.7557, 77: -2.4431, 78: -1.9149,
    79: -2.0768, 80: +0.2830, 81: +1.1317, 82: -4.8525, 83: -1.4109, 84: -0.1937,
    85: -3.4419, 86: -1.0830, 87: -0.7478, 88: -0.9177, 89: -0.9595, 90: +12.4267,
}
HATTERAS_BE_RATES_DOMAIN = {1996: _BE_DOMAIN_SET1, 2009: _BE_DOMAIN_SET1}

# Canonical presets: the keys are the run-name tokens
HATTERAS_BE_PRESETS = {
    "zeroBE": HATTERAS_BE_RATES_ZERO,
    "edgeBE": HATTERAS_BE_RATES_EDGE,
    "calibBE": HATTERAS_BE_RATES_CALIBRATED,
    "domainBE": HATTERAS_BE_RATES_DOMAIN,
}

# Deprecated spellings; resolve_be_preset() maps them to the canonical key
HATTERAS_BE_PRESET_ALIASES = {
    "base": "zeroBE",          # "base" was all-zeros, with the edge values commented out beside them
    "calibrated": "calibBE",
}


def resolve_be_preset(name):
    """Resolves a source/sink preset name to its canonical key and rates.

    Args:
        name: A canonical preset key or a deprecated alias.

    Returns:
        A (canonical_name, rates_by_period) tuple. rates_by_period maps start
        year to a sparse {gis_id: rate_m_yr} dict.

    Raises:
        ValueError: If the name is neither a canonical key nor an alias.
    """
    canonical = HATTERAS_BE_PRESET_ALIASES.get(name, name)
    if canonical not in HATTERAS_BE_PRESETS:
        raise ValueError(
            f"unknown source/sink preset {name!r}; expected one of "
            f"{sorted(HATTERAS_BE_PRESETS)} "
            f"(deprecated aliases: {sorted(HATTERAS_BE_PRESET_ALIASES)})")
    return canonical, HATTERAS_BE_PRESETS[canonical]


def be_rates(name, start_year):
    """The per-domain rates one preset supplies for one period.

    WHY THIS IS NOT A PLAIN DICT LOOKUP. A period can be WIRED before it is
    CALIBRATED, and since 2026-09-11 two of them are: all four periods resolve
    their forcing files, but only 1984 and 2004 have solved edge and calibrated
    presets. The other two carry zeroBE alone until their end domains are
    re-solved against their OWN CoastSat target.

    Indexing the preset dict directly gives a bare KeyError on the year, which
    reads like a typo in the settings file rather than what it is -- a fit that
    has not been done yet. This says which, and what would fix it.

    Args:
        name: A canonical preset key or a deprecated alias.
        start_year: The period's start year.

    Returns:
        A sparse {gis_id: rate_m_yr} dict. An absent domain is 0.0 m/yr.

    Raises:
        ValueError: If the preset is unknown, or is not solved for that period.
    """
    canonical, by_period = resolve_be_preset(name)
    if start_year not in by_period:
        raise ValueError(
            f"the {canonical} preset has no rates for the {start_year} "
            f"period; it is solved for {sorted(by_period)}. These are fitted "
            f"per period against that period's own observed rates, so another "
            f"period's numbers cannot stand in for them. Run {start_year} "
            f"under zeroBE, or solve its end domains first -- see "
            f"HATTERAS_BE_EDGE_D90 and the end-domain note above it.")
    return by_period[start_year]

# Nc-12 roadway

# GIS domains carrying NC-12 (none on Cape Point, GIS 1-8)
HATTERAS_FIRST_ROAD_DOMAIN = 9
HATTERAS_LAST_ROAD_DOMAIN = 90

# Permanent community zones: roadway management off inside the villages
HATTERAS_COMMUNITY_ZONES = (
    (7, 8),     # Buxton
    (21, 31),   # Avon
    (68, 83),   # Salvo / Waves / Rodanthe (Tri-Village)
)

# NCDOT's NC 12 hot spots in the reach (NCDOT 2021, "NC 12 Hot Spots"), GIS ranges, inclusive, keyed by NCDOT's
# number. A reference, not a model input: no run reads it. Georeferenced from NCDOT's own maps: the overview map's
# symbol, trimmed where the text or a detailed map ends the hot spot sooner (Buxton's south end at the Cape Hatteras
# Motel; Rodanthe at the pavement removed for the Jug Handle Bridge). Sources, figures and reasoning in
# data/hatteras_init/4-mgmt-forcings/ncdot_hotspots/ (input_prep/4-mgmt-forcings/ncdot_hotspots/HAT_ncdot_hotspots.py);
# the eros_hot / hotspot fields of HAT_domains.json carry the same ranges (2026-11-13). Not the model's own erosion
# zones (BE_HOTSPOT, collision hotspots), which come from CoastSat and the runs.
HATTERAS_NCDOT_HOTSPOTS = {
    5: ("Buxton", 8, 14),
    4: ("Avon", 28, 35),               # the 2015 R-4070B study puts the Avon problem in south Avon (to GIS ~26)
    3: ("Rodanthe S-Curves", 84, 88),
}

# Per-domain road elevation, m MHW-relative (2009 lidar under the 2004 line); one set for every period
HATTERAS_ROAD_ELEVATION_FILE = _tv_mgmt.init_relpath(_tv_mgmt.ROAD_ELEVATION_FILE)

# Historical NC-12 events: relocations carry a displacement, not an absolute setback

# Per-domain measurement from HAT_road_relocation_distance.py, named for its line vintages
_RELOCATION_MEASUREMENT_FILE = _tv_mgmt.init_relpath(
    _tv_mgmt.road_relocation_file(1978, 2008))

# The 1999 event stops at GIS 14: GIS 15's lines cross, so its displacement is undefined


def _measured_displacements(gis_domains):
    """Reads the measured landward displacement for one relocation event.

    Args:
        gis_domains: The GIS domains the event moves. Hand-specified per event,
            NOT taken from the file: the measurement classifies ~40 domains
            'relocated' across the whole island, and which of them belong to
            which historical event is a fact about NC-12, not about the lines.

    Returns:
        A {gis: displacement_m} dict, holding mean_signed_landward_m from the
        measurement rounded to the nearest CELL_M (see ROUNDED TO WHOLE CELLS
        above); `measured_displacement_m` returns the unrounded value.

    Raises:
        ValueError: If a domain is absent from the measurement, or the
            measurement classifies it 'no_edit' / 'redigitized'. Either means
            the CSV cannot support a relocation there, and forcing one anyway
            would put a number the data does not contain into the model.
    """
    path = INIT_ROOT / _RELOCATION_MEASUREMENT_FILE
    with open(path, newline="", encoding="utf-8") as handle:
        measured = {int(row["domain"]): row for row in csv.DictReader(handle)}

    absent = [gis for gis in gis_domains if gis not in measured]
    if absent:
        raise ValueError(
            f"relocated domains {absent} are absent from {path.name}")

    unmoved = {gis: measured[gis]["classification"] for gis in gis_domains
               if measured[gis]["classification"] != "relocated"}
    if unmoved:
        raise ValueError(
            f"{path.name} classifies {unmoved} -- the two digitised lines are "
            f"copied or re-traced there, so they cannot measure a relocation")

    return {gis: round_to_cell(float(measured[gis]["mean_signed_landward_m"]))
            for gis in gis_domains}


# Rounding the displacements to whole cells, and what it cost at GIS 11

CELL_M = 10.0   # Barrier3D cell, m: a prescribed move is a whole number of these


def round_to_cell(displacement_m):
    """A displacement rounded to the nearest whole cell (half-up, sign-aware)."""
    import math
    sign = -1.0 if displacement_m < 0 else 1.0
    return sign * math.floor(abs(displacement_m) / CELL_M + 0.5) * CELL_M


def measured_displacement_m(gis):
    """The UNROUNDED measured displacement for one domain, for labels and
    reports that want to show the measurement beside the forcing."""
    path = INIT_ROOT / _RELOCATION_MEASUREMENT_FILE
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if int(row["domain"]) == gis:
                return float(row["mean_signed_landward_m"])
    raise KeyError(gis)


HATTERAS_ROAD_EVENTS = (
    RelocationEvent(
        year=1989,
        displacement_m=_measured_displacements((84, 85, 86, 87)),
        note="NC-12 relocated landward 1989, Pea Island (GIS 84-87)",
    ),
    RelocationEvent(
        year=1999,
        displacement_m=_measured_displacements((9, 10, 11, 12, 13, 14)),
        note="NC-12 relocated landward 1999, inter-village south (GIS 9-14)",
    ),
    BridgeEvent(
        year=2022,
        gis_domains=tuple(range(82, 89)),
        note="Jug Handle Bridge 2022; road removed GIS 82-88 -> unmanaged",
    ),
)

# The dune line moved with the 1999 relocation, a management action (2026-12-07, study
# experiments/2026-12-07-road-buxton-dune-move). Off unless the run sets dune_relocations (HAT_DUNE_RELOCATIONS).
# Rows and heights: Hannah's hand picks on the 2004 lidar (D1, D2 = the next landward cell), one row per profile,
# input_prep/4-mgmt-forcings/road_relocation/dune_relocation/HAT_dune_relocation_picks.py. The move is the domain's
# median D1 - 1996 D1. Staged as the lidar shows: GIS 11's new dune by early 2001 (moved before the 2001 storms),
# GIS 9, 10, 12 before Isabel (before the 2003 storms). GIS 13 keeps its dune (it came through Bonnie and Dennis);
# only its road moves (Hannah, 2026-12-07). GIS 14's dune was never rebuilt.
DUNE_MOVE_1999_FILE = "4-mgmt-forcings/road_relocation/dune_move_1999/new_dune_rows_2004.csv"
DUNE_MOVE_1999_SCHEDULE = {2001: (11,), 2003: (9, 10, 12)}


def dune_move_schedule():
    """DUNE_MOVE_1999_SCHEDULE, or HAT_DUNE_MOVE_SCHEDULE for a test ("2001:11;2003:9,10,12,13")."""
    raw = os.environ.get("HAT_DUNE_MOVE_SCHEDULE", "").strip()
    if not raw:
        return DUNE_MOVE_1999_SCHEDULE
    return {int(y): tuple(int(g) for g in gl.split(",")) for y, gl in
            (part.split(":") for part in raw.split(";") if part.strip())}


def hatteras_dune_events(path=None):
    """The 1999 dune-line move as DuneRelocationEvents, one per year of the schedule (dune_move_schedule)."""
    import numpy as np
    import pandas as pd
    df = pd.read_csv(path or INIT_ROOT / DUNE_MOVE_1999_FILE)
    events = []
    for year, gis_list in sorted(dune_move_schedule().items()):
        move, heights = {}, {}
        for g in gis_list:
            d = df[df.domain == g].sort_values("alongshore_profile")
            if len(d) != 50 or d[["d1_m", "d2_m"]].isna().any().any():
                raise ValueError(f"{DUNE_MOVE_1999_FILE}: GIS {g} needs 50 picked profiles")
            move[g] = int(round(float(np.median(d.move_rows))))
            heights[g] = d[["d1_m", "d2_m"]].to_numpy(float)
        events.append(DuneRelocationEvent(
            year=year, move_rows=move, heights_m=heights,
            note=f"dune line moved with the 1999 NC-12 relocation, GIS {', '.join(map(str, gis_list))}"))
    return tuple(events)


# The committee's alternative to the dune move (2026-12-07): the old front dune lowered to the post-Dennis 1999 dune
# (picked like fab_manual on the 1999 survey) before the 2000 storms, and NCDOT's new dune copied from the 2004 lidar
# into the interior as a ridge at Hannah's picks, staged as the lidar shows. Off unless the run sets dune_lower_ridge
# (HAT_DUNE_LOWER_RIDGE). Inputs: dune_relocation/HAT_lower_ridge_inputs.py.
LOWER_RIDGE_FILE = "4-mgmt-forcings/road_relocation/dune_move_1999/lower_ridge_inputs.npz"
LOWER_1999 = {2000: (9, 10, 11, 12, 13)}
RIDGE_1999_SCHEDULE = {2001: (11,), 2003: (9, 10, 12, 13)}


def hatteras_lower_ridge_events(path=None):
    """(lowering events, ridge events) for the 1999 Buxton relocation."""
    import numpy as np
    with np.load(path or INIT_ROOT / LOWER_RIDGE_FILE) as f:
        data = {k: f[k] for k in f.files}
    lower = tuple(DuneLoweringEvent(
        year=y, target_m={g: data[f"lower_m_{g}"] for g in gl},
        note=f"front dune lowered to the post-Dennis 1999 dune, GIS {', '.join(map(str, gl))}")
        for y, gl in sorted(LOWER_1999.items()))
    ridge = tuple(InteriorRidgeEvent(
        year=y, ridge_m={g: np.where(data[f"ridge_rows_{g}"], data[f"lidar_2004_{g}"], np.nan) for g in gl},
        first_row={g: data[f"first_row_{g}"] for g in gl},
        note=f"NCDOT dune copied from the 2004 lidar into the interior, GIS {', '.join(map(str, gl))}")
        for y, gl in sorted(RIDGE_1999_SCHEDULE.items()))
    return lower, ridge


# November's option 3 (HAT_dune_collision.py `_reloc_flat_ridge`, 2026-11-20) as pipeline events, to rerun it on other
# dunes (Hannah, 2026-12-07): GIS 10-12 dune cells taller than their 1999 post-Dennis lidar crest
# (3-survey-crests/survey_dune_crests.csv, ok cells) scaled down to it after the 1999 storms; a 2-cell ridge just
# seaward of the road before the 2001 storms at the median 2004 independent crest. Off unless dune_nov_flat_ridge.
NOV_FLAT_GIS, NOV_RIDGE_CREST_M_NAVD88 = (10, 11, 12), {10: 6.02, 11: 6.53, 12: 5.87}
MHW_NAVD88_M = 0.36                                 # m, as HAT_dune_collision.py


def hatteras_nov_flat_ridge_events():
    """(lowering event, road-ridge event) of November's option 3."""
    import numpy as np
    import pandas as pd
    s = pd.read_csv(INIT_ROOT / "1-barrier3d-domains" / "1996-start" / "3-survey-crests" / "survey_dune_crests.csv")
    s = s[(s.survey.astype(str) == "1999") & (s.status == "ok") & s.gis.isin(NOV_FLAT_GIS)]
    target = {}
    for g in NOV_FLAT_GIS:
        t = np.full(50, np.nan)
        grp = s[s.gis == g]
        t[grp.cell.to_numpy(int)] = grp.crest_m_navd88.to_numpy(float) - MHW_NAVD88_M
        target[g] = t
    return (DuneLoweringEvent(year=2000, target_m=target, scale=True,
                              note="GIS 10-12 dunes scaled to the 1999 lidar crest (November option 3)"),
            RoadRidgeEvent(year=2001, crest_m={g: c - MHW_NAVD88_M for g, c in NOV_RIDGE_CREST_M_NAVD88.items()},
                           note="2-cell ridge just seaward of NC-12, GIS 10-12 (November option 3)"))


def hatteras_nov_flat_measured_ridge_events():
    """November's GIS 10-12 flattening (2000) with the measured 2004 ridge at Hannah's picks in place of the road
    ridge (Hannah, 2026-12-07): GIS 9-13, staged as RIDGE_1999_SCHEDULE (GIS 11 2001; 9, 10, 12, 13 2003)."""
    return (hatteras_nov_flat_ridge_events()[0], *hatteras_lower_ridge_events()[1])


def hatteras_ridge_only_events(kind):
    """The NCDOT ridge alone, no dune lowering (Hannah, 2026-12-07: the ridge is documented). kind "measured": the
    2004 lidar ridge at Hannah's picks, GIS 9-13, staged; "road": November's 2-cell ridge in front of the road, GIS
    10-12, before the 2001 storms; "maintained": a 2-cell ridge rebuilt yearly; "measured_maintained": the measured
    2004 ridge rebuilt yearly (hatteras_measured_maintained_ridge_events)."""
    if kind == "measured":
        return hatteras_lower_ridge_events()[1]
    if kind == "measured_maintained":
        return hatteras_measured_maintained_ridge_events()
    if kind == "road":
        return (hatteras_nov_flat_ridge_events()[1],)
    if kind == "maintained":
        return hatteras_maintained_ridge_events()
    raise ValueError(f"ridge_only must be measured, road, maintained or measured_maintained, not {kind!r}")


MAINTAINED_RIDGE_END_YEAR = 2025
MAINTAINED_RIDGE_CREST_M_MHW = 5.0


def hatteras_measured_maintained_ridge_events():
    """The measured 2004 NCDOT ridge (the lidar dune at Hannah's picks, GIS 9-13, as `measured`) built on
    RIDGE_1999_SCHEDULE and rebuilt before every later year's storms, raise-only (Hannah, 2026-12-09: "yes run all
    three", test 3: a ridge like the lidar's, ~50 m wide at 5-7 m MHW, in place of the 2-cell maintained ridge).
    One InteriorRidgeEvent per year, each carrying every domain built by then."""
    from dataclasses import replace
    staged = hatteras_lower_ridge_events()[1]
    built = {}
    out = []
    for y in range(min(e.year for e in staged), MAINTAINED_RIDGE_END_YEAR + 1):
        new = [e for e in staged if e.year == y]
        for e in new:
            built.update({g: (e.ridge_m[g], e.first_row[g]) for g in e.ridge_m})
        out.append(replace(staged[0], year=y, ridge_m={g: v[0] for g, v in built.items()},
                           first_row={g: v[1] for g, v in built.items()},
                           note=f"measured 2004 NCDOT ridge, GIS {', '.join(map(str, sorted(built)))}"
                                + (" (built)" if new else " (rebuilt)")))
    return tuple(out)


def hatteras_maintained_ridge_events():
    """NCDOT's new dune line in front of the relocated NC-12, kept up every year (Hannah, 2026-12-08): the old front
    dune is abandoned and left to the storms (so its overwash, and the shoreline retreat it drives, stay in the
    model), and a 2-cell ridge just seaward of the road is built to a crest and rebuilt each year after, raise-only,
    as NCDOT's dune maintenance (CAMA permit 86-99 from Sep 1999; rebuilds 1-2 times a year). Built on
    RIDGE_1999_SCHEDULE (GIS 11 before the 2001 storms, GIS 9, 10, 12, 13 before 2003's, i.e. before Isabel), or
    HAT_DUNE_MOVE_SCHEDULE when set; one RoadRidgeEvent per year, applied before that year's storms, so each is the
    rebuild after the year before. Crest HAT_RIDGE_CREST_MHW (m MHW; default 5.0, the 2026-12 base runs'; until
    2026-12-15 it was the road dune design height, 3.94, and GIS 13 was left out)."""
    crest = float(os.environ.get("HAT_RIDGE_CREST_MHW", "").strip() or MAINTAINED_RIDGE_CREST_M_MHW)
    schedule = dune_move_schedule() if os.environ.get("HAT_DUNE_MOVE_SCHEDULE", "").strip() else RIDGE_1999_SCHEDULE
    built = {g: y for y, gs in schedule.items() for g in gs}
    return tuple(RoadRidgeEvent(year=y, crest_m={g: crest for g, y0 in built.items() if y0 <= y},
                                note=f"maintained NCDOT ridge, {crest:g} m MHW, in front of NC-12" +
                                     (" (built)" if y in built.values() else " (rebuilt)"))
                 for y in range(min(built.values()), MAINTAINED_RIDGE_END_YEAR + 1))


def ridge_only_record(kind):
    """(schedule, crests) of a dune_ridge_only run for its metadata, read off the events it applies: the year each
    domain's ridge is first built ("2001:11;2003:9,10,12"), and {gis: crest m MHW} for a ridge of one height, or
    "measured" for the 2004 lidar ridge. ("", "") with no ridge."""
    if not kind:
        return "", ""
    built, crests = {}, {}
    for event in hatteras_ridge_only_events(kind):
        road = isinstance(event, RoadRidgeEvent)
        for g in event.crest_m if road else event.ridge_m:
            built.setdefault(g, event.year)
            crests[str(g)] = round(float(event.crest_m[g]), 2) if road else "measured"
    schedule = ";".join(f"{y}:{','.join(str(g) for g in sorted(built) if built[g] == y)}"
                        for y in sorted(set(built.values())))
    return schedule, "measured" if "measured" in crests.values() else crests


# Report-only check: a relocated setback against the measured 2004 setback


def _relocation_check(period_start=2004):
    """Reads the measured setback for every domain a relocation event moves.

    The domain list is taken from HATTERAS_ROAD_EVENTS rather than retyped, so
    adding a relocation adds its cross-check automatically.

    Args:
        period_start: Start year whose road_setback_file supplies the measured
            values. Both relocation events precede 2004, so period 2 is the
            first same-year measurement that postdates them.

    Returns:
        A {gis: measured_setback_m} dict.

    Raises:
        ValueError: If a relocated domain is absent from the setback file.
            load_road_setbacks fills an absent domain with 0.0, which would
            read here as "the road sits on the dune line" -- a plausible-
            looking number for a measurement that was never made.
    """
    path = INIT_ROOT / HATTERAS_PERIODS[period_start]["road_setback_file"]
    setbacks, missing = load_road_setbacks(
        path, HATTERAS_DOMAINS,
        HATTERAS_FIRST_ROAD_DOMAIN, HATTERAS_LAST_ROAD_DOMAIN)

    relocated = sorted({gis for event in HATTERAS_ROAD_EVENTS
                        if isinstance(event, RelocationEvent)
                        for gis in event.displacement_m})
    absent = sorted(set(relocated) & set(missing))
    if absent:
        raise ValueError(
            f"relocated domains {absent} are not in {path.name}, so their "
            f"cross-check would report 0.0 m as a measured setback")

    return {gis: float(setbacks[HATTERAS_DOMAINS.gis_to_pad(gis)])
            for gis in relocated}


HATTERAS_RELOCATION_CHECK_2004 = _relocation_check()

# Beach nourishment

# Nourishment projects (Hatteras_Management_Timelines.xlsx); volumes in yd3, spread over the domains
HATTERAS_NOURISHMENT_PROJECTS = (
    NourishmentProject(
        name="Rodanthe emergency fill",
        year=2014,
        # GIS 82-88 since 2026-10-04 (was 84-89), from the 2013 USACE notice: 2.13 mi "from 1.5 miles north of the
        # Pea Island NWR border into the Mirlo Beach community to just north of the Rodanthe pier"; the north limit
        # falls ~380 m into GIS 88, the south at the GIS 82 south edge. The CoastSat change agrees (nourishment/4-extent-checks/reported_limits)
        gis_domains=tuple(range(82, 89)),
        volume_cubic_yards=1_620_000,
        note="Mirlo Beach S-curves, 2.13 mi from 1.5 mi north of the Pea Island refuge border south into Mirlo Beach",
    ),
    NourishmentProject(
        name="Buxton beach nourishment",
        year=2017,
        # Placed 2017-06-21 to 2018-02-27 (~46% by Nov 2017); fired in the start year. Same 2.9 mi as 2022
        # GIS 6-16 since 2026-10-04: southernmost groin ~200 m into GIS 6, Haulover Day Use Area ~150 m into GIS 16
        # Observed sand from the GIS 6 end moved south past the groin to GIS 4-5 within ~1 yr; the model keeps it at
        # GIS 6. Kept as reported, the mismatch reported (2026-10-05; 4-mgmt-forcings/README.md)
        gis_domains=tuple(range(6, 17)),
        volume_cubic_yards=2_600_000,
        note="Haulover Day Use Area to the lighthouse groin, 2.9 mi; Outer Banks Voice 2018-03-01",
    ),
    NourishmentProject(
        name="Buxton shore protection",
        year=2022,
        # Haulover Day Use Area to the lighthouse groin field, the 2017 footprint: GIS 6-16 since 2026-10-04 (was 6-15)
        gis_domains=tuple(range(6, 17)),
        volume_cubic_yards=1_200_000,
        note="Extends north out of Buxton village (7-8) into the road corridor",
    ),
    NourishmentProject(
        name="Avon shore protection",
        year=2022,
        # Avon: 3,000 ft north of the pier south to the village boundary, GIS 21-28
        gis_domains=tuple(range(21, 29)),
        volume_cubic_yards=1_000_000,
        note="Due East Rd to Askins Creek N Dr; inside the Avon zone (21-31)",
    ),
)

# Overwash filter for developed ground, a PERCENT: 40, the residential end of Rogers et al. (2015).
# Rodanthe village (GIS 77-83) 90, the commercial end, since 2026-11-04: at 40 the 2009-2025 test retreated the
# village shoreline ~53 m against CoastSat's ~22 m; at 90, ~28 m (dune-collision/4-hindcast/8-other-forcings/
# village_overwash_position_2009_2025.png). NCDOT and the county bulldoze overwash off the roads toward the beach.
HATTERAS_BEACH_DUNE = BeachDuneConfig(
    community_overwash_filter_pct=40.0,
    default_overwash_filter_pct=0.0,
    overwash_to_dune_pct=9.0,
    zone_overwash_filter_pct=((77, 83, 90.0),),   # Rodanthe
)
