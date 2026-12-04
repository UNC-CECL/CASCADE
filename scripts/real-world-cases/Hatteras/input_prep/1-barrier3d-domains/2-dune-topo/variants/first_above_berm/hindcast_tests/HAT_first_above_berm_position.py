"""
Shoreline position change alongshore for the first-above-berm starting dunes against the original (v3) start,
1996-2009, the dune collision module off: the runs of HAT_dune_collision.py's FAB_TEST variants (its
cal_step2_growth_noscrape_v3ref / _fab / _fab2 / _fab2dec02), which live in the experiments study
2026-12-02-dunes-first-above-berm-start/runs/.

    python HAT_first_above_berm_position.py [fab|fab2update|fab2v3]

fab         v3, review pass 1 and review pass 2 (updated 3 Dec 2026) together
fab2update  review pass 2 before (2 Dec) and after (3 Dec) the re-picks of domains 35, 49, 50, 63-66 and 81
fab2v3      v3 and review pass 2 (updated 3 Dec 2026)

Each draws three figures: smoothed (7-domain LOWESS), unsmoothed, and unsmoothed without the CoastSat transect dots,
with HAT_collision_on_off_position.figure (the run figures' style), into the study's figures/2-position-change/, the
captions under its supporting/. Moved out of HAT_collision_on_off_position.py on 2026-12-04: this is starting-dune
testing, not collision testing.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-04
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve()
_HAT_DIR = next(_p for _p in _HERE.parents if (_p / "hatteras_paths.py").exists())
sys.path.insert(0, str(_HAT_DIR / "modules" / "dune-collision" / "4-hindcast" / "3-on-vs-off"))
import HAT_collision_on_off_position as P  # noqa: E402  (puts the runner's folder on the path)
from hatteras_paths import WORKSPACE  # noqa: E402

FIG = (WORKSPACE / "output" / "raw_runs" / "experiments" / "2026-12-02-dunes-first-above-berm-start"
       / "figures" / "2-position-change")
CAPTION_BASE = "growth 0.02-0.04, groin 0.16, the road fix, no road rule, Rodanthe 40%, the dune collision module off; "
VIEWS = ((True, True, "", ""), (False, True, "_unsmoothed", " (unsmoothed)"),
         (False, False, "_unsmoothed_no_transects", " (unsmoothed)"))


# The starting dunes and interior from v3 against Roya's first-above-berm pick, hand reviewed twice (fab_1996_pass1,
# fab_1996_pass2; input_prep/1-barrier3d-domains/2-dune-topo/variants/first_above_berm/), module off, all three run on
# the same code the same day (2026-12-02; rerun 2026-12-03 with pass 2 updated in place, same results for v3 and pass 1)
def fab():
    runs = (("cal_step2_growth_noscrape_v3ref", "Model, original dunes (v3): tallest cell in each window", "#FDAE6B", 1.8),
            ("cal_step2_growth_noscrape_fab", "Model, first above berm, review pass 1", "#FD8D3C", 1.8),
            ("cal_step2_growth_noscrape_fab2", "Model, first above berm, review pass 2 (updated 3 Dec 2026)", "#D94801", 2.2))
    for smooth, transects, suffix, note in VIEWS:
        out, gis, ch = P.figure(
            1996, 2009, "HAT_dune_collision", runs,
            f"Shoreline position change, three starting dunes, 1996–2009{note}",
            FIG / f"first_above_berm_pass1_pass2_vs_v3_position_1996_2009{suffix}.png",
            CAPTION_BASE + "the starting dunes and interior from the 1996-start DEM: v3 (the highest cell in each "
            "domain's hand-picked window, both rows equal; light orange), or the first cell above the 1.7 m NAVD88 "
            "berm with the next cell landward as the back row, hand reviewed once (fab_1996_pass1; orange) or twice "
            "(fab_1996_pass2; dark orange), with NC-12's setback measured in each start's own arrays; pass 2 as "
            "updated on 3 Dec 2026 (domains 35, 49, 50, 63-66 and 81 re-picked). All three runs made on the same code "
            "on 2026-12-03.", smooth=smooth, transects=transects)
        print(f"wrote {out}")
        for a, b in (("fab", "v3ref"), ("fab2", "v3ref"), ("fab2", "fab")):
            d = np.asarray(ch[f"cal_step2_growth_noscrape_{a}"] - ch[f"cal_step2_growth_noscrape_{b}"])
            print(f"  {a} minus {b}{note}: mean {d.mean():+.1f} m, range {d.min():+.1f} (GIS {gis[d.argmin()]}) "
                  f"to {d.max():+.1f} m (GIS {gis[d.argmax()]})")


# Pass 2 updated in place on 2026-12-03 (domains 35, 49, 50, 63-66 and 81 re-picked, D1 40-60 m seaward) against
# pass 2 as it was on 2026-12-02 (the archived copy, variants/_archive/fab_1996_pass2_20261202), module off, both
# rerun on the same code the same day so the difference is the re-picks alone
FAB2_REPICKED = (35, 49, 50, 63, 64, 65, 66, 81)


def fab2update():
    runs = (("cal_step2_growth_noscrape_fab2dec02", "Model, review pass 2 as on 2 Dec 2026", "#FDAE6B", 1.8),
            ("cal_step2_growth_noscrape_fab2", "Model, review pass 2 updated 3 Dec 2026 (8 domains re-picked)",
             "#D94801", 2.2))
    for smooth, transects, suffix, note in VIEWS:
        out, gis, ch = P.figure(
            1996, 2009, "HAT_dune_collision", runs,
            f"Shoreline position change, review pass 2 before and after the 3 Dec 2026 re-picks, 1996–2009{note}",
            FIG / f"first_above_berm_pass2_update_vs_dec02_position_1996_2009{suffix}.png",
            CAPTION_BASE + "starting dunes the first cell above the 1.7 m NAVD88 berm with the next cell landward as "
            "the back row, hand reviewed twice: as on 2 Dec 2026 (light orange) and after domains 35, 49, 50, 63-66 "
            "and 81 were re-picked on 3 Dec 2026, front crest 40-60 m seaward (dark orange), each with NC-12's setback "
            "measured in its own arrays. Both runs made on the same code on 2026-12-03.",
            smooth=smooth, transects=transects)
        print(f"wrote {out}")
        d = np.asarray(ch["cal_step2_growth_noscrape_fab2"] - ch["cal_step2_growth_noscrape_fab2dec02"])
        g = np.asarray(gis)
        print(f"  updated minus 2 Dec{note}: mean {d.mean():+.1f} m, range {d.min():+.1f} (GIS {g[d.argmin()]}) "
              f"to {d.max():+.1f} m (GIS {g[d.argmax()]})")
        print("    re-picked domains: " + ", ".join(f"{n} {d[g == n][0]:+.1f}" for n in FAB2_REPICKED if (g == n).any()))
        rest = ~np.isin(g, FAB2_REPICKED)
        print(f"    all other domains: mean {d[rest].mean():+.1f} m, max |diff| {np.abs(d[rest]).max():.1f} m")


# The original starting dunes (v3) against review pass 2 as updated on 2026-12-03, module off, both on the same code
# the same day (2026-12-03)
def fab2v3():
    runs = (("cal_step2_growth_noscrape_v3ref", "Model, original dunes (v3): tallest cell in each window", "#FDAE6B", 1.8),
            ("cal_step2_growth_noscrape_fab2", "Model, first above berm, review pass 2 (updated 3 Dec 2026)",
             "#D94801", 2.2))
    for smooth, transects, suffix, note in VIEWS:
        out, gis, ch = P.figure(
            1996, 2009, "HAT_dune_collision", runs,
            f"Shoreline position change, original dunes and review pass 2, 1996–2009{note}",
            FIG / f"first_above_berm_pass2_updated_vs_v3_position_1996_2009{suffix}.png",
            CAPTION_BASE + "the starting dunes and interior from the 1996-start DEM: v3, the highest cell in each "
            "domain's hand-picked window with both rows equal (light orange), or the first cell above the 1.7 m NAVD88 "
            "berm with the next cell landward as the back row, hand reviewed twice and updated on 3 Dec 2026 "
            "(fab_1996_pass2; dark orange), with NC-12's setback measured in each start's own arrays. Both runs made "
            "on the same code on 2026-12-03.", smooth=smooth, transects=transects)
        print(f"wrote {out}")
        d = np.asarray(ch["cal_step2_growth_noscrape_fab2"] - ch["cal_step2_growth_noscrape_v3ref"])
        g = np.asarray(gis)
        print(f"  pass 2 minus v3{note}: mean {d.mean():+.1f} m, range {d.min():+.1f} (GIS {g[d.argmin()]}) "
              f"to {d.max():+.1f} m (GIS {g[d.argmax()]}); |diff| > 10 m at GIS "
              + (", ".join(str(n) for n in g[np.abs(d) > 10]) or "none"))


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("action", nargs="?", default="fab", choices=["fab", "fab2update", "fab2v3"])
    {"fab": fab, "fab2update": fab2update, "fab2v3": fab2v3}[ap.parse_args().action]()


if __name__ == "__main__":
    main()
