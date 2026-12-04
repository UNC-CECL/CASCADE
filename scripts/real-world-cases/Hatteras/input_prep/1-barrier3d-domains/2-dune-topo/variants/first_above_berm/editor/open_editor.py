"""
Open the first-above-berm editor for one Hatteras start in the browser, with one argument.

    python open_editor.py --start 1996        (or double-click open_editor_1996.bat / open_editor_2009.bat)

Fills in what the editor otherwise needs typed three times (HAT_FAB_START, --source-directory,
--dataset-year), makes the start's inputs first if they are missing, reopens the existing review (marks
are kept), lists the domains still to look at
(incomplete, or flagged and not reviewed) and opens on domain 1. Each start has its
own port, so both can be open at once: 1996 on http://127.0.0.1:8988, 2009 on http://127.0.0.1:8989.
The first launch per start also cuts the aerial photos shown above the map (HAT_first_above_berm_aerials.py).

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-11-30
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PORTS = {1996: 8988, 2009: 8989}

# Picks the rule gets wrong without leaving a profile incomplete, so N does not find them
ALSO_CHECK = {
    1996: {85: "profile 10: D1 is probably the Rodanthe pier"},
    2009: {},
}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--start", type=int, choices=sorted(PORTS), required=True)
    parser.add_argument("--window", action="store_true",
                        help="open in a desktop window instead of the browser (no image transfer; snappier)")
    parser.add_argument("--domain", type=int, help="open on this domain (default 1)")
    args = parser.parse_args()

    start = f"{args.start}-start"
    os.environ["HAT_FAB_START"] = start  # read by run_first_above_berm.py
    sys.path.insert(0, str(next(p for p in HERE.parents if (p / "site_layer").is_dir())))
    from site_layer.hat_topo_version import dune_topo_variant_dir

    source = dune_topo_variant_dir(start, "first_above_berm") / "elevation"
    if not source.is_dir():
        print(f"No inputs for {start} yet; making them in {source.parent}", flush=True)
        subprocess.run([sys.executable, str(HERE.parent / "inputs" / "HAT_first_above_berm_inputs.py"), "--start", start], check=True)
    if not (source.parent / "aerial" / "aerial_domain_90.png").is_file():
        print(f"No aerial photos for {start} yet; cutting them for all 90 domains (a few minutes, once)", flush=True)
        subprocess.run([sys.executable, str(HERE.parent / "inputs" / "HAT_first_above_berm_aerials.py"), "--start", start], check=True)

    print(f"\n{args.start} editor: http://127.0.0.1:{PORTS[args.start]}  (opens in your browser)")
    print("Keys: N next domain to look at | F next flagged profile in this domain | R reviewed | Left/Right previous/next domain | P pick D1 | L line: two clicks set D1 on every profile between | Z wide view | E exclude | I inspect"
          " | U undo | S save (clicks also autosave) | 1-4 reason for edits")
    for number, note in ALSO_CHECK[args.start].items():
        print(f"Also check domain {number}: {note}")
    print("Close: Ctrl+C here, or close this window.\n", flush=True)

    command = [sys.executable, "-u", str(HERE / "interactive_first_above_berm.py"),
               "--source-directory", str(source), "--dataset-year", str(args.start),
               *([] if args.window else ["--browser", "--browser-port", str(PORTS[args.start])])]
    command += ["--domain", str(args.domain or 1), "--list-todo"]
    try:
        subprocess.run(command, check=True, cwd=HERE)
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
