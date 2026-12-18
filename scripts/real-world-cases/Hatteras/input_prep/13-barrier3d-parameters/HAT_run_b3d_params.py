"""
Run the Hatteras hindcast with Barrier3D changed for this run only: parameters, and/or the overwash routing fix.

    HAT_B3D_PARAMS="C1=0.5,C2=-11.3" <the usual HAT_* settings> python input_prep/13-barrier3d-parameters/HAT_run_b3d_params.py
    HAT_B3D_ROUTING_GATE=1 <the usual HAT_* settings> python input_prep/13-barrier3d-parameters/HAT_run_b3d_params.py

Hannah, 2026-12-09: "yes run both A and B" (the C1/C2 candidates from HAT_dune_loss_fit.py), then "yes run all
three" (the routing fix, b3d_routing_gate.py). HAT_hindcast.py copies data/hatteras_init/Hatteras-CASCADE-parameters.yaml
into the run folder before it builds the model; this wrapper writes HAT_B3D_PARAMS into that copy (key=value pairs,
numbers), applies b3d_routing_gate when HAT_B3D_ROUTING_GATE=1, and then runs HAT_hindcast.py unchanged. The shared
parameter file, HAT_hindcast.py and the Barrier3D repo are not touched. What was changed is printed and saved beside
the parameter copy as <run>-b3d_params.json.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-09
"""
from __future__ import annotations

import json
import os
import runpy
import shutil
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
HINDCAST = next(p for p in HERE.parents if (p / "hatteras_paths.py").exists()) / "hatteras_ms" / "HAT_hindcast.py"
# -----------------------------------------------------------------------------


def params():
    raw = os.environ.get("HAT_B3D_PARAMS", "").strip()
    out = {}
    for pair in filter(None, raw.split(",")):
        k, v = (s.strip() for s in pair.split("="))
        out[k] = float(v)
    return out


def main():
    p = params()
    gate = os.environ.get("HAT_B3D_ROUTING_GATE", "").strip() == "1"
    if not p and not gate:
        raise SystemExit("neither HAT_B3D_PARAMS nor HAT_B3D_ROUTING_GATE=1: nothing to change (run HAT_hindcast.py)")
    record = {**p}
    if gate:
        sys.path.insert(0, str(HERE))
        import b3d_routing_gate
        record["routing"] = b3d_routing_gate.apply()
        print(f"Barrier3D for this run only: {record['routing'][0]}", flush=True)
    real_copy = shutil.copyfile

    def copy_and_edit(src, dst, *a, **k):
        res = real_copy(src, dst, *a, **k)
        if str(dst).endswith("-parameters.yaml"):
            if p:
                d = yaml.safe_load(Path(dst).read_text(encoding="utf-8"))
                d.update(p)
                Path(dst).write_text(yaml.safe_dump(d, sort_keys=True), encoding="utf-8")
                print(f"Barrier3D parameters for this run only: {p}  -> {Path(dst).name}", flush=True)
            Path(str(dst).replace("-parameters.yaml", "-b3d_params.json")).write_text(json.dumps(record, indent=1))
        return res

    shutil.copyfile = copy_and_edit
    g = runpy.run_path(str(HINDCAST), run_name="__main__")
    if p:
        b = g["r"].cascade.barrier3d[len(g["r"].cascade.barrier3d) // 2]
        print("built model check: " + ", ".join(f"{k}={getattr(b, '_' + k, 'n/a')}" for k in p), flush=True)


if __name__ == "__main__":
    main()
