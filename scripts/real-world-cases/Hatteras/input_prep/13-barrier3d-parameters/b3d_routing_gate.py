"""
Two changes to Barrier3D's overwash flow routing, for a test run only (applied by HAT_run_b3d_params.py when
HAT_B3D_ROUTING_GATE=1; the Barrier3D repo is not edited).

Hannah, 2026-12-09: "yes run all three" (after finding sand carried over the 5 m maintained ridge at Buxton GIS 11
in storms whose run-up was 2.7-3.6 m MHW). Barrier3d.route_overwash passes the discharge from the dune gaps cell to
cell by slope alone, with no water level:
    1. water-level gate: a cell higher than the storm's Rhigh receives no discharge (the water cannot get onto
       ground above its own level). Barrier3d.update is changed only to hand Rhigh[n] to route_overwash.
    2. MaxUpSlope sign: in the all-uphill branch the slopes are negative, so `if S > MaxUpSlope` never fired and a
       rise steeper than MaxUpSlope gave negative discharge, added to the target cell before the next row clipped
       it; now `if abs(S) > MaxUpSlope` sends nothing there, as intended.
Both are made on Barrier3D's own source text (the installed barrier3d/barrier3d.py), so the rest of the routing is
exactly Barrier3D's; apply() fails loudly if the text it expects has changed.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-09
"""
from __future__ import annotations

import inspect
import re
import textwrap

import barrier3d.barrier3d as B3

GATE = """\
# HAT 2026-12-09 water-level gate: no discharge onto ground above the storm's Rhigh
if i > 0 and Elevation[TS, d + 1, i - 1] > Rgate:
    Q1 = 0.0
if Elevation[TS, d + 1, i] > Rgate:
    Q2 = 0.0
if i < (BarrierLength - 1) and Elevation[TS, d + 1, i + 1] > Rgate:
    Q3 = 0.0
"""
# -----------------------------------------------------------------------------


def _source(name):
    f = getattr(B3.Barrier3d, name)
    src = textwrap.dedent(inspect.getsource(getattr(f, "py_func", f)))
    return "\n".join(line for line in src.splitlines() if not line.lstrip().startswith("@"))


def _sub(src, pattern, new):
    """Replaces the one match of a regular expression; fails if there is not exactly one."""
    n = len(re.findall(pattern, src))
    if n != 1:
        raise RuntimeError(f"b3d_routing_gate: expected one match of {pattern!r} in Barrier3D's source, found {n}")
    return re.sub(pattern, new, src)


def _compile(src, name):
    ns = {}
    exec(compile(src, f"<b3d_routing_gate.{name}>", "exec"), B3.__dict__, ns)
    return ns[name]


def apply():
    # route_overwash: one more argument (the gate level), the gate, and the sign fix
    src = _source("route_overwash")
    src = _sub(src, r"(\n(\s+)inundation,\n\s+C)\):", r"\1,\n\2Rgate):")
    for k in "123":
        src = _sub(src, rf"if S{k} > MaxUpSlope:", f"if abs(S{k}) > MaxUpSlope:")
    m = re.search(r"\n( +)# Reduce Overwash Through Shrub Cells and Save", src)
    if m is None:
        raise RuntimeError("b3d_routing_gate: the shrub comment that marks the gate's place is gone")
    src = src[:m.start() + 1] + textwrap.indent(GATE, m.group(1)) + src[m.start() + 1:]
    route = B3.jit(nopython=True, error_model="numpy")(_compile(src, "route_overwash"))
    B3.Barrier3d.route_overwash = staticmethod(route)

    # update: pass the storm's Rhigh (dam above MHW, as Elevation) as the last argument
    src = _source("update")
    src = _sub(src, r"(\n(\s+)inundation,\n\s+C,)(\n\s+\))", r"\1\n\2Rhigh[n],\3")
    B3.Barrier3d.update = _compile(src, "update")
    return ["Barrier3D route_overwash: water-level gate (no flow onto cells above Rhigh) + MaxUpSlope sign fix"]
