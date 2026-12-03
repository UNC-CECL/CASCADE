"""
NC-12 for the first-above-berm editor from the Hatteras road masks, in place of the colleague's road_geojson.py.

run_first_above_berm.py calls load_road_line(road, polygons, number, shape, cell_size=, ocean_location=)
and uses three things of what it returns: .segments (a list of (k, 2) arrays of alongshore column x and
cross-shore row y, in the editor's array cells), .intersections(col) (the road's row positions on one
profile) and .in_interior(starts, n_rows, n_cols) (the same line with each profile's interior start
subtracted). Her version cut a road GeoJSON with the domain polygons; here the road comes already
rasterized per domain: road/nc12_<vintage>_masks.npz from HAT_first_above_berm_inputs.py, the extractor's
masks turned and flipped onto the editor's frame. The road is the centre of each run of road cells along a
profile, so a crossing sits mid-pavement as a line would. `polygons` is not needed (the masks are per
domain already) and is ignored. GIS 1-7 (Cape Point) have no road cells: the editor draws no road there.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-11-30
"""
from __future__ import annotations

from pathlib import Path

import numpy as np


class RoadLine:
    def __init__(self, crossings: dict[int, list[float]], n_cols: int):
        self.crossings = {c: list(v) for c, v in crossings.items() if v}
        self.n_cols = n_cols
        self.segments = self._segments()

    def _segments(self) -> list[np.ndarray]:
        # Join neighbouring profiles that each have one crossing; anything else stands alone
        segments, run = [], []
        for col in range(self.n_cols):
            rows = self.crossings.get(col, [])
            if len(rows) == 1:
                run.append((col, rows[0]))
                continue
            if run:
                segments.append(np.array(run, dtype=float))
                run = []
            segments.extend(np.array([[col, r]], dtype=float) for r in rows)
        if run:
            segments.append(np.array(run, dtype=float))
        return segments

    def intersections(self, col: int) -> list[float]:
        return list(self.crossings.get(int(col), []))

    def in_interior(self, starts, n_rows, n_cols) -> "RoadLine":
        starts = np.asarray(starts, dtype=float).ravel()
        return RoadLine({c: [r - starts[c] for r in rows] for c, rows in self.crossings.items() if c < len(starts)},
                        n_cols)


def load_road_line(road_geometry, domain_polygons, number, shape, *, cell_size=10, ocean_location="top"):
    if ocean_location != "top":
        raise ValueError("the Hatteras road masks are stored ocean-at-top only")
    with np.load(Path(road_geometry)) as masks:
        mask = masks[f"domain_{int(number)}"].astype(bool)
    if mask.shape != tuple(shape):
        raise ValueError(f"road mask for domain {number} is {mask.shape}, elevation is {tuple(shape)}")
    crossings = {}
    for col in range(mask.shape[1]):
        rows = np.flatnonzero(mask[:, col])
        if rows.size:
            breaks = np.flatnonzero(np.diff(rows) > 1) + 1
            crossings[col] = [float(run.mean()) for run in np.split(rows, breaks)]
    return RoadLine(crossings, mask.shape[1])
