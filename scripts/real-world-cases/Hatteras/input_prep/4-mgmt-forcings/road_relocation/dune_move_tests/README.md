# dune_move_tests

How to represent the dunes when NC-12 north of Buxton (GIS 9-14) was relocated in 1999. Moved here from
`dune-collision/4-hindcast/3-on-vs-off/` on 2026-12-01: these runs have the collision module off, so they test the
management forcing, not the module. Write-up: `dune-collision/4-hindcast/TESTING_2026-11-09_to_11.md`, sections 23,
26 and 28. **Not decided** which option is used (Hannah leans to (2); pending Laura).

The three options (runs through `dune-collision/4-hindcast/1-calibration-1996-2009/HAT_dune_collision.py`, where
`dune_shift`, `flatten_and_ridge` and `_buxton_steps` live):
1. Road only (`_reloc`)
2. Shift recorded as shoreline retreat (`_reloc_shift14_retreat`)
3. Lowered + ridge (`_reloc_flat_ridge`)

| Script | What it draws |
|---|---|
| `HAT_dune_move_tests.py` | the three options against CoastSat (2e, 2f) |
| `HAT_dune_move_schematic.py` | cross-section schematic of the three (2g) |
| `HAT_shift_as_retreat_position.py` | the shift as retreat, position change (2b) |
| `HAT_shift_vs_observed.py` | the road displacement against observed change (2) |
| `HAT_road_relocation_test.py` | relocation on/off, dune shift designs, flatten, slope/Hs modes |

They import helpers from `dune-collision/4-hindcast/3-on-vs-off/` (put on `sys.path` at the top of each script).
Figures are still written to their old D: folders (`dune-collision/4-hindcast/meetings/2026-11-24-laura-questions/`
and `5-road/road-relocation-1999/`). `HAT_shift_retreat_designs.py` (the shift on every collision design) stayed in
the collision folder.
