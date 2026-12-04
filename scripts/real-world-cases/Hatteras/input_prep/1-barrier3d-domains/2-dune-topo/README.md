# 2-dune-topo: DEM -> each domain's Barrier3D dune and interior arrays

The steps that turn the gridded DEM of each 500 m GIS domain into the dune file and interior topography a
CASCADE / Barrier3D run loads. Outputs go to the product's `2-dune-topo/` folder on D:
(`<start>/2-dune-topo/<version>/`, versions listed by `site_layer/hat_topo_version.py`).
The folder above (`../README.md`) has the whole domain pipeline. Until 2026-12-04 these scripts sat in
`1-extraction/`, which now holds only `nodata_audit/`.

```
2-dune-topo/
  HAT_dune_topo_extractor.py     v3, the CURRENT dunes: hand-picked dune search window per domain
  variants/                      other ways to pick the dunes, tested against v3
    HAT_dune_topo_maxmed.py        v3_maxmed: back row = median of the dune window (2026-11-11)
    HAT_dune_topo_win8.py          v3_win8: fixed 8-cell search from the beach start (2026-11-11)
    first_above_berm/              Roya's first-cell-above-the-berm editor on Hatteras
                                   (fab_1996_pass1, fab_1996_pass2), by step:
      editor/                        open_editor.py + .bat launchers, the editor, road masks
      inputs/                        arrays, road and aerials into the editor's layout (once per start)
      outputs/                       export -> version, review PDF, start atlas, island grids,
                                     the lab template's zip
      original/                      her files as she sent them
    first_above_berm_template/     the same editor for the lab, any island; scripts numbered by step
```

| what you want | run |
|---|---|
| the v3 dunes (pick windows / extract) | `HAT_dune_topo_extractor.py` (MODE in its CONFIG) |
| review the first-above-berm dunes | double-click `variants/first_above_berm/editor/open_editor_1996_window.bat` |
| turn a finished review into a version the runs load | `variants/first_above_berm/outputs/HAT_first_above_berm_to_version.py` |
| the review PDF for a peer | `variants/first_above_berm/outputs/HAT_first_above_berm_review_pdf.py --label "pass 2"` |
| send the editor to a labmate | `variants/first_above_berm/outputs/HAT_first_above_berm_template_zip.py`, then send `D:/research/UNC/lab_share/first_above_berm_template.zip` |
| check the no-data cells | `../1-extraction/nodata_audit/` (its README) |

A run picks a dune version with `HAT_TOPO_VERSION_1996_START=<version>` (or the `_START` variants in
`dune-collision/4-hindcast/1-calibration-1996-2009/HAT_dune_collision.py`); CURRENT stays v3.
