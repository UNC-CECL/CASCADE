# 12-dune-collision — the collision module's inputs

`HAT_collision_inputs.py` makes everything in the workspace's `data/hatteras_init/12-dune-collision/` (D:):

| action | writes | what |
|---|---|---|
| `toes` | `dune_toes.csv` | per survey, domain and 10 m cell on the 1996-start dune windows: crest, beach start and toe (maximum distance below the beach-start-to-crest line), plus the start's own arrays |
| `twl` | `twl_hourly_1996_2009.csv` | hourly total water level, Duck gauge + Stockdon R2% (slope 0.06), checked against the storm series' peaks |
| `calibrate` | `collision_calibration_cells.csv`, `collision_calibration.csv`, `figures/collision_calibration.png` | the Larson Cs fit on the cells the water never overtopped between surveys |
| `empirical` | `collision_empirical_fit.csv`, `collision_empirical.csv`, `figures/collision_empirical.png` | the Long et al. (2014) beach-width rule |

```
python scripts/real-world-cases/Hatteras/input_prep/12-dune-collision/HAT_collision_inputs.py toes
python scripts/real-world-cases/Hatteras/input_prep/12-dune-collision/HAT_collision_inputs.py twl
python scripts/real-world-cases/Hatteras/input_prep/12-dune-collision/HAT_collision_inputs.py calibrate
python scripts/real-world-cases/Hatteras/input_prep/12-dune-collision/HAT_collision_inputs.py empirical
```

Run them in that order: calibrate reads the toes and the TWL, and empirical reads calibrate's tables.
`twl_hourly_1996_2009_b0p085.csv` is the same series at slope 0.085: `twl(0.085, <0.085 storm summary>, "twl_hourly_1996_2009_b0p085.csv")`.

Moved here 2026-12-04 from the collision runner,
`modules/dune-collision/4-hindcast/1-calibration-1996-2009/HAT_dune_collision.py`. The runner imports these
functions and settings back, so its `toes`/`twl`/`calibrate`/`empirical` actions, and `H.survey_table()`,
`H.storm_table()` etc. in the other collision scripts, work as before. After the move, rerunning twl, calibrate,
empirical and toes into a scratch folder gave tables identical to the ones on D:. One change: calibrate and empirical
used to write their figures and `collision_empirical.csv` into the collision study folder; they now write them here.

The toe picker itself is `input_prep/9-dune-toes/HAT_dune_toes.py` (`crest_and_toe`); this stage applies it to every survey.
