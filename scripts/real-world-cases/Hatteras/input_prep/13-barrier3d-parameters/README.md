# 13-barrier3d-parameters — Barrier3D parameters fitted to Hatteras

Code for the workspace's `data/hatteras_init/13-barrier3d-parameters/` (D:). Step folders match D:.

| file | what |
|---|---|
| `HAT_run_b3d_params.py` | runs the hindcast with Barrier3D parameters overridden for one run (`HAT_B3D_PARAMS="C1=25.1,C2=3.97"`) |
| `b3d_routing_gate.py` | test-only overwash routing changes, applied by `HAT_run_b3d_params.py` with `HAT_B3D_ROUTING_GATE=1` |
| `1-dune-loss-c1c2/refit_c1c2_template.py` | standalone template to refit C1/C2 on anyone's before/after storm data (to share) |
| `1-dune-loss-c1c2/1-methods/` | `HAT_c1c2_methods_figures.py`: workflow and method figures |
| `1-dune-loss-c1c2/2-lidar-fit/` | `HAT_dune_loss_fit.py` (the fit; `--all` = Goldstein and Moore style), `HAT_dune_loss_validation.py` (storm lidar pairs) |
| `1-dune-loss-c1c2/3-model-tests/` | `HAT_c1c2_validation_scores.py`, `HAT_c1c2_results_figures.py` and the A vs C / position change figures; `HAT_c1c2_position_change_B.py`: default vs fit position change under wave option B |
| `1-dune-loss-c1c2/4-gifs/` | `HAT_c1c2_overwash_gif.py`: old vs new overwash GIFs per domain |

Moved here 2026-12-17 from `hatteras_ms/experiments/dunes/`. The scripts find each other and
`hatteras_ms/experiments/storms/` by path, so keep the step folder names.
