#!/bin/zsh
set -e
task_script_dir=${0:A:h}
task_python="${task_script_dir}/../../../../.venv/bin/python"
task_run="${task_script_dir}/../../../data/PeaIsland_init/Config_v2/Dune_topo_extended_seaward/nov11_runs/2011_table_v3_preserve_09_18"
exec "$task_python" "${task_script_dir}/interactive_first_above_berm.py" --run "$task_run" --browser --domain 1 "$@"
