#!/bin/bash
# Idle-period sensitivity runs on the 0.1 m debugging mesh, one solver job at a time.
set -u
PY=/home/user/dc-cfd/.venv/bin/python
cd "$(dirname "$0")"
run() { echo "=== $1 $(date -u +%H:%M:%S)"; $PY run_aau.py --name "$1" --set mesh.cell_size=0.1 "${@:2}" 2>&1 | grep -v "^$" | tail -12; }
run x01_idle
run x01_idle_tm   --set fan_coils.airflow=time_mean --set fan_coils.supply_temperature=time_mean
run x01_idle_q125 --set fan_coils.airflow_scale=1.25
run x01_idle_q075 --set fan_coils.airflow_scale=0.75
run x01_idle_ff   --set fan_coils.airflow=full_face
echo "=== done $(date -u +%H:%M:%S)"
