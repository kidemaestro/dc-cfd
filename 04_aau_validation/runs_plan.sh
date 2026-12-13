#!/bin/bash
# The planned runs, one solver job at a time (see PREREG.md). Usage: ./runs_plan.sh all | idle | loads | sens | grid
set -u
PY=/home/user/dc-cfd/.venv/bin/python
cd "$(dirname "$0")"
run() { echo "=== $1 $(date -u +%H:%M:%S)"; $PY run_aau.py --name "$1" "${@:2}" 2>&1 | grep -v "^$" | tail -16; }
idle()  { run aau_idle; }                       # the pre-registered primary case: 0.05 m, 15,000 iterations
loads() { run aau_p100 --set period=p100; run aau_p25 --set period=p25; run aau_p50 --set period=p50; run aau_p75 --set period=p75; }
sens() {                                        # sensitivities on idle, 0.1 m mesh (not scores)
    S="--set mesh.cell_size=0.1 --set solver.iterations=10000"
    run d1_ff_eb $S --set fan_coils.airflow=full_face --set fan_coils.supply_temperature=energy_balance
    run s2_ff    $S --set fan_coils.airflow=full_face
    run s1_tm    $S --set fan_coils.airflow=time_mean --set fan_coils.supply_temperature=time_mean
    run s2_q125  $S --set fan_coils.airflow_scale=1.25
    run s2_q075  $S --set fan_coils.airflow_scale=0.75
    run s3_face  $S --set fan_coils.discharge=face
    run s3_umean $S --set fan_coils.jet_speed=mean
    run s5_blank $S --set blank_empty_fronts=true
    run s6_tab1  $S --set "servers.cabinet_power_W={R2: 1000, R3: 292, R4: 365, R5: 365, R6: 219}"
    run s9_bke   $S --set solver.turbulence_model=buoyantKEpsilon; }
grid() { run g075_idle --set mesh.cell_size=0.075; run g10_idle --set mesh.cell_size=0.1; }
case "${1:-}" in
  all)   idle; sens; loads; grid ;;
  idle)  idle ;;
  loads) loads ;;
  sens)  sens ;;
  grid)  grid ;;
  *) echo "usage: $0 all | idle | loads | sens | grid"; exit 1 ;;
esac
echo "=== done $(date -u +%H:%M:%S)"
