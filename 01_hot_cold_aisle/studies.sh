#!/bin/bash
# Re-creates every simulation shown on the viewer page. On the 4 cores they were made on, a run at
# the default settings took 11 to 25 minutes, the two fine-mesh runs about 50 minutes each and each
# 10,000-iteration run 21 to 31 minutes: about 11 hours for everything. Run from this folder:
#
#     PY=~/dc-venv/bin/python bash studies.sh              # scenarios and checks (about 9 hours)
#     PY=~/dc-venv/bin/python bash studies.sh scenarios    # the scenario runs only (about 3.5 hours)
#     PY=~/dc-venv/bin/python bash studies.sh checks       # the verification runs only (about 5.5 hours)
#     PY=~/dc-venv/bin/python bash studies.sh long         # the five 10,000-iteration runs behind the run-length,
#                                                          # return-grille and late-shift checks (about 2.2 hours)
#
# PY is the Python that has the packages of requirements.txt (in Docker: PY=python3).
# Each line is "<run name>|<options for run.py>". A run that already has a result is skipped, whatever
# settings it was made with, so the script can be stopped and started again. To redo a run, delete its
# folder under runs/ first. Add --keep-data to a line to keep the raw OpenFOAM output of that run (about
# 650 MB at the default mesh and run length). The script needs about 5.5 GB of free disk while it runs.
PY="${PY:-python3}"
cd "$(dirname "$0")" || exit 1
if ! $PY -c 'import numpy, scipy, yaml, matplotlib, pyvista' >/dev/null 2>&1; then
  echo "This Python ($PY) lacks the packages of requirements.txt. Start the script as:  PY=~/dc-venv/bin/python bash studies.sh"
  exit 1
fi
set -f    # the options below contain [ ] and must reach run.py as written

SCENARIOS=(
  "baseline|"
  "legacy|--set special_racks=[]"
  "ai14|--set special_racks.0.power_kw=14.3"
  "ai29|--set special_racks.0.power_kw=28.6"
  "air7p5|--set cooling.supply_airflow_m3s=7.5"
  "air8p5|--set cooling.supply_airflow_m3s=8.5"
  "air10|--set cooling.supply_airflow_m3s=10.0"
  "cac|--set containment=cold_aisle"
  "hac|--set containment=hot_aisle"
  "cac_air7p5|--set containment=cold_aisle --set cooling.supply_airflow_m3s=7.5"
  "rdhx|--set special_racks.0.rear_door_fraction=0.8"
  "liq135|--set special_racks.0.power_kw=135 --set special_racks.0.liquid_fraction=0.9 --set special_racks.0.delta_t=15"
  "liq227|--set special_racks.0.power_kw=227 --set special_racks.0.liquid_fraction=0.96 --set special_racks.0.delta_t=15"
  # liquid racks: the higher vendor air share (15 %) and the air-side temperature rise
  "liq135_l85|--set special_racks.0.power_kw=135 --set special_racks.0.liquid_fraction=0.85 --set special_racks.0.delta_t=15"
  "liq155_l85|--set special_racks.0.power_kw=155 --set special_racks.0.liquid_fraction=0.85 --set special_racks.0.delta_t=15"
  "liq135_dt10|--set special_racks.0.power_kw=135 --set special_racks.0.liquid_fraction=0.9 --set special_racks.0.delta_t=10"
  "liq135_dt20|--set special_racks.0.power_kw=135 --set special_racks.0.liquid_fraction=0.9 --set special_racks.0.delta_t=20"
)

CHECKS=(
  # floor-tile model: open area, on the legacy room (40 % is the legacy run itself) and on the baseline
  "leg25|--set special_racks=[] --set tiles.open_fraction=0.25"
  "leg56|--set special_racks=[] --set tiles.open_fraction=0.56"
  "leg100|--set special_racks=[] --set tiles.open_fraction=1.0"
  "base_t25|--set tiles.open_fraction=0.25"
  "base_t56|--set tiles.open_fraction=0.56"
  # floor-tile model: the settings nobody has pinned down (layer thickness, strength), and the mesh
  "leg25_h10|--set special_racks=[] --set tiles.open_fraction=0.25 --set tiles.jet_height=0.10"
  "leg25_h30|--set special_racks=[] --set tiles.open_fraction=0.25 --set tiles.jet_height=0.30"
  "leg25_c16|--set special_racks=[] --set tiles.open_fraction=0.25 --set tiles.momentum_factor=1.6"
  "leg25_m15|--set special_racks=[] --set tiles.open_fraction=0.25 --set mesh.cell_size=0.15"
  "leg25_m075|--set special_racks=[] --set tiles.open_fraction=0.25 --set mesh.cell_size=0.075 --set solver.iterations=8000"
  # the same two settings with the 40 % tiles of the scenarios, legacy room and baseline
  "legacy_h30|--set special_racks=[] --set tiles.jet_height=0.30"
  "legacy_c16|--set special_racks=[] --set tiles.momentum_factor=1.6"
  "base_h30|--set tiles.jet_height=0.30"
  "base_c16|--set tiles.momentum_factor=1.6"
  # rack fan stiffness and turbulence model
  "base_dp150|--set solver.rack_pressure_drop_pa=150"
  "base_dp600|--set solver.rack_pressure_drop_pa=600"
  # The RNG run does not pass the start-up test at 6,000 iterations; at 10,000 its result moves by only 0.08 K rms
  # (verification/flagged_at_6000_iterations/base_rng.json holds the 6,000-iteration result).
  "base_rng|--set solver.turbulence_model=RNGkEpsilon --set solver.iterations=10000"
  # heat mixing (turbulent Prandtl number) and the solver's relaxation factors
  "base_prt1|--set solver.turbulent_prandtl=1.0"
  "base_rx|--set solver.relaxation=[0.3,0.7,0.8,0.7]"
  # mesh on the baseline (0.10 m is the baseline run itself). A finer mesh takes longer to
  # settle, so the 0.075 m runs get 8,000 iterations. m15 keeps its raw data for the transient check.
  "m15|--set mesh.cell_size=0.15 --keep-data"
  "m075|--set mesh.cell_size=0.075 --set solver.iterations=8000"
)

# The same room run for 10,000 iterations with a snapshot every 100, once as it is and once with the
# pressure condition on the return grilles that was used before the review (pressure_datum=floor).
# verification/sampling_study.py then measures the solver memory, the run length needed and the difference.
# The three runs with more supply air are the open rooms that wander most; they are run long as well, to
# see whether their 6,000-iteration results shift later (the old return-grille setting did).
LONG=(
  "baseline_long|--set solver.iterations=10000 --set solver.snapshot_every=100 --set solver.snapshots=61"
  "href0_long|--set solver.pressure_datum=floor --set solver.iterations=10000 --set solver.snapshot_every=100 --set solver.snapshots=61"
  "air7p5_long|--set cooling.supply_airflow_m3s=7.5 --set solver.iterations=10000 --set solver.snapshot_every=100 --set solver.snapshots=61"
  "air8p5_long|--set cooling.supply_airflow_m3s=8.5 --set solver.iterations=10000 --set solver.snapshot_every=100 --set solver.snapshots=61"
  "air10_long|--set cooling.supply_airflow_m3s=10.0 --set solver.iterations=10000 --set solver.snapshot_every=100 --set solver.snapshots=61"
)

case "${1:-all}" in
  scenarios) LIST=("${SCENARIOS[@]}") ;;
  checks)    LIST=("${CHECKS[@]}") ;;
  long)      LIST=("${LONG[@]}") ;;
  all)       LIST=("${SCENARIOS[@]}" "${CHECKS[@]}") ;;
  *)         echo "usage: bash studies.sh [all|scenarios|checks|long]"; exit 1 ;;
esac

for spec in "${LIST[@]}"; do
  name="${spec%%|*}"; args="${spec#*|}"
  if [ -f "runs/$name/result.json" ]; then echo "== $name: already done, skipped"; continue; fi
  echo "== $name"
  # shellcheck disable=SC2086
  $PY run.py --name "$name" $args || echo "!! $name failed, continuing"
done

case "${1:-all}" in
  all|checks)
    # needs the raw output of m15 (kept by --keep-data above); it leaves runs/m15_transient (about 0.7 GB)
    if [ -f runs/m15/constant/polyMesh/owner ] && [ -d runs/m15/6000 ] && [ ! -f verification/transient_m15.csv ]; then
      echo "== time-accurate cross-check on m15"
      $PY verification/transient_check.py --run m15 --seconds 120
    elif [ -f verification/transient_m15.csv ]; then
      echo "== time-accurate cross-check: verification/transient_m15.csv exists, skipped."
      echo "   To repeat it, delete that file and runs/m15, then run this script again (m15 is re-run with its raw data kept)."
    else
      echo "== time-accurate cross-check: skipped, runs/m15 has no raw solver data (delete runs/m15 and run this script again)."
    fi ;;
  long)
    done_long=()
    for r in baseline_long href0_long air7p5_long air8p5_long air10_long; do
      [ -f "runs/$r/result.json" ] && done_long+=("$r")
    done
    if [ ${#done_long[@]} -gt 0 ]; then
      echo "== run length, solver memory, start-up test trial and paired comparison"
      extra=()
      [ -f runs/baseline/result_raw.json ] && [ -f runs/baseline_long/result.json ] && extra+=(--early baseline)
      [ -f runs/baseline_long/result.json ] && [ -f runs/href0_long/result.json ] && extra+=(--pair baseline_long href0_long)
      $PY verification/sampling_study.py "${done_long[@]}" "${extra[@]}"
    else
      echo "!! no long run finished, nothing to analyse"
    fi ;;
esac
echo "All done. Build the viewer data with:  $PY ../viewer/build_data.py"
