# History (kept for the record, not scores)

- `v1_code/`: the first version of the case, used for the smoke run and the exploration batch.
  Its fan-coil jet layer did not deliver the jet momentum (see the main README, "History of this folder").
- `x01_runs/`: the exploration batch with v1 (0.1 m cells, idle). Results only; raw solver output deleted.
- `explore_idle.sh`, `explore_idle.log`, `runs_smoke.log`: the scripts and logs of those runs.
- `tests_v2/`: two coarse test runs of the fixed model (0.1 m cells, 8,000 iterations), made before `PREREG.md`
  was written. `t_v2_idle` had the supply slot 1 cm below the face temperature sensors; `t_v2b_idle` has it moved.
