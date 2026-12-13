# Pre-registration: Aalborg server room validation

Frozen 2026-12-12 21:33 UTC, before any scored run. Nothing below was changed after the first scored run started.
Any later change to code or settings is listed at the end of this file, with its reason and its effect.

## What is scored

- **Primary case:** `aau_idle`, the idle steady window, with the settings in `aau_params.yaml` as hashed below.
  The mesh is 0.05 m, with 15,000 iterations. The last 40 saved states (every 100 iterations) are averaged.
- **Load cases:** `aau_p25`, `aau_p50`, `aau_p75` and `aau_p100`. They use the same settings and change only `period`.
- **Primary number:** mean absolute error (MAE) of the rack-mean inlet temperature over racks 2 to 6.
  This is the paper's measure. Bias, RMSE and largest error of the same five values are reported with it.
- **Always reported next to it:**
  - all validation PT100 sensors, with and without rack 1;
  - every room anemometer, both as the speed of the mean velocity and with turbulence included;
  - both sensor orders for the two poles;
  - the server-front average per rack;
  - the change from idle to each load step;
  - the heat balance residual.
- **Never scored:** supply sensors and discharge anemometers (boundary values) and return sensors (closure inputs).

## Planned runs (in this order, one at a time)

`./runs_plan.sh all` runs these in order:

1. `aau_idle`, the primary case.
2. Sensitivities, all at 0.1 m with 10,000 iterations. These are not scores:
   - s1: time-mean closure;
   - s2: fan-coil airflow at 125 %, 75 % and the full face;
   - s3: whole-face discharge, and mean instead of momentum-weighted jet speed;
   - s5: all empty cabinet fronts blanked;
   - s6: Table 1 rack powers exactly;
   - s9: buoyantKEpsilon.
   `d1_ff_eb` is a post-hoc diagnostic. It runs the full-face airflow with the supply temperature closed on the
   measured returns, to test the speed against temperature inconsistency found during exploration.
3. The load cases `aau_p100`, `aau_p25`, `aau_p50` and `aau_p75` at 0.05 m.
4. The grid check: idle at 0.075 m and 0.1 m, with 15,000 iterations.

## Decision rules

1. The primary case stays primary, whatever the sensitivities score. No setting is tuned after a score is seen.
2. A run counts as settled when the tau flags in `result.json` are all true. If a scored run is not settled, it is
   reported as it is and flagged. Iterations may be raised only for every scored run alike, and that is disclosed.
3. If the primary number moves by more than 0.3 K between 0.075 m and 0.05 m, the result is called grid
   dependent. It is then not quoted without that caveat.
4. The comparison with the paper is shown side by side. The fan-coil closures differ, and the room speeds are
   compared as well. So no claim is made that this model is better than the paper's.
5. If a bug is found after this point, it is fixed and every affected run is repeated. The earlier result is
   kept and both are reported.
6. The HEATWISE Plate, Wall and PlateWall test files in the dataset were sealed before this work started
   (SHA-256 list kept at sealing). They are not opened for this study. They stay available for a later blind test.

## Hashes (SHA-256)

| File | SHA-256 |
|---|---|
| `aau_case.py` | `7b45ee4e280005d278d33532bb54f734015acfaaa3feab6cfff64b11dd15fdf0` |
| `aau_post.py` | `2691a75b55bf5330d0405976bb3e171421209f7b9af16eb22fd91cd5e605f3b5` |
| `run_aau.py` | `c0a57ae3843fb71237929eaac99192d1f5d04eda670a62a39b1ebfa86d5ffe6e` |
| `make_inputs.py` | `5eb74bc596551991d8735f6bb6e94bc88c9a30762e32bd80cb262ea6563f07c3` |
| `summarise.py` | `10b9c19ef62fa12a24a6655b3b223716b70af85641f32fba46a3164fafd26973` |
| `runs_plan.sh` | `8de694cfa3dba8a3ede9ef7dc0e87bec4ecd1702074805bb8e06aabb9ec77c8f` |
| `aau_params.yaml` | `e123dff3b80a8cdedd6a4b9fc07897a01be8645e5bbb88d5b5a4cba23f8ad436` |
| `../01_hot_cold_aisle/foamcase.py` | `0799ed347c8e2933a94da9e0f77045edfdcbaf0a0b9aef7a9508f57d2c544425` |
| `data/measured_idle.json` | `1358dad456c3e7fbcdca3ee513d565d09f3ae2837b3c038fe7ecb9c160e40793` |
| `data/measured_p100.json` | `e95ff55bd35a3f63186010e0312ff2a452da946ac794577aef265bc729189b16` |
| `data/measured_p25.json` | `99eca67b4f3297d5bb0462386beb41064fd6c4e020b3fa1065ee24dd35df751d` |
| `data/measured_p50.json` | `44bebdfa1688a5898cd7fb8df96b26ff430998ac2bee3cf2aff0ffe5b880aca3` |
| `data/measured_p75.json` | `b8e48127660369be5be9d830cc40798ba6e1c7346fc5f229bd4c689df0d1b8b2` |
| `data/paper_fig7b_digitised.json` | `9e15b5ab5f06dc55d57674be99af14ba5127183bf6cc77af69d2a9ca3199d9c7` |
| `data/sensors.csv` | `65ec63f01f8b939db24a67d841840676eeb5e425b8eac1a0aa199f3264a04b30` |

Software: OpenFOAM v1912 (Ubuntu package), buoyantSimpleFoam, run on 4 cores with simple decomposition.

## Changes after freezing

None so far.
