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

None to the code, settings or inputs, and nothing above this section has changed. This section is the only part
of the file edited after the first scored run: four clarifications were added on 13 December 2026, after the
primary run had been scored. They came from separate AI-agent checks of that run and of the write-up. The file as frozen is kept,
byte for byte, as `history/PREREG_frozen.md` (SHA-256 `d494518db5f89eef31e24edca7493409bd02600e28d1f8b0b52b0789119233cc`).

1. **Rule 2 cannot be met as worded.** In `01_hot_cold_aisle/post.py` the flags `tau_measured` and
   `tau_lower_bound` exclude each other, so "all tau flags true" holds for no run. A 4,000-iteration window
   measures the correlation time only if it is 133 iterations or less. The rule is not reworded or replaced.
   Every scored run is reported with both flags: the start-up test (`settling.settled`, which is also the
   "settled" column of `summarise.py`) and whether the correlation time was measured. `aau_idle` passes the
   start-up test, and its correlation time is only a lower bound (n_eff about 4.5), so it is flagged under a
   literal reading. Its window is static: no sensor moves by more than 0.006 K across it.
2. **Three files were missing from the hash table.** `aau_post.py` and `run_aau.py` import
   `01_hot_cold_aisle/post.py` (residuals, the start-up test and the sampling statistics) and
   `01_hot_cold_aisle/run.py` (helpers). Both were last changed on 12 December before the freeze (04:52 and
   03:32 UTC). Their hashes are recorded in every `result.json` and still match. `post.py` in turn imports
   `01_hot_cold_aisle/airpaths.py`, which the AAU code never calls (only `post.load()` uses it). It was last
   changed on 11 December (12:23 UTC); its hash is not in `result.json`, and the value below is from 13 December:

| File | SHA-256 |
|---|---|
| `../01_hot_cold_aisle/post.py` | `1f4f98f4780cf6a8ce29cd51123ebf01b828c1913b486bb6ff0e05a9933b8229` |
| `../01_hot_cold_aisle/run.py` | `5e914851aed60ccc31fcc826fcb543625ecf8dbd6ea5ff489c2655020a49e515` |
| `../01_hot_cold_aisle/airpaths.py` | `24509fc22a5d62bd47304f281f6caffe3b6c8613fec1c5d24c68980020f7a311` |

3. **Rule 6 names the wrong record.** The HEATWISE Plate, Wall and PlateWall files are not in the dataset
   cited above. They are in a companion record from the same project, "Dataset for Field Validation of
   KPI-Informed Energy Efficiency Improvements in Two Small Data Centers" (Zenodo, DOI 10.5281/zenodo.24831920).
   Wording only; the files stay sealed.
4. **Run order.** `runs_plan.sh` (hashed above) fixes the order. Within the sensitivities it runs the
   diagnostic `d1_ff_eb` first and the full-face run `s2_ff` second, then `s1_tm`, `s2_q125`, `s2_q075`,
   `s3_face`, `s3_umean`, `s5_blank`, `s6_tab1` and `s9_bke`. The list under "Planned runs" above starts with s1.
