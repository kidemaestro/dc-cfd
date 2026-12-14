# Step 4: the Aalborg University server room, a CFD model checked against measurements

This folder rebuilds a real, fully measured server room in OpenFOAM and compares the model with the sensors.
The room is the Aalborg University (AAU) server room. It was measured in September 2024 and modelled before
by Sarikaya et al. (2025). Their model's rack inlet temperatures were on average 1.6 °C off.

The comparison is set up so that it can be checked. The inputs, the settings of the main case and the way
errors are counted were fixed and written down before the scored runs (see `PREREG.md`). Sensors used to set
boundary values are never scored.

The idle measurements were not withheld. Eight development runs were compared with them before the freeze (see
the history below). So the idle score is a pre-registered final evaluation of an already explored dataset, not a
blind prediction.

What it tests: the solver, the turbulence model and the fan-and-resistance server blocks, at server airflows
taken from the paper. It does not test step 1's rule that sets a rack's airflow from its power and an assumed
temperature rise. The fan-coil airflow is not measured either; it is derived from the measured temperatures. So
the temperature comparison is conditional on that measurement-derived airflow.

## Data and credit

- Measurements, geometry and sensor positions: "A Danish high-resolution dataset for a server room: airflow,
  air temperature and power measurements", Zenodo, DOI 10.5281/zenodo.21262042 (version 5), by Melgaard,
  Juul, Nielsen and Jensen (Aalborg University), licence CC BY 4.0. The files are not copied here. Download
  them from Zenodo and run `make_inputs.py` (below).
- Server positions, server airflows and the rack power split: Table 1 of O. M. Sarikaya et al., "Energy
  efficiency enhancement in two European data centers through CFD modeling", Scientific Reports 15:24952
  (2025), DOI 10.1038/s41598-025-11048-0.
- `data/paper_fig7b_digitised.json` holds values read off Fig. 7b of that paper (rack inlet temperatures,
  measured and CFD), digitised to about ±0.02 K.
- `posthoc/paper_fig7cd_digitised.json` holds the two vertical profiles of its Fig. 7c and 7d. They were read
  off the same way before the freeze. The file itself was added after it and is not in the `PREREG.md` hash
  table. The plotted measured speeds match the dataset to 0.015 m/s.

## How to run it

```
python3 -I make_inputs.py /path/to/data_v5        # writes data/measured_{idle,p25,p50,p75,p100}.json
python3 run_aau.py                                 # the pre-registered main case (idle, 0.05 m cells)
python3 run_aau.py --name aau_p100 --set period=p100
python3 summarise.py                               # one table for every run
python3 -I posthoc/review_checks.py                # post-hoc checks from the outside review (not scores)
./runs_plan.sh all                                 # every planned run in PREREG.md, one at a time (about 18 hours on 4 cores)
```

A 0.05 m run has about 528,000 cells and takes 2 to 3 hours on 4 cores (15,000 iterations). Add `--set mesh.cell_size=0.1` for a
quick look (about 20 minutes). Each run writes `runs/<name>/result.json`, `comparison.csv` (every sensor,
measured and model), `result.vtu` (averaged fields for ParaView) and `figures/`.

## The model

The room is built from boxes on a tensor grid (blockMesh only). The steady solver is buoyantSimpleFoam with the
standard k-epsilon model, and walls are adiabatic.

- **Servers.** Each of the 21 Table 1 positions is a block of cells, 0.5 m deep, behind the cabinet front.
  A body force (the fans) and a flow resistance hold the server at its Table 1 airflow. The heat goes into the
  rear 0.35 m of the block only. That keeps heat out of the inlet sensors' cells. The 0.35 m is a judgement, not
  a measurement, and no run tests it. Unlike step 1, the airflow is given, not sized from the power. At idle the
  air warms by about 3 to 6 K through a server.
- **Heat.** The measured mean power of each of the three power channels over the steady window is split
  between racks in the Table 1 ratios, and evenly between the Table 1 positions of a rack.
- **Fan coils.** Each of the two ceiling units takes room air in through its whole west face. It blows the air
  out through a slot in its east face. The flow is set so that the units remove exactly the IT heat at the
  measured return-minus-supply temperature rise. The supply temperature is the measured one, weighted by fan
  speed. The closure weights the measured return temperature the same way. The slot's area is the flow divided
  by the measured discharge speed, so the jet carries the momentum the measurement implies.
- **Pressure.** A small door gap on the south wall sets the pressure level. It carries no net flow.

## Assumptions (state them with any result)

| # | Assumption |
|---|---|
| A1 | One frame for geometry and sensors: the dataset's drawing frame (floor at z = 0.10 m). |
| A2 | Geometry is the 13 boxes of the drawing files, moved to a 0.025 m grid (table below). Cabinets have closed tops and sides and open fronts and rears. The lockers and the low box on the north wall are solid. |
| A3 | Rack intakes face +x. |
| A4 | Server blocks sit at the U positions of the layout file (U = 0.04445 m, slot 1 at 0.067 m above the floor). Blocks are 8U at U1, U10, U19 and U28 and 4U at U37, with the 1U gaps between them left open. Rack 6 starts at U20, and its blanked positions U10 and U19 have plates. Servers span the full cabinet width. |
| A5 | Rack heat is the measured channel mean, split by the Table 1 ratios (rack 1 gets none) and evenly per Table 1 position. Devices not in Table 1 (rack 1's computers and screen, storage units in racks 2 and 3, the NAS units and PC plate in rack 6, switches) are not built. Their space is open air and their heat is folded into the Table 1 positions on the same channel. Rack 1 is therefore an empty, open, unheated cabinet. |
| A6 | Server airflows are from Table 1 and the same in every load case. A stiff fan curve (300 Pa) keeps them there. |
| A7 | Fan coils: return over the whole west face, supply through a slot in the east face. In the primary case the slot is 0.075 m tall (z 2.700 to 2.775 m). It is centred on the discharge instruments: the anemometer at z = 2.72 m and the two face temperature sensors at z = 2.76 m. 0.075 m is the smallest height on the 0.025 m grid that covers both; it is a modelling choice. If the slot would be longer than the face, its height grows in 0.025 m steps. It is 0.10 m in `s1_tm`, `s2_q125` and `s3_umean`, and 0.225 and 0.25 m at 3.3 times the airflow. Its area is the flow divided by the momentum-weighted discharge speed, mean(u²)/mean(u) of the 10 s record: 2.43 and 1.45 m/s at idle. The flow per unit comes from the energy-balance closure (IT heat only, adiabatic room), split by time-mean jet speed. The supply temperature, and the return temperature in the closure, are speed-weighted. Supply turbulence is 10 % of the slot speed. No turbulent heat diffusion through the supply faces. |
| A8 | Walls, floor, ceiling and window are adiabatic. |
| A9 | Ventilation is off (damper 0). One pressure-reference opening, a 0.525 x 0.075 m gap low on the south wall, with inflow at 22 °C. It exchanges about 1 W. |
| A10 | No heat from the radiator, lights or people. The windows are at night, apart from the 25 % window, which runs to 10:40. |
| A11 | One steady RANS state stands for the 6-hour mean of the cycling fan coils. The wall unit runs at high speed 61 to 77 % of the time on a cycle of about 10 minutes, the window unit 12 % on a cycle of about 17 minutes. |
| A12 | Anemometers measure speed only and are compared with the model's speed. The model speed is the magnitude of the window-averaged velocity. The speed including turbulence, sqrt(U² + 2k), is reported alongside. |
| A13 | Sensor positions come from the dataset's labelled images. The paper plots two sensor poles in plain channel order, which disagrees with those images. Both orders are scored. The paper places both poles at rack 6. The drawing, labelled images and sensor coordinates place them at rack 5. The model follows the dataset. |
| A14 | The paper's validation state is idle period 1. |
| A15 | Air is an ideal gas (reference pressure 1e5 Pa) with cp 1005 J/kg K and constant viscosity. There is no radiation. |

### Geometry: drawing against model (m)

| Object | Drawing | Model | Largest shift | Edges moved more than half a grid step (0.0125 m) |
|---|---|---|---|---|
| room, main part | 0.1, 0.88, 0.1 to 4.3, 5.82, 2.9 | 0.1, 0.875, 0.1 to 4.3, 5.825, 2.9 | 0.005 | none |
| room, south-east part | 1.935, 0.1, 0.1 to 4.3, 0.88, 2.9 | 1.925, 0.1, 0.1 to 4.3, 0.875, 2.9 | 0.010 | none |
| window recess | 1.11, 5.82, 0.56 to 3.06, 6.05, 2.9 | 1.125, 5.825, 0.575 to 3.05, 6.05, 2.9 | 0.015 | x0 and z0 by 0.015 |
| lockers | 3.57, 1.45, 0.1 to 4.3, 5.53, 2.03 | 3.575, 1.45, 0.1 to 4.3, 5.525, 2.025 | 0.005 | none |
| low box, north wall | 0.1, 5.53, 0.2 to 4.3, 5.72, 0.56 | 0.1, 5.525, 0.175 to 4.3, 5.725, 0.575 | 0.025 | z0 0.20 to 0.175, z1 0.56 to 0.575 (shares lines with the server slots) |
| fan coils | x 0.55 to 1.164, z 2.637 to 2.9 | x 0.55 to 1.175, z 2.625 to 2.9 | 0.012 | none |
| racks | front x 1.935, rear x 1.135 (rack 1: 0.885) | front 1.925, rear 1.125 (0.875) | 0.010 | none |
| server slots | U positions above | on the grid | 0.008 | none |

The sensors stay at their drawing positions. A sensor on a rack or fan-coil face is read 0.01 m outside the
model face, in the first cell.

## How errors are counted

- **Main number (the paper's).** One mean inlet temperature per rack for racks 2 to 6. Rack 5 is the mean of
  its four front sensors. Mean absolute error (MAE), bias (model minus measured), RMSE and largest error over
  the five racks. The paper's model scores MAE 1.62 K and bias -1.62 K against the same steady window.
- **Everything else, always reported next to it.** All 42 validation PT100 sensors (rack fronts and rears, the
  pole behind the racks), the 14 room anemometers, both sensor orders for the two poles, a server-front average
  per rack, and the change from idle to each load step.
- **Never scored.** The four supply sensors and two discharge anemometers (they set the boundary values) and
  the two return sensors (they enter the airflow closure). They appear in a boundary check instead.
- **Noise floor.** The PT100 set-up uncertainty is ±0.21 K (paper). The anemometers (Dantec 54R103, 0 to 5 m/s)
  are rated ±5 % (paper). That is 0.05 m/s at 1 m/s if it means the reading, 0.25 m/s if full scale. The
  10-minute scatter of each sensor is in `comparison.csv`.

## History of this folder (disclosed in full)

1. A smoke run (1,500 iterations, 0.1 m cells) tested the chain. Its rack inlets came out 0.74 K off (bias
   -0.70 K); this is not a score. Afterwards the inputs were rebuilt once (the
   airflow closure changed from a volume to a mass balance: 0.463 to 0.460 m³/s).
2. An exploration batch on the 0.1 m mesh ran the idle case with the first version of the fan-coil model. That
   version added the jet momentum through a body force in a thin layer in front of the whole discharge face. An
   independent code review then showed that the layer does not speed the air up. Continuity holds the exit
   speed near the face-average speed, and the force mostly becomes a pressure jump. Only about a third of the
   intended momentum reached the room. The same review found four other errors:
   - About 100 W of heat leaked out through the supply faces by turbulent diffusion.
   - Heat diffused forwards out of the server fronts into the inlet sensors' cells.
   - The 1U gaps between servers were closed.
   - Rack 6's two blanking plates were missing.
   All five are fixed. The exploration results are kept in `history/` (table below), but they are not scores.
3. Two coarse test runs of the fixed model (0.1 m cells, 8,000 iterations) checked the chain. The first showed
   that the supply slot sat 1 cm below the units' face temperature sensors, so they read room air. The slot was
   moved up 0.025 m to cover the anemometer and both sensors. The second showed the room temperature still
   creeping up by 0.06 K inside the averaging window, so the scored runs use 15,000 iterations instead of 10,000.
   Both test runs scored a rack MAE of 0.37 K (bias -0.22 and -0.08 K). These are disclosed here and are not scores.
4. The fixed case was then frozen in `PREREG.md`, before any scored run. Every run above had been compared with
   the same idle measurements. None used the 0.05 m mesh.

Exploration batch (first fan-coil model, 0.1 m cells, idle; not scores):

| Run | Fan-coil flow | Rack MAE / bias (K) | All PT100 MAE / bias (K) | Anemometer bias (m/s) |
|---|---|---|---|---|
| x01_idle | closure, 0.46 m³/s | 0.86 / -0.86 | 2.11 / -2.11 | -0.79 |
| x01_idle_tm | time-mean closure, 0.58 m³/s | 0.51 / -0.34 | 1.46 / -1.42 | -0.75 |
| x01_idle_q125 | closure x 1.25 | 1.38 / -1.38 | 2.38 / -2.38 | -0.78 |
| x01_idle_q075 | closure x 0.75 | 0.51 / +0.28 | 1.23 / -1.01 | -0.76 |
| x01_idle_ff | whole face, about 1.6 m³/s | 2.69 / -2.69 | 3.23 / -3.23 | -0.49 |

The room anemometers read about 1 m/s. Every exploration run was far below that. Raising the flow to match the
speeds made the room much too cold. At the measured supply and return temperatures, a whole-face flow would remove about 8 kW
against 2.3 kW of IT heat. This tension between the speed data and the temperature data is tested again with the
fixed model (sensitivity s2 and diagnostic d1). The frozen set-up kept the speed-weighted supply and the closure
airflow, although two exploration variants scored better (0.51 against 0.86 K).

## Results

### Primary case: `aau_idle` (idle, 0.05 m cells, 528,202 cells, 15,000 iterations)

Scored on 13 December 2026 with the frozen settings. The hashes were checked again after the run, and the scores
were recomputed independently from `comparison.csv`. The paper's column is for reference only: the two set-ups
are not like for like (see "What this does and does not show" below), and no claim is made that this model is
better.

| Measure (racks 2 to 6, rack-mean inlet) | This model | Paper's model (Fig. 7b, digitised) |
|---|---|---|
| MAE | 0.67 K (passes the grid check of rule 3 by 0.01 K; see below) | 1.62 K against this window (1.61 K against its own digitised measurements) |
| Bias (model minus measured) | -0.63 K | -1.62 K |
| RMSE | 0.74 K | |
| Largest | 1.02 K (rack 5) | 2.1 K (rack 5) |

Over the whole room the errors are larger. All 42 scored PT100 sensors: MAE 1.22 K, bias -1.22 K, and 40 of the
42 read low. The 28 rack rears: MAE 1.46 K, all low. They are reported next to the rack score, as planned.

Post-hoc checks, not scores (`posthoc/review_checks.py`, added after the outside review):

| Check, racks 2 to 6 | This model | Paper's model |
|---|---|---|
| Centred MAE (each model's mean offset removed) | 0.29 K | 0.29 K |
| Centred RMSE | 0.38 K | 0.32 K |
| Centred MAE without rack 5's top front sensor | 0.31 K | about 0.19 K (its rack-5 value as plotted) |
| Share of the squared error that is offset | 74 % | 96 % |

- The gap between 0.67 and 1.62 K is mostly a shared offset, common to all five racks. It is not better
  rack-to-rack prediction. The airflow closure here helps to set that offset.
- Neither model predicts which racks run warmer. Every rack set to the measured five-rack mean (23.50 °C) scores
  0.23 K, or 0.14 K without rack 5's top sensor. Any flat profile scores the same on this centred measure, so it
  is a yardstick, not a model. With five racks these checks have little statistical power.
- A well-mixed-room guess, every rack at the closure's mixed return temperature (24.27 °C), scores 0.77 K MAE
  without any CFD. The CFD improves on it by 0.10 K.

| Rack | Measured (°C) | Model (°C) | Model minus measured (K) |
|---|---|---|---|
| R1 (empty, not in the primary number) | 23.65 | 22.95 | -0.70 |
| R2 | 23.54 | 22.75 | -0.79 |
| R3 | 23.43 | 22.69 | -0.75 |
| R4 | 23.34 | 22.65 | -0.69 |
| R5 (mean of 4 sensors) | 24.03 | 23.01 | -1.02 |
| R6 | 23.17 | 23.26 | +0.09 |

Reported with it:

- **All 42 validation PT100 sensors:** as above (39 without rack 1: MAE 1.23 K).
- **Rack fronts (9):** MAE 0.79 K, bias -0.77 K. The largest single error, -3.27 K, is the top front sensor on
  rack 5 (z 1.91 m). It reads 26.8 °C, 3.2 to 4.1 K above the three inlet sensors below it, and steadily so
  (10-minute scatter 0.18 K, the lowest of the front sensors). The model gives 23.5 °C there. Either warm air
  reaches that point in the room and not in the model, or the sensor sits elsewhere than mapped: its position
  is known with medium confidence. As a sensitivity only, not a re-score: without this sensor the primary MAE
  would be 0.52 K (bias -0.48 K), and the paper's model about 1.44 K. The paper's rack-5 value suggests it
  used the sensor too. None of the ten coarse runs below (sensitivities and diagnostic) reproduces this warm
  spot. Between the sensor below it and the top one, the measurements rise 3.16 K. The model rises 0.39 K there,
  and the ten runs 0.04 to 1.28 K.
  Measured, the top sensor warms 3.6 K from idle to full load as rack 5's power rises from 0.40 to 1.27 kW. The
  sensor below warms 0.7 K. The planned load response in `summarise.py` tests this sensor: the model warms it by
  4.6 K from idle to full load (see "Load cases" below).
- **Rack 5 front, bottom to top (post hoc, not a score):** at z 0.36, 0.89, 1.54 and 1.91 m. Measured 22.7,
  23.1, 23.6 and 26.8 °C; model 22.7, 22.8, 23.1 and 23.5 °C. The order is inferred (medium confidence); the
  rack-5 mean does not depend on it.
- **Rack rears (28):** MAE 1.46 K, bias -1.46 K, all low. The exhaust is cooler in the model than measured.
- **Pole behind the racks (5 PT100):** MAE 0.66 K (0.72 K in the paper's sensor order).
- **Anemometers (14):** all read low in the model. The sensors read 0.72 to 1.10 m/s, the model 0.02 to
  0.39 m/s: bias -0.79 m/s, or -0.72 m/s counting turbulence as speed; all 14 still read low then, in every
  run. It is about the same in front of the racks (-0.80 m/s, 5 on a pole) and behind them (-0.79 m/s, 9 on
  three mounts). The sensors' ±5 % tolerance is far smaller than this gap.
- **Server-front average per rack:** MAE 0.67 K, bias -0.61 K.
- **Heat balance:** 2,300.5 W out against 2,300.4 W of IT power; supply mass error 0. This is energy
  conservation: every run closes it, at any airflow. The closure sets the mixed return temperature instead, met
  to 0.001 K. Per unit, the model removes 1,605 and 694 W, against 1,529 and 772 W from the closure.
- **Convergence:** the start-up test passes (settled from iteration 5,300; averaged 11,100 to 15,000). The
  averaged window is static: no sensor moves by more than 0.006 K across it, and the two halves differ by
  0.003 K. The run fails rule 2 under any reading. As worded no run can pass, because the two flags exclude each
  other (see "Changes after freezing" in `PREREG.md`). Read as "correlation time measured", the rule needs 133
  iterations or less; this run's is at least 513 (n_eff about 4.5). Seven of the ten coarse runs meet that
  reading. The sampling error, at least 0.001 K (a lower bound, like the correlation time), is small next to the
  errors.
- **Boundary check:** the fan-coil instruments sit inside the supply slots, and the jets carry the momentum that
  the measured discharge speeds imply (0.79 and 0.32 N). The discharge anemometers read 1.87 and 1.30 m/s as
  plain time means; the slots blow at 2.45 and 1.44 m/s (the momentum-weighted 2.43 and 1.45 m/s of A7, after the
  slot is fitted to the grid), so the model reads 0.56
  and 0.13 m/s higher there. The supply-face sensors read 20.9 to 21.8 °C, while the model supplies the
  speed-weighted 19.6 and 20.8 °C (A7). The return sensors read 0.5 to 0.7 K above the model at their points.
  The model's flux-mean returns, 24.55 and 23.86 °C, are 0.05 K above and 0.42 K below the measured time means.
  The closure uses the speed-weighted returns, 24.31 and 24.21 °C. Mixed, the model matches them to 0.001 K.

What this does and does not show:

- **Not like for like.** The fan-coil airflow is not in the dataset. Here it is closed on the measured supply
  and return temperatures. That fixes the mixed return temperature and gives this model a head start on the rack
  inlet temperatures, the very thing being scored. So the 0.67 K is a temperature check conditional on a
  measurement-derived airflow. The paper gives no value or method for its fan-coil airflow (only "a fixed flow
  rate"). It used a time-accurate solver (buoyantPimpleFoam) and the k-omega SST model. It also checked its
  model against two vertical profiles (its Fig. 7c and 7d). On Fig. 7d the paper's model is on average 0.04 to
  0.15 m/s off the speeds measured in front of the racks. The range covers both sensor orders. This model is 0.80 m/s
  low there. Fig. 7c's measured profile sits 1.0 K below this dataset, so it is not compared. So, as
  `PREREG.md` rule 4 says, no claim is made that this model is better than the paper's.
- **What the closure fixes.** It fixes the mixed return, not the inlets. At the closure airflow, four coarse
  modelling options (`s3_face`, `s3_umean`, `s5_blank`, `s9_bke`) gave rack biases from -0.95 to -0.03 K. That
  0.93 K spread is about the size of the gap to the paper's score. At the frozen supply temperatures, 25 % more
  or less air moved the rack bias from -0.88 to +0.77 K. A closure on the plain averages (`s1_tm`) moved it by
  +0.27 to +0.41 K against the two test runs.
- **The supply temperature.** The fan coils switch between two speeds, and their air is colder when they run
  fast. The model uses the measured supply temperature weighted by fan speed (A7): 19.6 and 20.8 °C, against
  plain averages of the same sensors of 20.9 and 21.4 °C. This was fixed in advance, and it may be part of why
  the model reads low at 40 of 42 sensors. In exploration (first fan-coil model, not scores), the time-mean
  version came out about 0.5 K warmer at the rack inlets. Sensitivity `s1_tm` repeats that test on the 0.1 m mesh, with about a quarter more air through the
  closure: rack MAE 0.24 K, bias +0.18 K, against 0.37 K for the two pre-freeze test runs. It is not a score;
  see the sensitivities below.
- **The mesh.** Both coarse test runs (0.1 m, 8,000 iterations, history item 3) scored 0.37 K. This run scores
  0.67 K: the rack inlets came out about 0.55 K colder than in the second test (0.41 K colder than the first;
  the second did not pass its start-up test). The averaging window explains almost none of this (+0.05 K, the
  other way). Rule 3 decides with the grid check (0.075 m against 0.05 m): above 0.3 K apart, the result is
  called grid dependent. The 0.075 m run scores 0.381 K against 0.668 K, 0.287 K apart, so by the rule the
  result is not grid dependent. It is a narrow pass, and the score has not settled with the mesh (see "Grid
  check" below).
- **Air speeds.** The room speeds are still about 0.8 m/s low, as in exploration, although the jets now carry
  their full momentum. On average the model gives 0.18 m/s against 0.98 m/s measured. Point by point the ratio
  runs from 2 to 44 %, and the model does not reproduce which sensors read faster (correlation -0.38). With 14
  points that shows no match, not a proven opposite pattern. So the air movement in the model room is not right
  yet. The inlet match does not show that the flow pattern is right. See the diagnostic and `s2_ff` below.
- The paper's digitised measured rack means differ from this window's by up to 0.16 K (rack 2), more than the
  digitising error, so its window or averaging probably differs a little. The paper's 1.62 K above uses this
  window's measured values.

### Load cases (scored, 0.05 m, 15,000 iterations)

Scored on 13 and 14 December 2026 with the frozen settings; only `period` changes. The container running them was
reclaimed at about 10:00 UTC on 13 December, during `aau_p25` (iteration 9,050). That run was started again from
scratch with the same files; `runs_plan.log` records both starts. Every run passes the start-up test, and its heat
balance closes within 0.4 %. Rule 2: as at idle, `aau_p25`, `aau_p50` and `aau_p100` do not meet it as worded,
because their temperature correlation time is too long to measure (a lower bound only); `aau_p75` does. Among the
grid-check runs, `g075_idle` measures it and `g10_idle` does not.

| Run | IT power (W) | Fan-coil air (m³/s) | Rack MAE / bias (K) | Rack largest (K) | 28 rears MAE / bias (K) | All 42 PT100 MAE / bias (K) | Anemometer bias (m/s) |
|---|---|---|---|---|---|---|---|
| `aau_idle` | 2,300 | 0.460 | 0.67 / -0.63 | 1.02 | 1.46 / -1.46 | 1.22 / -1.22 | -0.79 |
| `aau_p25` | 2,595 | 0.476 | 0.56 / -0.44 | 0.70 | 2.38 / -2.38 | 1.78 / -1.76 | -0.81 |
| `aau_p50` | 2,851 | 0.490 | 0.54 / -0.54 | 0.89 | 3.23 / -3.23 | 2.38 / -2.38 | -0.80 |
| `aau_p75` | 3,007 | 0.509 | 0.47 / -0.47 | 0.83 | 3.79 / -3.79 | 2.75 / -2.75 | -0.81 |
| `aau_p100` | 3,169 | 0.501 | 0.53 / -0.53 | 0.95 | 4.30 / -4.30 | 3.11 / -3.10 | -0.83 |

Load response (protocol 5.2, `summarise.py`): change from `aau_idle`, measured against model.

| Run | Rack-5 front top sensor (K) | Rack-5 rear grid (K) | Other rack fronts (K) |
|---|---|---|---|
| `aau_p25` | +1.42 / +2.00 | +2.39 / +0.86 | +0.12 / +0.29 |
| `aau_p50` | +2.13 / +2.66 | +3.65 / +0.92 | +0.04 / +0.12 |
| `aau_p75` | +2.67 / +3.61 | +4.62 / +1.02 | +0.17 / +0.32 |
| `aau_p100` | +3.59 / +4.56 | +5.82 / +1.47 | +0.30 / +0.41 |

- **Rack inlets** stay 0.47 to 0.67 K off at every load, low on average at every load.
- **Rack 5's top front sensor**, the warm spot the idle model misses, warms with load in the model too, and a
  little more than measured. Its idle offset remains.
- **Behind the racks** the gap grows with load: the rears read 1.5 K low at idle and 4.3 K low at full load,
  and the mean over all 42 sensors follows. Rack 5's rear sensors warm by 5.8 K measured from idle to full load,
  and by 1.5 K in the model. The server airflows are the same in every load case (A6), so in the model the rise
  through a server grows only with its power. One possible reason, not tested: the real servers move less air
  than Table 1 gives, so their exhaust warms more. A sensor that sees exhaust before it mixes is another.
- **Air speeds** stay 0.79 to 0.83 m/s low at every load.

### Grid check (rule 3)

The idle case on three meshes, all with the frozen settings and 15,000 iterations, averaged over 11,100 to
15,000. All pass the start-up test and close their heat balance.

| Run | Cells | Rack MAE / bias (K) | Largest (K) | Rears MAE / bias (K) | All 42 PT100 MAE / bias (K) | Anemometer bias (m/s) |
|---|---|---|---|---|---|---|
| `g10_idle` (0.1 m) | 89,658 | 0.357 / -0.065 | 0.73 | 1.50 / -1.48 | 1.15 / -1.04 | -0.82 |
| `g075_idle` (0.075 m) | 178,221 | 0.381 / -0.119 | 0.66 | 1.26 / -1.25 | 0.99 / -0.92 | -0.82 |
| `aau_idle` (0.05 m) | 528,202 | 0.668 / -0.633 | 1.02 | 1.46 / -1.46 | 1.22 / -1.22 | -0.79 |

Model minus measured per rack (K):

| Mesh | R2 | R3 | R4 | R5 | R6 |
|---|---|---|---|---|---|
| 0.1 m | -0.10 | -0.46 | -0.15 | -0.34 | +0.73 |
| 0.075 m | -0.08 | -0.39 | -0.33 | -0.46 | +0.66 |
| 0.05 m | -0.79 | -0.75 | -0.69 | -1.02 | +0.09 |

- **Rule 3:** the primary number moves by 0.287 K between 0.075 and 0.05 m, under the 0.3 K limit. By the rule
  fixed in advance, the result is not called grid dependent.
- **It is a narrow pass.** The two coarser meshes agree, and the finest is 0.29 to 0.31 K worse. The bias moves
  by 0.51 K and single racks by up to 0.71 K (rack 2) between 0.075 and 0.05 m. So the score has not settled
  with the mesh, and the 0.67 K is quoted with that caveat. No finer mesh was planned, and none was run.
- **The rear gap is not a mesh effect.** The rears read 1.25 to 1.48 K low on all three meshes.
- At 0.1 m and 0.075 m the supply slot is one cell tall, as noted before the check.

### Sensitivities and diagnostic (not scores)

They run one at a time in the order fixed by `runs_plan.sh` (hashed in `PREREG.md`). The sensitivities and the
diagnostic use 0.1 m cells and 10,000 iterations, so compare them with each other first, not with the primary
case. None of them is a score: by rule 1 the primary case stays as frozen, whatever these runs show. All ten pass
the start-up test, and their heat balances close within 0.25 %. Seven of the ten measured their correlation
time; `s5_blank` (speeds), `s6_tab1` (both) and `s9_bke` (temperatures) give only a lower bound.
`runs_plan.log` records when each run started; the order matches `runs_plan.sh`.

There is no exact 0.1 m reference yet. The grid check `g10_idle` runs the frozen set-up at 0.1 m, but for 15,000
iterations, not 10,000 (`PREREG.md`). The nearest are the two test runs of history item 3, at 8,000 iterations.
`t_v2_idle` used earlier code, with the supply slot 1 cm below the face sensors. `t_v2b_idle` used the frozen
step-4 code and settings, apart from the 0.1 m cells and 8,000 iterations. It did not pass its start-up test. Its
shared step-1 file differed from the frozen one in comments only. The two score the same 0.37 K, but their
biases differ by 0.14 K. So a shift of less than about 0.15 K from them may come from the reference, not from
the change.

"Full-face airflow" (`d1_ff_eb`, `s2_ff`) means the whole discharge face times the measured mean jet speed,
1.52 m³/s. That air still leaves through the slots at the measured jet speeds (2.45 and 1.44 m/s). The slot
area follows the airflow, so the exit speed stays at the measured value and the jet momentum grows with the flow.
Slots are 0.10 m tall in `s2_q125`, `s1_tm` and `s3_umean`, and 0.225 and 0.25 m at 3.3 times the airflow. So
the airflow runs test more air at the measured exit speed, not faster jets. Whole-face discharge (`s3_face`) is
a different setting: the planned airflow leaves through the whole face, slowly.

| Run | What changes | Fan-coil air (m³/s) | Rack MAE / bias (K) | All PT100 MAE / bias (K) | Anemometer bias (m/s) |
|---|---|---|---|---|---|
| `t_v2_idle` (test run, reference) | pre-freeze code, supply slot 1 cm low, 8,000 iterations | 0.46 | 0.37 / -0.22 | 1.10 / -1.04 | -0.81 |
| `t_v2b_idle` (test run, reference) | as above with the slot moved; did not pass its start-up test | 0.46 | 0.37 / -0.08 | 1.16 / -1.06 | -0.82 |
| `d1_ff_eb` (diagnostic) | full-face airflow; supply temperature closed on the measured returns (about 23.0 °C) | 1.52 | 0.28 / -0.03 | 0.73 / -0.40 | -0.54 |
| `s2_ff` | full-face airflow at the frozen supply temperatures (19.6 and 20.8 °C) | 1.52 | 3.06 / -3.06 | 3.46 / -3.46 | -0.53 |
| `s1_tm` | time-mean closure: plain averages of the supply sensors (20.9 and 21.4 °C), airflow closed on them | 0.58 | 0.24 / +0.18 | 0.60 / -0.37 | -0.77 |
| `s2_q125` | closure airflow x 1.25 at the measured jet speed (slots 0.10 m tall) | 0.58 | 0.88 / -0.88 | 1.39 / -1.39 | -0.77 |
| `s2_q075` | closure airflow x 0.75 at the measured jet speed (shorter slots) | 0.35 | 0.77 / +0.77 | 0.77 / -0.18 | -0.83 |
| `s3_face` | whole-face discharge: the planned air through the whole face (0.54 and 0.38 m/s) | 0.46 | 0.95 / -0.95 | 1.78 / -1.78 | -0.78 |
| `s3_umean` | slots blow at the plain mean discharge speeds (1.87 and 1.30 m/s) | 0.46 | 0.47 / -0.40 | 1.11 / -1.06 | -0.82 |
| `s5_blank` | every cabinet front without a server behind it blanked, rack 1's included | 0.46 | 0.87 / -0.87 | 1.55 / -1.54 | -0.79 |
| `s6_tab1` | Table 1 rack powers exactly (2,241 W of servers); airflow kept | 0.46 | 0.42 / -0.19 | 1.16 / -1.10 | -0.81 |
| `s9_bke` | buoyantKEpsilon turbulence model | 0.46 | 0.35 / -0.03 | 1.20 / -1.07 | -0.82 |

What the sensitivities show:

- **Rack inlets** range from 0.24 to 0.95 K across the planned sensitivities other than `s2_ff` (3.06 K). The
  supply temperature, how the units blow and blanking the empty fronts each move them by several tenths of a
  kelvin; 25 % more or less air moves the rack bias by 0.7 to 1.0 K. Set-ups as different as 0.46 and
  1.52 m³/s of air reach rack MAE 0.24 to 0.37 K. The rack score alone cannot pick the right set-up.
- **The supply temperature.** `s1_tm` uses the plain averages of the supply sensors. Through the closure, that
  also brings about a quarter more air (0.58 against 0.46 m³/s). It gives the lowest rack MAE (0.24 K, bias
  +0.18 K) and the lowest MAE over all 42 PT100 sensors (0.60 K). Its worst rack is further off, though (0.80 K
  at rack 6, against 0.47 K in the first test run). `s2_q125` has nearly the same airflow at the frozen
  temperatures and reads 0.88 K too cold, so at a fixed airflow the warmer supply lifts the room by about 1 K.
  The speed-weighted supply temperature fixed in advance (A7) is therefore probably part of why the frozen model
  reads low. A closer match does not show that the plain average is the right input: it may offset another error.
- **The airflow.** The rack inlets follow it as expected: 25 % more air makes them 0.9 K too cold, 25 % less
  makes them 0.8 K too warm.
- **How the units blow.** Whole-face discharge (`s3_face`) leaves the room colder, and the rack rears 2.2 K too
  cold. It changes both the jet momentum (to about a quarter) and where the air leaves the unit, so it cannot
  say which one counts. The plain mean speeds (`s3_umean`) give 0.47 K, against 0.37 K for the test runs.
- **Empty fronts.** Blanking every cabinet front without a server behind it (`s5_blank`) makes the rack inlets
  0.6 to 0.8 K colder than in the two test runs. The rack rears and the mean over all 42 sensors come out 0.3 to
  0.5 K colder too. So the open fronts matter for the whole room, but the run does not show the path. Warm
  exhaust leaking back through the open slots is one possible reading.
- **Rack powers and turbulence model.** Table 1's powers exactly (`s6_tab1`, 0.42 K) and buoyantKEpsilon
  (`s9_bke`, 0.35 K) change the rack MAE by 0.05 K or less. But buoyantKEpsilon still puts rack 6 0.80 K high
  and the 42 sensors 1.07 K low.
- **Behind the racks.** Little improves. Every run reads low on average over the 42 sensors. In seven of the ten
  runs at least 27 of the 28 rack rears read low, and the rear MAE stays between 1.3 and 3.6 K. Only the runs
  that warm the whole room (`s1_tm`, `s2_q075`, `d1_ff_eb`) bring it under 1 K. In every run the rears read
  further below the measurements than the fronts, by 0.3 to 1.5 K. No run changes the server airflows (A6),
  which set how much the air warms through the racks.
- **Air speeds**, on average, hardly respond. Cutting the jet momentum to about a quarter (`s3_face`) or changing
  the airflow by 25 % moves the mean bias by less than 0.05 m/s. Single sensors move more, up to 0.23 m/s in
  `s3_face`, which lowers the front pole and raises the rear mounts. Only the two full-face-airflow runs, with
  3.3 times the air, come closer, and they are still 0.53 to 0.54 m/s low. Most of the gain is near the units'
  intakes (bias -0.43 m/s). The pole in front of the racks stays 0.71 to 0.73 m/s low. All 14 sensors read low
  in every run, even counting turbulence. None of the settings tried explains the speed gap.

`d1_ff_eb` asks whether more air would fix the speeds. With 3.3 times the closure airflow, the supply air has to
be about 23.0 °C for the measured returns to balance. That is 1.6 to 2.1 K warmer than the plain averages of the
units' own supply sensors. The rack inlets then match a little better than in the test runs (0.28 against
0.37 K), but the room speeds are still 0.54 m/s low. It is a post-hoc diagnostic: by rule 1 it cannot replace
the primary case.

`s2_ff` keeps the frozen supply temperatures with the same 1.52 m³/s. The room then comes out too cold at all
42 sensors, by 3.5 K on average, and the speeds are still 0.53 m/s low. So, at the frozen supply temperatures,
more air does not fit the temperatures. The plain averages are only about 1 K warmer, so the room would probably
still be too cold with them. This run's averaged part drifted by 0.11 K between its two halves, more than the
others, which does not change the picture.

## Limitations

- The fan-coil airflow is not in the dataset. It is closed on the measured temperatures, which fixes the mixed
  return temperature. The temperature result is conditional on that airflow.
- One steady state stands for units that switch between two fan speeds every 10 to 17 minutes.
- Rack 1's hardware and the other devices outside Table 1 are not built.
- The walls are adiabatic.
- The model's room air speeds are 2 to 44 % of the measured ones, with no match in which sensors read faster.
  It is not yet clear why.
- The grid check passed rule 3 by 0.01 K. The score has not settled with the mesh: the bias moves by 0.51 K
  and single racks by up to 0.7 K between 0.075 and 0.05 m.
- The rack rears read further low as load rises (1.5 K at idle, 4.3 K at full load). The server airflows are
  fixed from Table 1 in every load case (A6).
- The idle data were explored before the freeze, and the freeze has no independent timestamp.
- Two modelling choices are judgements, not measurements: the heated depth of the server blocks (0.35 m) and the
  slot height (0.075 m).
- The room has no raised floor. This tests the solver, turbulence model and fan-and-resistance server blocks
  shared with step 1, at given airflows. It does not test step 1's floor tiles or its airflow sizing rule.

## Judgement so far

Step 4 is a documented, measurement-conditioned benchmark, not a validation of room airflow. The rack inlet
score, 0.67 K, was recomputed independently, and its method was fixed in advance. It passed the planned grid
check only narrowly. It
depends on a fan-coil airflow derived from the same measurements, which were explored while building the model.
Rack to rack, it does no better than the paper's model, and neither beats a flat profile. Over the whole room
the model reads low at 40 of 42 sensors at idle (39 to 42 under load). The air speeds are too low at all 14 sensors in every run. From idle to
full load the rack inlets stay within 0.47 to 0.67 K, but the rears fall further behind, to 4.3 K low. A blind test on the set-aside retrofit files would be the first check on
data not used to build the model.
