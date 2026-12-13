# Step 4: the Aalborg University server room, a CFD model checked against measurements

This folder rebuilds a real, fully measured server room in OpenFOAM and compares the model with the sensors.
The room is the Aalborg University (AAU) server room. It was measured in September 2024 and modelled before
by Sarikaya et al. (2025). Their model's rack inlet temperatures were on average 1.6 °C off.

The comparison is set up so that it can be checked. The inputs, the settings of the main case and the way
errors are counted were fixed and written down before the scored runs (see `PREREG.md`). Sensors used to set
boundary values are never scored.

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

## How to run it

```
python3 -I make_inputs.py /path/to/data_v5        # writes data/measured_{idle,p25,p50,p75,p100}.json
python3 run_aau.py                                 # the pre-registered main case (idle, 0.05 m cells)
python3 run_aau.py --name aau_p100 --set period=p100
python3 summarise.py                               # one table for every run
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
  rear 0.35 m of the block only.
- **Heat.** The measured mean power of each of the three power channels over the steady window is split
  between racks in the Table 1 ratios, and evenly between the Table 1 positions of a rack.
- **Fan coils.** Each of the two ceiling units takes room air in through its whole west face. It blows the air
  out through a slot in its east face. The flow is set so that the units remove exactly the IT heat at the
  measured return-minus-supply temperature rise. The supply temperature is the measured one, weighted by fan
  speed. The slot's area is the flow divided by the measured discharge speed, so the jet carries the momentum
  the measurement implies.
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
| A7 | Fan coils: return over the whole west face, supply through a slot in the east face. The slot is 0.075 m tall (z 2.700 to 2.775 m), centred on the discharge instruments: the anemometer at z = 2.72 m and the two face temperature sensors at z = 2.76 m. Its area is the flow divided by the momentum-weighted discharge speed, mean(u²)/mean(u) of the 10 s record: 2.43 and 1.45 m/s at idle. The flow per unit comes from the energy-balance closure (IT heat only, adiabatic room), split by time-mean jet speed. The supply temperature is speed-weighted. Supply turbulence is 10 % of the slot speed. No turbulent heat diffusion through the supply faces. |
| A8 | Walls, floor, ceiling and window are adiabatic. |
| A9 | Ventilation is off (damper 0). One pressure-reference opening, a 0.525 x 0.075 m gap low on the south wall, with inflow at 22 °C. It exchanges about 1 W. |
| A10 | No heat from the radiator, lights or people. The windows are at night, apart from the 25 % window, which runs to 10:40. |
| A11 | One steady RANS state stands for the 6-hour mean of the cycling fan coils. The wall unit runs at high speed 61 to 77 % of the time on a cycle of about 10 minutes, the window unit 12 % on a cycle of about 17 minutes. |
| A12 | Anemometers measure speed only and are compared with the model's speed. The model speed is the magnitude of the window-averaged velocity. The speed including turbulence, sqrt(U² + 2k), is reported alongside. |
| A13 | Sensor positions come from the dataset's labelled images. The paper plots two sensor poles in plain channel order, which disagrees with those images. Both orders are scored. |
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
- **Noise floor.** The PT100 set-up uncertainty is ±0.21 K (paper). The 10-minute scatter of each sensor is in
  `comparison.csv`.

## History of this folder (disclosed in full)

1. A smoke run (1,500 iterations, 0.1 m cells) tested the chain. Afterwards the inputs were rebuilt once (the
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
4. The fixed case was frozen in `PREREG.md` before any scored run.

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
fixed model (sensitivity s2 and diagnostic d1).

## Results

### Primary case: `aau_idle` (idle, 0.05 m cells, 528,202 cells, 15,000 iterations)

Scored on 13 December 2026 with the frozen settings. The hashes were checked again after the run, and the scores
were recomputed independently from `comparison.csv`. The paper's column is for reference only: the two set-ups
are not like for like (see "What this does and does not show" below), and no claim is made that this model is
better.

| Measure (racks 2 to 6, rack-mean inlet) | This model | Paper's model (Fig. 7b, digitised) |
|---|---|---|
| MAE | 0.67 K | 1.62 K against this window (1.61 K against its own digitised measurements) |
| Bias (model minus measured) | -0.63 K | -1.62 K |
| RMSE | 0.74 K | |
| Largest | 1.02 K (rack 5) | 2.1 K (rack 5) |

| Rack | Measured (°C) | Model (°C) | Model minus measured (K) |
|---|---|---|---|
| R1 (empty, not in the primary number) | 23.65 | 22.95 | -0.70 |
| R2 | 23.54 | 22.75 | -0.79 |
| R3 | 23.43 | 22.69 | -0.75 |
| R4 | 23.34 | 22.65 | -0.69 |
| R5 (mean of 4 sensors) | 24.03 | 23.01 | -1.02 |
| R6 | 23.17 | 23.26 | +0.09 |

Reported with it:

- **All 42 validation PT100 sensors:** MAE 1.22 K, bias -1.22 K; 40 of the 42 read low in the model (39 without
  rack 1: MAE 1.23 K).
- **Rack fronts (9):** MAE 0.79 K, bias -0.77 K. The largest single error, -3.27 K, is the top front sensor on
  rack 5 (z 1.91 m). It reads 26.8 °C, 3.2 to 4.1 K above the three inlet sensors below it, and steadily so
  (10-minute scatter 0.18 K, the lowest of the front sensors). The model gives 23.5 °C there. Either warm air
  reaches that point in the room and not in the model, or the sensor sits elsewhere than mapped: its position
  is known with medium confidence. As a sensitivity only, not a re-score: without this sensor the primary MAE
  would be 0.52 K (bias -0.48 K), and the paper's model about 1.44 K. The paper's rack-5 value suggests it
  used the sensor too.
- **Rack rears (28):** MAE 1.46 K, bias -1.46 K, all low. The exhaust is cooler in the model than measured.
- **Pole behind the racks (5 PT100):** MAE 0.66 K (0.72 K in the paper's sensor order).
- **Anemometers (14):** all read low in the model. The sensors read 0.72 to 1.10 m/s, the model 0.02 to
  0.39 m/s: bias -0.79 m/s, or -0.72 m/s counting turbulence as speed. It is about the same in front of the
  racks (-0.80 m/s, 5 on a pole) and behind them (-0.79 m/s, 9 on three mounts).
- **Server-front average per rack:** MAE 0.67 K, bias -0.61 K.
- **Heat balance:** 2,300.5 W out against 2,300.4 W of IT power; supply mass error 0. The balance closes by
  construction of the airflow closure.
- **Convergence:** the start-up test passes (settled from iteration 5,300; averaged 11,100 to 15,000). The
  averaged window is static: no sensor moves by more than 0.006 K across it, and the two halves differ by
  0.003 K. The correlation time could not be measured inside the window and is only a lower bound (n_eff about
  4.5), so under a literal reading of `PREREG.md` rule 2 the run is flagged. That rule cannot be met by any run
  as worded; see "Changes after freezing" in `PREREG.md`. The sampling error, at least 0.001 K (a lower bound,
  like the correlation time), is small next to the errors.
- **Boundary check:** the fan-coil instruments sit inside the supply slots, and the jets carry the momentum that
  the measured discharge speeds imply (0.79 and 0.32 N). The discharge anemometers read 1.87 and 1.30 m/s as
  plain time means; the slots blow at 2.45 and 1.44 m/s (the momentum-weighted 2.43 and 1.45 m/s of A7, after the
  slot is fitted to the grid), so the model reads 0.56
  and 0.13 m/s higher there. The supply-face sensors read 20.9 to 21.8 °C, while the model supplies the
  speed-weighted 19.6 and 20.8 °C (A7). The return sensors read 0.5 to 0.7 K above the model, whose flux-mean
  returns (24.55 and 23.86 °C) are 0.05 and 0.42 K below the measured 24.50 and 24.28 °C.

What this does and does not show:

- **Not like for like.** The fan-coil airflow is not in the dataset. Here it is closed on the measured supply
  and return temperatures, which ties the room's bulk temperature to the measurements and gives this model a head start on the rack inlet
  temperatures, the very thing being scored. The paper gives no value
  or method for its fan-coil airflow (only "a fixed flow rate"). The paper also used a time-accurate solver
  (buoyantPimpleFoam) and the k-omega SST model, and it checked its model against the two vertical profiles
  too (its Fig. 7c and 7d, not digitised here). So, as `PREREG.md` rule 4 says, no claim is made that this
  model is better than the paper's.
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
  called grid dependent. The 0.075 m mesh again has a one-cell supply slot, as at 0.1 m, so the check may land
  near that limit. The bias and the per-rack change will be reported for all three meshes.
- **Air speeds.** The room speeds are still about 0.8 m/s low, as in exploration, although the jets now carry
  their full momentum. On average the model's room speeds are about a fifth of the measured ones (0.18 against
  0.98 m/s), so the air movement in the model room is not right yet, and the inlet match does not show that the
  flow pattern is right. See the diagnostic and `s2_ff` below.
- The paper's digitised measured rack means differ from this window's by up to 0.16 K (rack 2), more than the
  digitising error, so its window or averaging probably differs a little. The paper's 1.62 K above uses this
  window's measured values.

### Sensitivities, diagnostic, load cases and grid check (not scores)

They run one at a time in the order fixed by `runs_plan.sh` (hashed in `PREREG.md`). The sensitivities and the
diagnostic use 0.1 m cells and 10,000 iterations, so compare them with each other first, not with the primary
case. None of them is a score: by rule 1 the primary case stays as frozen, whatever these runs show. All ten pass
the start-up test, and their heat balances close within 0.25 %.

There is no exact 0.1 m reference yet: the frozen set-up runs at 0.1 m only in the grid check (`g10_idle`, at the
end of the batch). The nearest are the two test runs of history item 3. Both ran 8,000 iterations on code from
before the freeze. `t_v2_idle` had the supply slot 1 cm below the face sensors; `t_v2b_idle` had it moved but did
not pass its start-up test. They score the same 0.37 K, but their biases differ by 0.14 K, so a shift of less than
about 0.15 K from them may come from the reference, not from the change.

"Full-face airflow" (`d1_ff_eb`, `s2_ff`) means the whole discharge face times the measured mean jet speed,
1.52 m³/s. That air still leaves through the slots at the measured jet speeds (2.45 and 1.44 m/s). Whole-face
discharge (`s3_face`) is a different setting: the planned airflow leaves through the whole face, slowly.

| Run | What changes | Fan-coil air (m³/s) | Rack MAE / bias (K) | All PT100 MAE / bias (K) | Anemometer bias (m/s) |
|---|---|---|---|---|---|
| `t_v2_idle` (test run, reference) | pre-freeze code, supply slot 1 cm low, 8,000 iterations | 0.46 | 0.37 / -0.22 | 1.10 / -1.04 | -0.81 |
| `t_v2b_idle` (test run, reference) | as above with the slot moved; did not pass its start-up test | 0.46 | 0.37 / -0.08 | 1.16 / -1.06 | -0.82 |
| `d1_ff_eb` (diagnostic) | full-face airflow; supply temperature closed on the measured returns (about 23.0 °C) | 1.52 | 0.28 / -0.03 | 0.73 / -0.40 | -0.54 |
| `s2_ff` | full-face airflow at the frozen supply temperatures (19.6 and 20.8 °C) | 1.52 | 3.06 / -3.06 | 3.46 / -3.46 | -0.53 |
| `s1_tm` | time-mean closure: plain averages of the supply sensors (20.9 and 21.4 °C), airflow closed on them | 0.58 | 0.24 / +0.18 | 0.60 / -0.37 | -0.77 |
| `s2_q125` | closure airflow x 1.25 | 0.58 | 0.88 / -0.88 | 1.39 / -1.39 | -0.77 |
| `s2_q075` | closure airflow x 0.75 | 0.35 | 0.77 / +0.77 | 0.77 / -0.18 | -0.83 |
| `s3_face` | whole-face discharge: the planned air through the whole face (0.54 and 0.38 m/s) | 0.46 | 0.95 / -0.95 | 1.78 / -1.78 | -0.78 |
| `s3_umean` | slots blow at the plain mean discharge speeds (1.87 and 1.30 m/s) | 0.46 | 0.47 / -0.40 | 1.11 / -1.06 | -0.82 |
| `s5_blank` | every cabinet front without a server behind it blanked, rack 1's included | 0.46 | 0.87 / -0.87 | 1.55 / -1.54 | -0.79 |
| `s6_tab1` | Table 1 rack powers exactly (2,241 W of servers); airflow kept | 0.46 | 0.42 / -0.19 | 1.16 / -1.10 | -0.81 |
| `s9_bke` | buoyantKEpsilon turbulence model | 0.46 | 0.35 / -0.03 | 1.20 / -1.07 | -0.82 |

What the sensitivities show:

- **Rack inlets** range from 0.24 to 0.95 K across the planned sensitivities other than `s2_ff` (3.06 K). The
  supply temperature, how the units blow and blanking the empty fronts each move them by several tenths of a
  kelvin; 25 % more or less air moves them by 0.7 to 1.0 K.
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
  (`s9_bke`, 0.35 K) change the rack MAE by 0.05 K or less, within the uncertainty of the reference.
- **Behind the racks.** Little improves. Every run reads low on average over the 42 sensors. In seven of the ten
  runs at least 27 of the 28 rack rears read low, and the rear MAE stays between 1.3 and 3.6 K. Only the runs
  that warm the whole room (`s1_tm`, `s2_q075`, `d1_ff_eb`) bring it under 1 K. In every run the rears read
  further below the measurements than the fronts, by 0.3 to 1.5 K. No run changes the server airflows (A6),
  which set how much the air warms through the racks.
- **Air speeds** hardly respond. Cutting the jet momentum to about a quarter (`s3_face`) or changing the airflow
  by 25 % moves them by less than 0.05 m/s. Only the two full-face-airflow runs, with 3.3 times the air, come
  closer, and they are still 0.53 to 0.54 m/s low. None of the settings tried explains the speed gap.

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

- The fan-coil airflow is not in the dataset. It is closed on the measured temperatures, which ties the bulk
  room temperature to them.
- One steady state stands for units that switch between two fan speeds every 10 to 17 minutes.
- Rack 1's hardware and the other devices outside Table 1 are not built.
- The walls are adiabatic.
- The model's room air speeds are about a fifth of the measured ones, and it is not yet clear why.
- The grid check is still to come. Until it is in, the 0.67 K is not final (rule 3).
- The room has no raised floor. This tests the rack model, solver and turbulence model shared with step 1, not
  step 1's floor tiles.
