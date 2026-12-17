# dc-cfd: data centre cooling models for Gulf conditions

## ▶ [Open the interactive 3D explorer](https://kidemaestro.github.io/dc-cfd/)

[![The explorer: a 3D view of the server room with temperature slices, air tracers and the scenario panel](viewer/preview.png)](https://kidemaestro.github.io/dc-cfd/)

Runs in the browser, nothing to install. Rotate the room, follow the air, move the
temperature slices and click a rack.

Archived on Zenodo: [DOI 10.5281/zenodo.25330561](https://doi.org/10.5281/zenodo.25330561)
(all versions). The v1.0.0 release is [DOI 10.5281/zenodo.25330562](https://doi.org/10.5281/zenodo.25330562).

Small, laptop-sized thermal and airflow models of AI data centre cooling, built
with free tools (OpenFOAM + Python). Each step is one folder with one parameter
file and one command that returns images and numbers.

| Step | Folder | Status |
|------|--------|--------|
| 1. Hot aisle / cold aisle room with an AI rack dropped into a legacy row | `01_hot_cold_aisle/` | working, version 2, reviewed six times |
| 2. GPU cold plate, liquid microchannels, parameter sweep | – | next |
| 3. Chiller-free hours and water use for Gulf climates | `03_gulf_free_cooling/` | working, first version |
| 4. The same server block and solver, at given airflows, checked against a measured server room (Aalborg University open data) | `04_aau_validation/` | scored as a measurement-conditioned benchmark: rack inlets 0.67 K off at idle (mesh check passed narrowly) and 0.47 to 0.56 K at four load steps; rack exhausts 1.5 to 4.3 K low, more at higher load; air speeds far too low |
| 3D / 2D explorer page for the results ([open it](https://kidemaestro.github.io/dc-cfd/)) | `viewer/` | working |

**Read this first.** These are model results, not measurements. The step-1 room
model passes its own consistency checks (listed below) but has not been compared
with a measured room. Step 4 tests the same server block (fan push and resistance) and solver in a
small, measured server room, at idle and four load steps. Its server airflows are given, not sized
from a temperature rise. That room has no raised floor, so the floor-tile model
is still untested; see `04_aau_validation/README.md` for what that comparison shows and
what it does not. Use the models to see how air moves and how the answer changes
when an input changes. Do not use them to size equipment.

An AI coding agent wrote the code and ran the cases. Several rounds of AI review
followed; what they found is listed on the explorer page.

It was built and run on a 4-core Linux machine. The Windows (WSL) and Docker
routes below install the same system packages but have not been tried on a
laptop yet.

## One-time setup

**Windows (WSL2).** In PowerShell as administrator:

```bash
wsl --install -d Ubuntu-24.04
```

Then, inside the Ubuntu window (also the instructions for native Ubuntu 24.04):

```bash
sudo apt update && sudo apt install -y openfoam python3-venv libosmesa6 libegl1 libgl1 libxrender1
```

Unpack the project folder, go into it (all commands below start from there
unless they say otherwise), and create the Python environment:

```bash
cd dc-cfd
```

```bash
python3 -m venv ~/dc-venv && ~/dc-venv/bin/pip install -r requirements.txt
```

This installs OpenFOAM v1912 from Ubuntu's own package archive, the build the
model was developed on. It is an old release (2019); the current one is v2606.
One limit of that build: its function objects (probes, field averages) stop the
solver with an I/O error, so the model uses none and saves whole snapshots
instead.

**macOS / Docker.** Build the included `Dockerfile` (commands are in its header).
Inside the container, write `python3` wherever this page says
`~/dc-venv/bin/python`.

## Step 1: the room model

```bash
cd 01_hot_cold_aisle
```

```bash
~/dc-venv/bin/python run.py
```

About 11 to 25 minutes (17 for the baseline) at the default settings (134,000
cells, 6,000 iterations, 4 cores; the solver takes most of it). Results appear
in `runs/baseline/`:

- `figures/summary.png`: 16:9 card, ready to post
- `figures/plan.png`, `section.png`, `rack_inlets.png`, `hero3d.png`: the individual panels
- `figures/convergence.png`: solver residuals, and the hottest rack inlets at every saved snapshot with the averaged part shaded
- `figures/racks.csv` and `result.json`: every number

Under WSL, `explorer.exe runs` opens the runs folder in Windows Explorer.

The run also prints, for every rack, the inlet temperature (average, the
hottest 0.4 m band with its sampling error, which is the value compared with
the limits, and the top third; the other thirds are in `racks.csv`), exhaust
temperature and achieved airflow; then the checks
(mass in and out, heat leaving through the return against heat put in, and the
start-up test described below); room indices (Rack Cooling Index over every
0.4 m intake band of every rack, with an asterisk when any band is above the
allowable limit; SHI; RTI); and the air paths (how much supply air returns
unused, which rack breathes the least fresh air, and how closely a second
solution of the temperature field on the same air flows agrees).

### Change a few numbers

Edit `params.yaml` and change its `name:` line (otherwise the edited room
replaces `runs/baseline`), or override from the command line and give the run
a name:

```bash
~/dc-venv/bin/python run.py --name two_servers --set special_racks.0.power_kw=28.6
```

```bash
~/dc-venv/bin/python run.py --name more_air --set cooling.supply_airflow_m3s=8.5
```

```bash
~/dc-venv/bin/python run.py --name closed_cold_aisle --set containment=cold_aisle
```

```bash
~/dc-venv/bin/python run.py --name liquid_rack --set special_racks.0.power_kw=135 --set special_racks.0.liquid_fraction=0.9 --set special_racks.0.delta_t=15
```

```bash
~/dc-venv/bin/python run.py --name quick --set mesh.cell_size=0.15 --set solver.iterations=600
```

Give your own runs names of your own: `studies.sh` (below) skips any run name
that already has a result, whatever settings it was made with.

The last line is for a first look only (about a minute). 600 iterations are far
too few for the room to settle. The start-up test will usually say so; treat the
numbers as a first look either way.

Run one simulation at a time. Two at once on the same four cores take many
times longer than one after the other.

The inputs that matter most:

| Input | Meaning |
|-------|---------|
| `racks.power_kw`, `racks.delta_t` | power and air temperature rise of the standard rack; together they set its airflow |
| `special_racks` | any rack that differs: `power_kw`, `delta_t`, `liquid_fraction` (share of heat leaving in water), `rear_door_fraction` (share of the air-side heat removed by a rear-door cooler) |
| `cooling.supply_temp_c`, `cooling.supply_airflow_m3s` | air leaving the floor tiles |
| `tiles.open_fraction` | open area of the perforated tiles (0.25 standard tile, 0.56 grate). Sets the strength of the force layer above the tiles and the turbulence of the supply air |
| `containment` | `none`, `cold_aisle` or `hot_aisle` |
| `limits.class` | which ASHRAE allowable limit to score against: A1 (32 °C), A2 (35 °C), H1 (25 °C) |
| `mesh.cell_size`, `solver.iterations` | accuracy against run time. Fewer than 6,000 iterations is not enough for this room (see "Run length" below); a finer mesh needs more |
| `solver.snapshots`, `solver.snapshot_every` | how many saved states are averaged (12) and how far apart they are (iterations / 30) |
| `solver.relaxation` | the solver's four under-relaxation factors: pressure, velocity, energy, turbulence (0.7, 0.3, 0.5, 0.5) |
| `solver.turbulence_model`, `solver.turbulent_prandtl`, `solver.rack_pressure_drop_pa` | modelling choices tested in the sensitivity runs |

A misspelled setting, in the params file or with `--set`, is refused with a
suggestion, and every setting is checked before an earlier run of the same name
is deleted. A run name must be a plain folder name (letters, digits, `_`, `-`,
`.`), because it becomes a folder inside `runs/`.

`--post-only` redraws the figures of an existing run without re-solving. It uses
the settings stored with the run (`runs/<name>/params_used.yaml`), not the
params file; only `limits.*` and `plots.*` can be changed with `--set`, and such
a change is written back to that file once the figures have been made. A run
that was interrupted after the solver finished can be finished this way too:
give it the params file and the `--set` options it was started with, since it
stored no settings of its own. Its raw OpenFOAM output (the numbered folders,
several hundred MB) then stays in the run folder until you delete it.
`--keep-data` keeps the raw OpenFOAM output (about 650 MB) so the run can be
opened in ParaView or used for the transient check.

### All the studies in one go

```bash
PY=~/dc-venv/bin/python bash studies.sh
```

Runs every scenario and every verification run shown on the viewer page (about
9 hours on 4 cores) and skips the ones already done. To redo a run, delete its
folder under `runs/`. The long runs are separate:

```bash
PY=~/dc-venv/bin/python bash studies.sh long
```

adds five 10,000-iteration runs (21 to 31 minutes each, about 2.2 hours) and
analyses them: the baseline and the baseline with the earlier return-grille
setting (run length, solver memory, paired comparison), and the three runs with
more supply air (do their 6,000-iteration results shift later?).

### Comparing runs

```bash
~/dc-venv/bin/python compare.py --runs legacy:5 ai14:14.3 ai29:28.6 baseline:43 --xlabel "AI rack power (kW)" --unit kW --out power_sweep --title "How much AI can a legacy 5 kW row take?"
```

Each entry is `<run name>:<x-axis value or text label>`; the image and a CSV
land in `comparisons/`. The runs must exist (the four above are made by
`studies.sh`), and each must still have its `result.vtu`. `bash comparisons.sh`
(with `PY=` as above) redraws the five comparison images in `comparisons/`.

## The 3D / 2D explorer

`viewer/index.html` is a single page: a 3D view of the room with air tracers and
temperature slices, a 2D slice view, the rack table, the study charts, how the
model works, how it was checked, and the sources. It reads the files in
`viewer/data/` and `viewer/img/`, which are included. It is online at
https://kidemaestro.github.io/dc-cfd/ (published from `viewer/` by
`.github/workflows/pages.yml` on every change to it). To run it yourself, from the
project's top folder (`cd ..` if you are still in `01_hot_cold_aisle`):

```bash
python3 -m http.server -d viewer 8000
```

then open `http://localhost:8000` in a browser. (It loads the 3D library from
a public CDN, so it needs an internet connection.) After new runs, rebuild its
data with:

```bash
~/dc-venv/bin/python viewer/build_data.py
```

Rebuilding replaces everything in `viewer/data`, so it needs every run the page
shows in `01_hot_cold_aisle/runs` (the archive keeps only their numbers, in
`results/`). If some are missing it stops and changes nothing; add `--partial`
to rebuild with the runs you have.

## How the room model works

- 3D steady airflow with buoyancy (`buoyantSimpleFoam`, k-epsilon turbulence,
  turbulent Prandtl number 0.85), hexahedral mesh, no cell larger than
  `mesh.cell_size` (0.1 m by default).
- Cold air enters through the cold-aisle floor tiles at a fixed flow and
  temperature; air leaves through ceiling openings above both hot aisles, which
  are held at one uniform static pressure (as if they opened into a common
  return space). The pressure reference height is set at the ceiling for this;
  with OpenFOAM's default (the floor) the solver would hold back the hottest air.
- **Floor tiles.** A perforated tile lets the air out through a fraction of its
  area, so the real jets are faster than the average velocity the mesh sees. A
  force sized to the missing momentum is applied in a thin layer above the tiles:
  `factor x rho x w^2 x (1/open_fraction - 1) / jet_height`. A momentum budget
  after publication showed what it does: the tile flow is fixed, so about 97 % of
  the force (40 % tiles) becomes a pressure step across the layer, and the air
  above it moves only a few per cent faster. This comes from one long run. The
  step is in the pressure with the air's weight removed (`p_rgh`). The static
  pressure itself rises only about 0.5 Pa, because the air's weight takes 1.7 Pa
  over the layer.
  In the legacy room warm room air enters the cold aisle at the open row ends;
  with 25 % tiles a 0.30 m layer raises that inflow by about two thirds and warms
  it by 2.5 K (`planes.json`). That the low pressure at the floor drives it is an
  inference. Simple momentum theory gives real jets a similar pressure before
  they merge, but this is not measured, and the model has no fast jets. The
  scripts and their output are in `01_hot_cold_aisle/verification/tile_budget/`.
  The layer thickness and strength cannot be looked up, so both were varied
  (0.30 instead of 0.15 m, factor 1.6 instead of 1.0). With 25 % tiles they move
  single racks by up to 6 K. With the 40 % tiles of the scenarios, up to 2.5 K
  in the legacy room and up to 4.3 K in the room with the 43 kW rack, mostly at
  the row ends; there the racks above 32 °C go from 1 to 2 or 3.
- **Racks.** Each rack is a closed cabinet (walls on top and sides) containing a
  heat source (its air-side power), a fan force and a flow resistance. Force and
  resistance balance at the design airflow `power / (cp x delta_t)`, sized with
  the density of the warmed air inside the cabinet. The printed table compares
  achieved and design flow for every rack; a rack that breathes warm air moves
  slightly less mass, as a fixed-speed fan does. The resistance is the same in
  every direction. The legacy racks use a 12 K rise (an assumption); the AI
  servers 16 K, close to their listed 1,550 CFM.
- **What is reported.** The inlet temperature compared with the limits is the
  hottest 0.4 m band of each rack's intake, not the average, because servers at
  the top of a rack breathe the top air.
- **Run length.** A run starts from still air at supply temperature. The rack
  inlet temperatures swing for a few hundred iterations, then drift, and settle
  only after 3,000 to 3,500 iterations in the baseline room. The residuals give
  no warning: by iteration 1,500 they have been nearly flat for several hundred
  iterations, and they drop further only near iteration 3,000. A run is therefore
  6,000 iterations long, saves its state every 200 iterations and averages the
  last twelve saved states (iterations 3,800 to 6,000). Averaged over
  iterations 950 to 1,500 instead, as in the first version, the baseline was
  off by 1.5 K rms and by 3.3 K at one rack.
- **Start-up test.** Every run compares the snapshots saved before the averaged
  part with the averaged ones, in blocks of three, in units of the scatter of
  the averaged snapshots. A block from the settled part reads between about 0.5
  and 1.5. If the block just before the averaged part reads more than 1.35, the
  run prints a warning. **A pass means only that no drift is visible inside the
  run. It cannot rule out a shift that comes later.** Tried at every possible
  stopping point of the 10,000-iteration runs, the test behaves in the rooms
  with the corrected grille setting: the stopping points it passes lie at most
  0.14 to 0.20 K rms (typically about 0.1 K) from the average of everything
  after them. Each run is one record, and its stopping points overlap, so each
  is one or two separate windows, not many trials. With the earlier
  return-grille setting it passes stopping points that lie 1.2 K rms (median;
  up to 1.4 K) from the later average, and the ones it flags are about as far
  off: in that room the test does not tell good stopping points from bad ones. The room
  looks settled from iteration 1,500 to 4,800 and then moves by 6 K at one
  rack. The limit is a rule of thumb, chosen with the baseline's long run in
  view; `figures/convergence.png` shows the
  whole history, so look at it. For a result that matters, run the case to
  10,000 iterations once and compare (`studies.sh long` does this for five cases).
- **Sampling error.** After the start-up the steady solver still does not settle
  to one state in most open rooms here: the fields keep wandering (in the
  baseline a hottest-band value scatters by about 0.4 K rms from snapshot to
  snapshot, and by up to about 3.5 K peak to peak at one rack), with
  a memory of about 160 iterations and a pattern that nearly repeats every 1,500
  iterations (both measured on a 10,000-iteration run of the baseline; the memory
  is 89 to 186 iterations on the three long runs with more supply air). Each
  hottest-band value is printed with two standard errors of its average, which
  allow for that memory, and the number of racks over a limit is given with the
  range those errors allow, for example "8 (range 7 to 8)". Differences smaller
  than the sampling error mean nothing. The stated error assumes the baseline's
  memory. A room that wanders more slowly has a larger error than stated, and a
  standard run cannot tell: the run with the earlier return-grille setting has a
  memory of about 775 iterations, and on its 10,000-iteration version the output
  says that the error is rough (one memory is used for every rack: about right
  for the room as a whole, too large at racks that swing fast, too small at
  racks that drift slowly). To average over a longer window, give the run more
  iterations and more snapshots, for example
  `--set solver.iterations=10000 --set solver.snapshot_every=100 --set solver.snapshots=61`
  (21 to 31 minutes). Rooms with a closed aisle, and the open
  room with a rear-door cooler, settle to one state.

## How it is checked

Every run:

1. Mass in against mass out, from the solver's own face flows.
2. Heat leaving through the return against heat put into the air, less two
   small terms that the solver's energy equation contains: the work of lifting
   the air from floor to ceiling, and the heat that turbulent mixing carries
   back into the fixed-temperature supply opening (each about 0.2 kW here).
3. Achieved rack airflow against design airflow.
4. The inlet averages recomputed by a separate calculation (`airpaths.py`) that
   takes the air flows and the mixing coefficient from the solver and solves
   the same energy equation itself, with a first-order scheme. Agreement within
   about half a kelvin is what this check can resolve. It is a consistency check
   of the energy solution and the averaging. It shares the flow field and the
   boundary conditions with the solver and cannot detect an error in those.
5. The start-up test, the sampling error of every hottest-band value, and the
   final residuals with their change over the averaging window (all stored in
   `result.json`).

Once, as studies (run by `studies.sh`, results on the viewer page):

- run length: the baseline run for 10,000 iterations, and what a run stopped at
  1,500 to 6,000 iterations would have reported against its settled average
  (`verification/sampling_study.py`, which also measures the solver's memory
  and tries the start-up test at every stopping point);
- late shift: the three runs with more supply air, the open rooms that wander
  most, run for 10,000 iterations and their 6,000-iteration results compared
  with the average of iterations 6,100 to 10,000;
- mesh size 0.15, 0.1 and 0.075 m (the last with 8,000 iterations);
- a time-accurate run of the 15 cm baseline continued from a steady result
  (`verification/transient_check.py`). It is a weak test: the same mesh and
  model, one starting state, and an 80 s average that holds about one slow
  swing. The 10 cm mesh used for the results was not run this way;
- another turbulence model; turbulent Prandtl number 1.0 against 0.85; rack fan
  stiffness halved and doubled; a faster set of solver relaxation factors;
- the return pressure condition used before an independent review
  (`solver.pressure_datum=floor`) against the corrected one, both run for
  10,000 iterations and compared rack by rack. The run with the old setting
  holds at most about four independent states in the 6,000 iterations compared
  (its memory, estimated at 775 iterations, is a lower bound: on a record this
  short the estimate levels off near 700 to 800 for any true memory from 3,000
  iterations up), so the comparison rests on columns that need no error model:
  whether the two runs' snapshots ever overlap, by how much their ranges miss
  each other, and the difference in each third of the record. It also gives an
  interval from Student's t on batch means, as a guide only: it is too narrow (on
  artificial records with no real difference it calls 13 % of racks different
  when both records have the baseline's memory and 19 to 31 % when the second
  record's memory is 775 to 3,000 iterations; with the second record cut into
  three batches, as the real one was, and the memories its estimate allows,
  25 to 57 %, where 5 % would be right; `verification/false_alarm_test.py`);
- the floor-tile model: open area, layer thickness, strength;
- left/right symmetry of the legacy room.

Provenance of two stored results. The two long runs in `verification/` were
made before the solver kept every snapshot: their saved history starts at
iteration 1,500, and the analysis takes the first iterations from the standard
baseline run, which follows the same path (two runs of one case agree exactly
at every common snapshot). The stored transient check was started from
iteration 3,000 of an earlier 0.15 m run and compared with the present
6,000-iteration average of that mesh; `studies.sh` would start it from 6,000.
`studies.sh` skips this check while `verification/transient_m15.csv` exists and
says so; delete that file and `runs/m15` to repeat it.

Not done: comparison of this room with measurements. Three open sets of
measurements for small server rooms were found: Wibron et al. 2018 (tables and
plots in the paper), Kuzay et al. 2022 and Aalborg University (datasets, the
latter first released in October 2025). Step 4 rebuilt the Aalborg room with the
same solver and server blocks, at given airflows (`04_aau_validation/`). At idle
its rack inlets are 0.67 K off, with the fan-coil airflow set from measured
temperatures; the planned mesh check passed, narrowly. At the four load steps
they are 0.47 to 0.56 K off, while the rack exhausts read up to 4.3 K low. Its
room air speeds are far too low.

## What the model leaves out

No space under the raised floor (every tile delivers the same flow and nothing
leaks), no cooling units (supply temperature and flow are inputs, not results),
no controls or failures, uniform heat over the rack height, no gaps inside
cabinets, adiabatic walls, no radiation, no liquid loop. Rack fans are a fixed
force, not a fan curve, so a rack that is starved of air does not speed up.
Containment is perfectly sealed, the best case. The AI rack's three servers
would fill only two-thirds of its height; where they sit was not modelled. The
legacy racks' 12 K rise is an assumption, and the room's supply was sized from
it.

## Step 3: chiller-free hours for Gulf climates

From the project's top folder:

```bash
cd 03_gulf_free_cooling
```

```bash
~/dc-venv/bin/python get_weather.py
```

```bash
~/dc-venv/bin/python gulf_hours.py
```

`get_weather.py` downloads typical-year weather files (TMYx 2011 to 2025) for
nine Gulf cities from climate.onebuilding.org, one at a time. The site limits
how fast it is asked; if a file is refused the script waits and asks again, and
if it still stops, run it again later: files already downloaded are kept. That site states no open licence,
so the files are not part of the project archive and `.gitignore` keeps them
(and `runs/`) out of a repository. `gulf_hours.py` then counts, hour by hour,
how often a dry cooler, an adiabatic cooler or a cooling tower can hold coolant
at 30, 35, 40 or 45 °C without a chiller. This covers the liquid loop only; the
heat that liquid-cooled racks still put into room air is not in these counts.
For each case it also reports:

- the chiller size still needed, four ways: the largest shortfall in any hour
  of the typical year, the shortfall in the 35th-worst hour of that year (not
  moved by one odd reading), at the ASHRAE 0.4 % design points, and at the
  20-year extreme temperatures from the weather file header. Where a file's most
  humid hour is above the station's own 20-year extreme wet bulb the city is
  marked §: file and header disagree and the file cannot say which is right,
  so read both values;
- the water used (evaporation plus bleed-off or blowdown, both at four cycles
  of concentration). For the adiabatic cooler this is a band, from pads wetted
  only as much as needed to pads fully wet whenever they are on; pads are off in
  hours when they could not take any load off the chiller. The tower figure
  treats all heat as evaporated: somewhat high on the humid coast, low in hot
  dry air, where the tower also cools the air and evaporates more. It is also
  charged for the whole load in every hour, while the pad figures leave the
  chiller's share to air;
- the coolant temperature needed for 99.5 % of hours;
- the hours in which outside air is inside the ASHRAE recommended envelope
  (temperature, dew point and relative humidity; air colder than 18 °C is
  assumed mixed with room air up to 18 °C);
- how the dry-cooler count moves when the total temperature step is varied
  from 6 to 15 K, and how the tower count moves with a 7 K approach or with
  the approach from tower theory (Merkel method: a tower of fixed size that
  gives 5 K at the design wet bulb, for a water temperature rise of 6 to 10 K
  and a water-to-air ratio of 1.2 to 1.6; a combination whose design Merkel
  number is above 3 needs more fill than towers are built with and is left
  out, which happens only for Riyadh). Theory matters at cool coolant:
  Dubai at 30 °C drops from 43 % to between 5 and 16 % of hours. Sized on the
  file's own 0.4 % wet bulb (32.1 °C), the tower gives 2 to 10 %;
- how much the count changes with whole-degree rounding of the airport readings;
- three checks of each file's humidity record against the design values in its
  own header. Five of the nine files fail one of them; the output marks which.
  All nine are more humid in their hottest hours than their header says (by
  1.6 to 11 K wet bulb), so the unmarked ones lean the same way in smaller measure.

Airport records. `isd_check.py` compares the Dubai, Abu Dhabi, Riyadh and
Dammam typical years with the airports' hourly records (NOAA ISD-Lite,
2011-2024). Dubai's file is more humid than any recorded year, so its
adiabatic and tower figures are likely pessimistic. Abu Dhabi's typical year
is milder than its worst recorded year (2020). The airport files are not
included; the script says where to get them and where to put them, and
`isd_check.py --download` fetches them.

Results and figures land in `results/`. A one-city run
(`gulf_hours.py --city dubai`) writes to `results/dubai/`. Any other EPW file
put in `weather/` is counted too, under the station name in its file name
(climate.onebuilding.org files) or else under the file name itself.

Coolant temperatures are those entering the rack. The facility water behind the
distribution unit is colder by `CDU_APPROACH`.

The assumptions are the constants at the top of `gulf_hours.py` (approach
temperatures of 6 K for a dry cooler, 5 K for a tower with its heat exchanger
in every hour, 4 K for the distribution unit; pads that close 80 % of the gap to
the wet-bulb temperature; a coolant temperature rise of 10 K).
The answer is sensitive to them: change them and run again.

Limits: a typical year hides bad years, and its hottest hour is about 1 to 7 K
cooler than the 20-year extreme; airport stations are not building sites; hours
are not energy or peak capacity. On the coast, hours that are both hot and
fairly humid do occur (the script counts them), so a design should be checked
at the hottest hours, the most humid hours and a combined point.

## Disk space

| Item | Size | When |
|------|------|------|
| Ubuntu under WSL2 | about 1.5 GB | once |
| OpenFOAM and its libraries | about 0.5 GB | once |
| Python environment (mostly the 3D library) | about 0.9 GB | once |
| Each run at default settings | about 10 MB | per run |
| Each run with `--keep-data` | about 650 MB | per run |

While a run is solving it needs about 1.4 GB of working space, because all
thirty saved states are kept until the figures are made; then they are deleted.
A 10,000-iteration run with a snapshot every 100 needs about 4.5 GB while it
runs and a fine-mesh run about 3 GB, so `studies.sh` wants about 5.5 GB free
(`run.py` keeps a fifth of the free space in reserve and refuses a run that
would need more). The
transient check leaves `runs/m15_transient` (about 0.7 GB). Halving
`mesh.cell_size` multiplies run size and run time by about eight. Delete any
folder under `runs/` when it is no longer needed.

## Files

```
01_hot_cold_aisle/
  params.yaml      the numbers you change
  run.py           generate the case, run OpenFOAM, make figures
  foamcase.py      writes the OpenFOAM case (mesh, boundary conditions, rack and tile models)
  post.py          reads results, computes rack and room numbers, draws figures
  airpaths.py      where each rack's intake air comes from; second solution of the temperature field
  compare.py       side-by-side image of several runs
  export_view.py   packs a run for the 3D viewer
  studies.sh       every run shown on the viewer page
  comparisons.sh   redraws the comparison images in comparisons/
  verification/    run-length and sampling study, paired comparison of two long runs, transient
                   cross-check, the results as first published (1,500 iterations), earlier mesh study,
                   review_rounds.py (draws examples/review_rounds.png, findings per review round),
                   tile_budget/ (momentum budget of the floor-tile force)
  comparisons/     comparison images and their CSV tables
  runs/<name>/     one folder per run (results/<name>/ in the archive holds the numbers of the runs shown)
03_gulf_free_cooling/
  get_weather.py   downloads the weather files
  gulf_hours.py    the hour count and its figures
  isd_check.py     checks four typical years against the airports' hourly records
viewer/
  index.html       the explorer page
  build_data.py    collects run results into viewer/data and viewer/img
  preview.png      the picture at the top of this page
examples/          figures of the baseline and legacy runs, the comparison images (including
                   tile_settings.png) and review_rounds.png
requirements.txt   Python packages
requirements-tested.txt   the exact versions the results were made with
Dockerfile         the same environment as a container
```

## Licence and credits

- Code: MIT licence (`LICENSE`).
- Figures, the explorer page text and the result files made here: CC BY 4.0
  (https://creativecommons.org/licenses/by/4.0/). Credit "dc-cfd contributors".
- `04_aau_validation/data/` holds inputs derived from the Aalborg University
  server-room dataset by Melgaard, Juul, Nielsen and Jensen, Zenodo,
  DOI 10.5281/zenodo.21262042 (version 5), CC BY 4.0. Server positions,
  airflows and the rack power split come from Table 1 of Sarikaya et al.,
  Scientific Reports 15:24952 (2025). See `04_aau_validation/README.md`.
- The weather files are not included; `03_gulf_free_cooling/get_weather.py`
  downloads them from their source. Nor are the airport records;
  `03_gulf_free_cooling/isd_check.py --download` fetches them from NOAA.
