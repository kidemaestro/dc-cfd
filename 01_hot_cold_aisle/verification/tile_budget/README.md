# Tile momentum budget

These scripts check what the floor-tile momentum source does in the step-1 model.
They read finished runs and change nothing in them. They are model diagnostics,
not a check against a measured tile.

## Scripts

- `budget.py RUN TIME [TIME ...]`: momentum budget of the 0.15 m force layer over
  the cold aisle, from the raw fields at the given times. Writes `budget_RUN.json`.
- `raw_check.py RUN T0 T1 DT`: face fluxes and pressures in the cold aisle,
  averaged over the saved times from T0 to T1 in steps of DT. Writes `raw_RUN.json`.
- `tile_planes.py [RUN ...]`: vertical momentum and mass flux over the cold-aisle
  floor at several heights, from each run's time-averaged `result.vtu`. With no
  argument it reads the 14 runs listed in the script. Writes `planes.json`.
- `table.py`: reads `planes.json` and writes `table.json`, the extra upward
  momentum compared with a reference without the force.
- `foamread.py`: small readers for ASCII OpenFOAM files, used by the first two.

## Running them

`budget.py` and `raw_check.py` need the raw time folders of a run. Only runs made
with `run.py --keep-data` keep them; here those are `runs/baseline_long` and
`runs/m15_transient`.

`budget.py`, `raw_check.py` and `tile_planes.py` import `foamcase.py` from the
step-1 folder, read only. Run them with
`PYTHONDONTWRITEBYTECODE=1` (or `python3 -B`), so that no `__pycache__` is written
into that folder. They find the step-1 folder two levels up; set `DC_CFD_STEP1`
to use another one.

```
cd 01_hot_cold_aisle/verification/tile_budget
PYTHONDONTWRITEBYTECODE=1 python3 budget.py baseline_long 7000 10000
PYTHONDONTWRITEBYTECODE=1 python3 raw_check.py baseline_long 4000 10000 400
PYTHONDONTWRITEBYTECODE=1 python3 tile_planes.py
python3 table.py
```

## Results

- With 40 % tiles (`baseline_long`, 10 cm mesh), the p_rgh step across the
  0.15 m layer is 2.258 Pa. That is 97.1 % of force x height (2.325 Pa).
- p_rgh is OpenFOAM's pressure with the weight of the air removed. The static
  pressure itself rises only 0.49 Pa over the layer (`raw_baseline_long.json`).
  Most of the difference is the weight of the air: rho g h is 1.737 Pa over 0.15 m.
- Higher up, from 0.3 to 1.0 m, only about 3 to 7 % of the force shows as extra
  upward momentum. In `table.json` the range is 2.4 to 7.5 %; one plane of
  `leg25_m15` gives -1.3 %.
- On the 15 cm mesh (`m15_transient`) the layer is one cell thick. The step to the
  first cell centre above it is 2.30 Pa (99 %). The face value at 0.15 m in
  `budget_m15_transient.json` is interpolated and shows only about half of that.
