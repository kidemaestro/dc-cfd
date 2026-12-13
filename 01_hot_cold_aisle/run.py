#!/usr/bin/env python3
"""Generate the case, run OpenFOAM, make the figures.

    python3 run.py                         # uses params.yaml
    python3 run.py --name ai29 --set special_racks.0.power_kw=28.6
    python3 run.py --post-only             # redo the figures without re-solving
    python3 run.py --keep-data             # keep raw OpenFOAM output (about 650 MB) for ParaView

Everything for one run lives in runs/<name>/ ; figures in runs/<name>/figures/.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import yaml

import foamcase
import post

HERE = Path(__file__).resolve().parent


# Every setting the code reads, per group: (required, optional). A key outside this list is refused with a suggestion,
# so that a misspelling is not silently ignored, and a missing required key is named. The list is fixed here rather
# than read from params.yaml, so that editing params.yaml cannot make a stored run unreadable.
SCHEMA = {
    "room": ({"hot_aisle_width", "cold_aisle_width", "end_clearance", "ceiling_height"}, set()),
    "racks": ({"per_row", "width", "depth", "height", "power_kw", "delta_t"},
              {"cabinet_walls", "liquid_fraction", "rear_door_fraction"}),
    "cooling": ({"supply_temp_c", "supply_airflow_m3s"}, set()),
    "tiles": (set(), {"open_fraction", "jet_height", "momentum_factor"}),
    "limits": (set(), {"class", "recommended_c", "allowable_c"}),
    "mesh": ({"cell_size"}, set()),
    "solver": ({"iterations"}, {"snapshots", "snapshot_every", "relaxation", "cores", "turbulence_model",
                                "turbulent_prandtl", "pressure_datum", "rack_pressure_drop_pa"}),
    "plots": (set(), {"plan_height", "inlet_band_m", "t_min_c", "t_max_c", "credit"}),
}
TOP_KEYS = set(SCHEMA) | {"name", "special_racks", "containment"}
PLOT_DEFAULTS = {"plan_height": 1.7, "inlet_band_m": 0.4, "t_min_c": 20, "t_max_c": 50, "credit": ""}
RACK_KEYS = {"row", "position", "power_kw", "delta_t", "label", "liquid_fraction", "rear_door_fraction"}
TEXT_KEYS = ("label", "credit", "name")          # free text: kept as typed, never read as YAML


def apply_override(params, text):
    """Apply one --set KEY=VALUE. Unknown keys, missing list entries and malformed items stop with a message."""
    import difflib
    if "=" not in text:
        raise SystemExit(f"--set needs KEY=VALUE, for example --set cooling.supply_airflow_m3s=8.5; got {text!r}")
    key, value = text.split("=", 1)
    key = key.strip()
    parts = key.split(".")
    node, path = params, []
    for i, part in enumerate(parts):
        last = i == len(parts) - 1
        if isinstance(node, list):
            if not part.isdigit() or int(part) >= len(node):
                raise SystemExit(f"--set {key}: {'.'.join(path)} has {len(node)} entr{'y' if len(node) == 1 else 'ies'} "
                                 f"(numbered from 0); {part!r} is not one of them. To add a rack, edit the params file.")
            part = int(part)
        elif isinstance(node, dict):
            known = set(node)
            if not path:
                known |= TOP_KEYS
            elif len(path) == 1 and path[0] in SCHEMA:
                known |= SCHEMA[path[0]][0] | SCHEMA[path[0]][1]
            elif len(path) == 2 and path[0] == "special_racks":
                known |= RACK_KEYS
            if part not in known:
                close = difflib.get_close_matches(part, sorted(known), n=1)
                hint = f"; did you mean {'.'.join(path + [close[0]])}?" if close else ""
                where = "the top level" if not path else ".".join(path)
                raise SystemExit(f"--set {key}: unknown setting {part!r} under {where}{hint} "
                                 f"(known: {', '.join(sorted(map(str, known)))})")
        else:
            raise SystemExit(f"--set {key}: {'.'.join(path)} is a single value, not a group of settings")
        path.append(str(part))
        if last:
            if parts[-1] in TEXT_KEYS:
                node[part] = value
            elif not value.strip():
                raise SystemExit(f"--set {key}= needs a value")
            else:
                try:
                    v = yaml.safe_load(value)
                except yaml.YAMLError:
                    v = value                        # not valid YAML: keep the text as typed
                if isinstance(v, str):
                    try:
                        v = float(v)                 # YAML reads 6e3 or 1e-1 as text; take them as numbers
                    except ValueError:
                        pass
                old = node[part] if (isinstance(node, list) or part in node) else None
                if isinstance(old, dict) and not isinstance(v, dict) or isinstance(old, list) and not isinstance(v, list):
                    example = f"{key}.{next(iter(old))}" if isinstance(old, dict) and old else f"{key}.0.power_kw"
                    raise SystemExit(f"--set {key}: {key} is a group of settings; set one of them, for example "
                                     f"--set {example}=VALUE")
                node[part] = v
        else:
            if isinstance(node, dict) and node.get(part) is None:
                node[part] = [] if part == "special_racks" else {}       # a missing or empty group
            node = node[part]


def check_keys(params):
    """Every key of the final settings must be known (see SCHEMA) and every required one present: a misspelling in
    the params file or inside a whole-group --set value is refused like a misspelled --set key."""
    import difflib

    def refuse(where, k, known):
        close = difflib.get_close_matches(str(k), sorted(map(str, known)), n=1)
        raise SystemExit(f"unknown setting {k!r} under {where}" + (f"; did you mean {close[0]}?" if close else "")
                         + f" (known: {', '.join(sorted(map(str, known)))})")

    if not isinstance(params, dict):
        raise SystemExit("the settings must be of the form key: value")
    for k in list(params):
        v = params[k]
        if k not in TOP_KEYS:
            refuse("the top level", k, TOP_KEYS)
        if k == "special_racks":
            if v is None:
                params[k] = []
            elif not isinstance(v, list) or not all(isinstance(r, dict) for r in v):
                raise SystemExit("special_racks must be a list of racks, each a group of settings (or left out)")
            for i, r in enumerate(params[k]):
                for rk in r:
                    if rk not in RACK_KEYS:
                        refuse(f"special_racks.{i}", rk, RACK_KEYS)
        elif k in SCHEMA:
            req, opt = SCHEMA[k]
            if v is None:
                v = params[k] = {}
            if not isinstance(v, dict):
                raise SystemExit(f"{k} must be a group of settings ({', '.join(sorted(req | opt))}); got {v!r}")
            for kk in v:
                if kk not in req | opt:
                    refuse(k, kk, req | opt)
    for g, (req, _) in SCHEMA.items():
        missing = sorted(req - set(params.get(g) or {}))
        if missing:
            raise SystemExit(f"the settings lack {', '.join(g + '.' + m for m in missing)}")


def check_name(name):
    """A run name is one plain folder name inside runs/."""
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name or ""):
        raise SystemExit(f"run name {name!r}: use letters, digits, '_', '-' and '.', starting with a letter or digit "
                         "(it becomes a folder inside runs/)")


def check_plots(params):
    """Figure settings and limit temperatures, checked before anything is deleted or written."""
    pl = params["plots"] = params.get("plots") or {}
    for k, v in PLOT_DEFAULTS.items():
        pl.setdefault(k, v)
    cr = pl.get("credit")
    if isinstance(cr, bool) or not isinstance(cr, (str, int, float, type(None))):
        raise SystemExit(f"plots.credit must be text; got {cr!r}")
    pl["credit"] = "" if cr is None else str(cr).strip()
    ceil = float(params["room"]["ceiling_height"])
    foamcase.number(pl.get("plan_height", 1.7), "plots.plan_height", 0.05, ceil, "m above the floor")
    foamcase.number(pl.get("inlet_band_m", 0.4), "plots.inlet_band_m", 0.05, float(params["racks"]["height"]), "m")
    lo = foamcase.number(pl.get("t_min_c", 20), "plots.t_min_c", -50.0, 150.0, "C")
    hi = foamcase.number(pl.get("t_max_c", 50), "plots.t_max_c", -50.0, 150.0, "C")
    if not lo < hi:
        raise SystemExit("plots.t_min_c must be lower than plots.t_max_c")
    lim = params.get("limits") or {}
    for k in ("recommended_c", "allowable_c"):
        if k in lim:
            foamcase.number(lim[k], f"limits.{k}", 0.0, 100.0, "C")
    rec, allow, _ = post.limits(params)
    if not rec < allow:
        raise SystemExit(f"the recommended limit ({rec:g} C) must be below the allowable one ({allow:g} C)")


def sh(cmd, case, log):
    """Run one OpenFOAM tool inside the case folder, logging to log.<name>."""
    env = dict(os.environ)
    env.setdefault("WM_PROJECT_DIR", "/usr/share/openfoam")   # Ubuntu 'apt install openfoam' location
    with open(case / f"log.{log}", "w") as f:
        result = subprocess.run(cmd, cwd=case, stdout=f, stderr=subprocess.STDOUT, env=env)
    if result.returncode != 0:
        tail = "".join(open(case / f"log.{log}").readlines()[-25:])
        sys.exit(f"\n{' '.join(cmd)} failed. Last lines of {case / ('log.' + log)}:\n{tail}")


def solve(params, case):
    cores = int(params["solver"].get("cores", 1))
    cores = max(1, min(cores, os.cpu_count() or 1))
    params["solver"]["cores"] = cores

    if case.resolve().parent != (HERE / "runs").resolve():          # never delete anything outside runs/
        raise SystemExit(f"refusing to write a run outside runs/: {case}")
    if case.exists():
        shutil.rmtree(case)
    L, n_cells = foamcase.write_case(params, case)
    print(f"  mesh: {n_cells:,} cells, {len(L['racks'])} racks, {L['power'] / 1000:.0f} kW IT load "
          f"({L['room_heat'] / 1000:.0f} kW to room air), rack demand {L['q_racks']:.2f} m3/s "
          f"vs supply {L['q_supply']:.2f} m3/s")
    if L["open_fraction"] < 1:
        print(f"  tiles: {100 * L['open_fraction']:.0f} % open, {L['w_supply'] / L['open_fraction']:.1f} m/s through the holes, "
              f"needs about {L['plenum_pa']:.0f} Pa under the floor (typical rooms run 8-25 Pa)")

    sh(["blockMesh"], case, "blockMesh")
    if L["baffles"]:                       # cabinet walls and containment are thin internal walls
        sh(["topoSet"], case, "topoSet")
        sh(["createBaffles", "-overwrite"], case, "createBaffles")
    if (case / "0").exists():
        shutil.rmtree(case / "0")
    shutil.copytree(case / "0.orig", case / "0")
    t0 = time.time()
    if cores > 1:
        sh(["decomposePar", "-force"], case, "decomposePar")
        mpi = ["mpirun", "-np", str(cores), "--oversubscribe"]
        if hasattr(os, "geteuid") and os.geteuid() == 0:
            mpi.append("--allow-run-as-root")
        print(f"  solving on {cores} cores ({params['solver']['iterations']} iterations) ...", flush=True)
        sh(mpi + ["buoyantSimpleFoam", "-parallel"], case, "solver")
        sh(["reconstructPar"], case, "reconstructPar")
        for d in case.glob("processor*"):
            shutil.rmtree(d)
    else:
        print(f"  solving on 1 core ({params['solver']['iterations']} iterations) ...", flush=True)
        sh(["buoyantSimpleFoam"], case, "solver")
    print(f"  solver finished in {time.time() - t0:.0f} s")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("params", nargs="?", default=str(HERE / "params.yaml"))
    ap.add_argument("--name", help="run name (default: 'name' in the params file)")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                    help="override a parameter, e.g. cooling.supply_temp_c=24")
    ap.add_argument("--post-only", action="store_true", help="skip the solver, just redo figures")
    ap.add_argument("--keep-data", action="store_true",
                    help="keep the raw OpenFOAM output (about 650 MB per run at the default settings, e.g. to open in ParaView)")
    args = ap.parse_args()

    params = yaml.safe_load(open(args.params))
    if not isinstance(params, dict):
        raise SystemExit(f"{args.params} does not hold settings of the form key: value")
    for item in args.set:
        apply_override(params, item)
    if args.name is not None:
        params["name"] = args.name
    name = params.get("name")
    if name is None or isinstance(name, bool) or not isinstance(name, (str, int, float)):
        raise SystemExit("Give the run a name: --name NAME, or a line  name: NAME  in the params file")
    params["name"] = str(name)
    check_name(params["name"])
    case = HERE / "runs" / params["name"]
    print(f"Run '{params['name']}'  ->  {case}")
    # a run folder is a real folder inside runs/: never a link (to another run, or to a place outside runs/)
    if case.is_symlink():
        raise SystemExit(f"runs/{case.name} is a link to {case.resolve()}; give each run a folder of its own inside runs/")
    if case.resolve().parent != (HERE / "runs").resolve():
        raise SystemExit(f"runs/{case.name} leads to {case.resolve()}, outside runs/; a run is only written inside runs/")

    if not args.post_only:
        # refuse a bad setting before the old results are deleted: solver and mesh settings, room layout, limit
        # class, and whether the saved states fit on the disk
        check_keys(params)
        foamcase.check_solver(params, quiet=True)
        L = foamcase.layout(params)
        check_plots(params)
        need = foamcase.disk_estimate(params, L)
        (HERE / "runs").mkdir(exist_ok=True)
        free = shutil.disk_usage(HERE / "runs").free + (sum(f.stat().st_size for f in case.rglob("*") if f.is_file())
                                                        if case.exists() else 0)
        if need > 0.8 * free:
            raise SystemExit(f"This run would keep about {need / 1e9:.1f} GB of saved states on disk at its peak "
                             f"(about {free / 1e9:.1f} GB free). Save fewer states (a larger solver.snapshot_every) "
                             f"or use a coarser mesh. (A fifth of the free space is kept in reserve.)")
        if need > 5e9:
            print(f"  note: this run keeps about {need / 1e9:.1f} GB of saved states on disk until the figures are made.")
        for f in ("result.vtu", "result_return.vtp", "result_raw.json", "result.json"):
            (case / f).unlink(missing_ok=True)
        solve(params, case)
        yaml.safe_dump(params, open(case / "params_used.yaml", "w"), sort_keys=False)
    else:
        if not case.is_dir() or not any(case.iterdir()):
            found = sorted(d.name for d in (HERE / "runs").glob("*") if (d / "result.json").exists())
            raise SystemExit(f"No run called {params['name']!r} in runs/. Finished runs: {', '.join(found) or 'none'}")
        # the stored fields belong to the settings the run was made with. --set may change only how they are read
        # (limits, figure options); the settings used are written back once the figures are made, so that every
        # file of the run agrees. A run that stopped before it stored its settings (interrupted after the solver)
        # takes the params file and the --set options it was started with.
        stored = case / "params_used.yaml"
        had_stored = stored.exists()
        bad = [t for t in args.set if not (t.split("=", 1)[0].strip().startswith(("limits.", "plots."))
                                           or t.split("=", 1)[0].strip() in ("limits", "plots"))]
        if bad and had_stored:
            raise SystemExit(f"--post-only keeps the stored flow field, so only limits.* and plots.* settings can be "
                             f"changed with it; to change {', '.join(t.split('=', 1)[0] for t in bad)}, run without --post-only.")
        if had_stored:
            params = yaml.safe_load(open(stored))
            if not isinstance(params, dict):
                raise SystemExit(f"runs/{case.name}/params_used.yaml does not hold settings; delete it to fall back on "
                                 f"the params file")
            for item in args.set:
                apply_override(params, item)
            params["name"] = case.name
            print(f"  using the settings stored with the run (runs/{case.name}/params_used.yaml); "
                  f"change limits or figure options with --set")
            if open(stored).readline().startswith("# settings taken from"):
                print("  note: these settings were taken from a params file when the run was re-processed, not stored "
                      "by the run itself; they must match the ones it was made with.")
        else:
            print(f"  note: runs/{case.name} has no params_used.yaml (the run stopped before storing its settings); "
                  f"using {args.params} with any --set on top. Give the params file and the --set options the run was "
                  "started with: the result is read with these settings and they are stored with it.")
        check_keys(params)
        foamcase.layout(params)
        check_plots(params)

    before = (case / "result.json").read_bytes() if args.post_only and (case / "result.json").exists() else None
    try:
        post.make_figures(params, case)
    except BaseException:
        if args.post_only:                                   # leave the run as it was: result.json and settings agree
            if before is not None:
                (case / "result.json").write_bytes(before)
            else:
                (case / "result.json").unlink(missing_ok=True)
            print("  the figures were not finished; result.json is left as it was")
        raise
    if args.post_only and (args.set or not had_stored):
        had = (case / "params_used.yaml").exists()
        source = open(case / "params_used.yaml").readline() if had else ""
        with open(case / "params_used.yaml", "w") as fh:
            if not had:
                fh.write(f"# settings taken from {args.params} when this run was re-processed; the run stored none\n")
            elif source.startswith("# settings taken from"):
                fh.write(source)
            yaml.safe_dump(params, fh, sort_keys=False)
        print(f"  settings written to runs/{case.name}/params_used.yaml")

    # The figures only need the two small result.* files; drop the bulky solver output.
    if not args.keep_data and not args.post_only:
        for d in list(case.iterdir()):
            if d.is_dir() and (d.name.replace(".", "").isdigit() and d.name != "0" or d.name.startswith("processor")):
                shutil.rmtree(d)
        shutil.rmtree(case / "constant" / "polyMesh", ignore_errors=True)
        shutil.rmtree(case / "postProcessing", ignore_errors=True)
        (case / "log.solver").unlink(missing_ok=True)


if __name__ == "__main__":
    main()
