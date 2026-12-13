#!/usr/bin/env python3
"""Build the Aalborg server-room case, run OpenFOAM, compare with the measurements.

    python3 run_aau.py                                   # aau_params.yaml (idle period)
    python3 run_aau.py --name aau_p100 --set period=p100
    python3 run_aau.py --name aau_idle --post-only       # redo the comparison without re-solving
    python3 run_aau.py --keep-data                       # keep the raw OpenFOAM output

Without --keep-data the raw output is deleted after the comparison; result.vtu (window-averaged T, U, k),
post_cache.json (sensor-cell histories and heat balance) and log.solver.gz are kept, so --post-only still works.

Results: runs/<name>/result.json, runs/<name>/comparison.csv, runs/<name>/figures/.
"""
import argparse
import gzip
import hashlib
import os
import shutil
import sys
import time
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "01_hot_cold_aisle"))
import aau_case                                      # noqa: E402
import aau_post                                      # noqa: E402
from run import sh, check_name                       # noqa: E402  (step-1 runner helpers)


def apply_override(params, text):
    """--set a.b.c=value (value read as YAML)."""
    if "=" not in text:
        raise SystemExit(f"--set needs KEY=VALUE; got {text!r}")
    key, val = text.split("=", 1)
    parts = key.strip().split(".")
    node = params
    for k in parts[:-1]:
        if not isinstance(node, dict) or k not in node:
            raise SystemExit(f"--set {key}: no setting called {k!r} here")
        node = node[k]
    if not isinstance(node, dict) or (parts[-1] not in node and len(parts) > 1 and parts[-1] not in
                                      ("airflow_scale", "relaxation", "turbulence_intensity", "cabinet_power_W",
                                       "heated_depth", "jet_speed", "discharge", "slot_height", "nudge")):
        raise SystemExit(f"--set {key}: no setting called {parts[-1]!r}")
    node[parts[-1]] = yaml.safe_load(val)


def solve(params, case):
    cores = max(1, min(int(params["solver"].get("cores", 1)), os.cpu_count() or 1))
    params["solver"]["cores"] = cores
    if case.resolve().parent != (HERE / "runs").resolve():
        raise SystemExit(f"refusing to write a run outside runs/: {case}")
    if case.exists():
        shutil.rmtree(case)
    L, info = aau_case.write_case(params, case)
    print(f"  mesh: {info['cells']:,} cells in {info['blocks']} blocks; IT load {info['power_W']:.0f} W; "
          f"server airflow {info['q_servers_m3s']:.3f} m3/s; fan coils {info['q_fan_coils_m3s']:.3f} m3/s")
    for f in info["fan_coils"]:
        sl = f["slot"]
        print(f"  fan coil {f['name']}: {f['q']:.3f} m3/s at {f['t_supply']:.2f} C through {f['a_slot']:.3f} m2 "
              f"(y {sl[1]:.3f}-{sl[4]:.3f}, z {sl[2]:.3f}-{sl[5]:.3f}) at {f['u_slot']:.2f} m/s "
              f"(measured {f['u_measured']:.2f})")
    sh(["blockMesh"], case, "blockMesh")
    sh(["topoSet"], case, "topoSet")
    sh(["createBaffles", "-overwrite"], case, "createBaffles")
    sh(["checkMesh"], case, "checkMesh")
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
    print(f"  solver finished in {time.time() - t0:.0f} s", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("params", nargs="?", default=str(HERE / "aau_params.yaml"))
    ap.add_argument("--name")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    ap.add_argument("--post-only", action="store_true")
    ap.add_argument("--keep-data", action="store_true")
    ap.add_argument("--mesh-only", action="store_true", help="build and check the mesh, do not solve")
    args = ap.parse_args()
    params = yaml.safe_load(open(args.params))
    for item in args.set:
        apply_override(params, item)
    if args.name:
        params["name"] = args.name
    params["provenance"] = dict(params_file=str(Path(args.params).resolve()),
                                params_file_sha256=hashlib.sha256(Path(args.params).read_bytes()).hexdigest(),
                                overrides=list(args.set))
    check_name(str(params["name"]))
    case = HERE / "runs" / str(params["name"])
    print(f"Run '{params['name']}' (period {params['period']})  ->  {case}")
    (HERE / "runs").mkdir(exist_ok=True)
    if args.mesh_only:
        if case.exists():
            shutil.rmtree(case)
        L, info = aau_case.write_case(params, case)
        sh(["blockMesh"], case, "blockMesh")
        sh(["topoSet"], case, "topoSet")
        sh(["createBaffles", "-overwrite"], case, "createBaffles")
        sh(["checkMesh"], case, "checkMesh")
        print(f"  mesh: {info['cells']:,} cells; see {case}/log.checkMesh")
        return
    if not args.post_only:
        solve(params, case)
        yaml.safe_dump(params, open(case / "params_used.yaml", "w"), sort_keys=False)
    else:
        params = yaml.safe_load(open(case / "params_used.yaml"))
    aau_post.make_results(params, case)
    if not args.keep_data and not args.post_only:
        if (case / "log.solver").exists():
            with open(case / "log.solver", "rb") as src, gzip.open(case / "log.solver.gz", "wb") as dst:
                shutil.copyfileobj(src, dst)
            (case / "log.solver").unlink()
        for d in list(case.iterdir()):
            if d.is_dir() and (d.name.replace(".", "").isdigit() and d.name != "0" or d.name.startswith("processor")):
                shutil.rmtree(d)
        shutil.rmtree(case / "constant" / "polyMesh", ignore_errors=True)


if __name__ == "__main__":
    main()
