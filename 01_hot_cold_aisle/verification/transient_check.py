#!/usr/bin/env python3
"""Cross-check a steady result with a time-accurate run.

The room model is solved as a steady flow (buoyantSimpleFoam) and the last
snapshots are averaged. The steady solver does not settle, so this script
answers the question "is that average the same as the time average of a
time-accurate run of the same model?": it restarts a finished run with the
transient solver (buoyantPimpleFoam), lets it run for a few room air-changes,
time-averages the rack inlet temperatures and compares them with the steady
numbers, rack by rack, against the sampling error of both averages.

It is a weak test: the transient run starts from the steady field, and two
minutes is only a few of the room's own time scales, so agreement shows that
the steady average is not far from a short time average, not that a long
time average would be the same.

It is the same turbulence model, mesh and sources, so it tests the averaging,
not the model against reality.

    python3 verification/transient_check.py --run m15 --seconds 120

The steady run must still have its raw solver output (run.py --keep-data).
Output: verification/transient_<run>.csv and .png
"""
import argparse
import csv
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))

import foamcase  # noqa: E402
import post      # noqa: E402
import run as runner  # noqa: E402


def edit(path, pattern, replacement, count=1, flags=re.S):
    text = path.read_text()
    new, n = re.subn(pattern, replacement, text, count=count, flags=flags)
    if n == 0:
        sys.exit(f"could not adapt {path}: pattern {pattern!r} not found")
    path.write_text(new)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, help="name of a finished steady run kept with --keep-data")
    ap.add_argument("--seconds", type=float, default=120.0, help="physical time to simulate")
    ap.add_argument("--average-from", type=float, default=40.0, help="start of the averaging window, s")
    ap.add_argument("--max-courant", type=float, default=1.0)
    ap.add_argument("--time-scheme", default="backward", help="backward (second order) or Euler")
    ap.add_argument("--post-only", action="store_true")
    args = ap.parse_args()

    src = ROOT / "runs" / args.run
    case = ROOT / "runs" / f"{args.run}_transient"
    P = yaml.safe_load(open(src / "params_used.yaml"))
    L = foamcase.layout(P)
    steady = json.load(open(src / "result.json"))
    cores = int(P["solver"].get("cores", 1))

    if not args.post_only:
        times = sorted((d for d in src.iterdir() if d.is_dir() and re.fullmatch(r"[1-9]\d*", d.name)),
                       key=lambda d: int(d.name))
        if not times or not (src / "constant/polyMesh/owner").exists():
            sys.exit(f"{src} has no raw solver output. Re-run it with:  python3 run.py --name {args.run} --keep-data")
        if case.exists():
            shutil.rmtree(case)
        case.mkdir(parents=True)
        shutil.copytree(src / "system", case / "system")
        shutil.copytree(src / "constant", case / "constant")
        shutil.copytree(times[-1], case / "0")                    # start from the last steady snapshot
        shutil.rmtree(case / "0" / "uniform", ignore_errors=True)
        (case / "case.foam").write_text("")

        write_every = 2.0
        edit(case / "system/controlDict", r"application.*", f"""application     buoyantPimpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {args.seconds:g};
deltaT          0.02;
adjustTimeStep  yes;
maxCo           {args.max_courant:g};
maxDeltaT       0.25;
writeControl    adjustableRunTime;
writeInterval   {write_every:g};
purgeWrite      0;
writeFormat     ascii;
writePrecision  7;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;
""")
        edit(case / "system/fvSchemes", r"default steadyState;", f"default {args.time_scheme};")
        edit(case / "system/fvSchemes", r"bounded Gauss", "Gauss", count=0)
        edit(case / "system/fvSolution", r"solvers\s*\{.*", """solvers
{
    "rho.*"         { solver diagonal; }
    p_rgh
    {
        solver          GAMG;
        smoother        GaussSeidel;
        tolerance       1e-8;
        relTol          0.01;
    }
    p_rghFinal      { $p_rgh; relTol 0; }
    "(U|h|k|epsilon)"
    {
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-8;
        relTol          0.1;
    }
    "(U|h|k|epsilon)Final" { $U; relTol 0; }
}

PIMPLE
{
    momentumPredictor yes;
    nOuterCorrectors 1;
    nCorrectors     3;
    nNonOrthogonalCorrectors 0;
    pRefCell        0;
    pRefValue       1e5;
}

relaxationFactors
{
    equations   { ".*" 1; }
}
""")
        if cores > 1:
            runner.sh(["decomposePar"], case, "decomposePar")
            runner.sh(["mpirun", "-np", str(cores), "--oversubscribe", "--allow-run-as-root",
                       "buoyantPimpleFoam", "-parallel"], case, "solver")
            runner.sh(["reconstructPar"], case, "reconstructPar")
            for d in case.glob("processor*"):
                shutil.rmtree(d)
        else:
            runner.sh(["buoyantPimpleFoam"], case, "solver")

    # ---- rack inlet temperatures over time ---------------------------------
    import pyvista as pv
    reader = pv.OpenFOAMReader(str(case / "case.foam"))
    centres, series = None, []
    for t in reader.time_values:
        if t <= 0:
            continue
        reader.set_active_time_value(t)
        m = reader.read()["internalMesh"]
        if centres is None:
            centres = m.cell_centers().points
        rows = post.rack_numbers(centres, np.asarray(m.cell_data["T"], dtype=float) - 273.15,
                                 np.asarray(m.cell_data["U"], dtype=float)[:, 0], L, P)
        series.append((t, [r["inlet_mean"] for r in rows], [r["inlet_hot"] for r in rows]))
    t = np.array([s[0] for s in series])
    mean = np.array([s[1] for s in series])
    hot = np.array([s[2] for s in series])
    win = t >= args.average_from
    if win.sum() < 5:
        sys.exit("averaging window too short: increase --seconds or lower --average-from")

    names = [r["rack"] for r in steady["racks"]]
    st_mean = np.array([r["inlet_mean"] for r in steady["racks"]])
    st_hot = np.array([r["inlet_hot"] for r in steady["racks"]])
    tr_mean, tr_hot = mean[win].mean(axis=0), hot[win].mean(axis=0)
    swing = hot[win].max(axis=0) - hot[win].min(axis=0)
    # sampling error of both averages. Steady: from result.json. Transient: the flow has a memory, so the
    # snapshots in the window are not independent. The memory is measured from the series (pooled over racks)
    # and the error is the larger of (a) the model used for the steady runs with that memory and (b) the
    # scatter of the means of four batches. With a window of only a few memories both are rough.
    a = hot[win]
    n, dt = len(a), float(np.median(np.diff(t[win])))
    d = a - a.mean(axis=0)
    den = float((d ** 2).sum())
    memory, k = 0.5, 1
    while k < n // 2:
        rho = float((d[k:] * d[:-k]).sum() / den) * n / (n - k)
        if rho <= 0.05:
            break
        memory += rho
        k += 1
    memory *= dt
    share = min(post._mean_variance_share(n, dt, memory), 0.9)
    se_model = np.sqrt((d ** 2).sum(axis=0) / n * share / (1 - share))
    batches = np.array([b.mean(axis=0) for b in np.array_split(a, 4)])
    tr_se = np.maximum(se_model, batches.std(axis=0, ddof=1) / 2.0)
    st_se = np.array([r.get("inlet_hot_se", 0.0) for r in steady["racks"]])
    noise = 2 * np.sqrt(tr_se ** 2 + st_se ** 2)
    with open(HERE / f"transient_{args.run}_series.csv", "w", newline="") as f:      # the series itself, so that the
        wr = csv.writer(f)                                                          # raw output need not be kept
        wr.writerow(["time_s"] + [f"hot_band_{r['rack']}_c" for r in steady["racks"]])
        for ti, row in zip(t, hot):
            wr.writerow([f"{ti:g}"] + [f"{x:.3f}" for x in row])
    out = HERE / f"transient_{args.run}.csv"
    with open(out, "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["rack", "steady_inlet_mean_c", "transient_inlet_mean_c", "steady_inlet_hot_band_c",
                     "transient_inlet_hot_band_c", "transient_hot_band_swing_k", "steady_hot_band_se_k",
                     "transient_hot_band_se_k"])
        for i, n in enumerate(names):
            wr.writerow([n, f"{st_mean[i]:.2f}", f"{tr_mean[i]:.2f}", f"{st_hot[i]:.2f}", f"{tr_hot[i]:.2f}",
                         f"{swing[i]:.2f}", f"{st_se[i]:.3f}", f"{tr_se[i]:.3f}"])
    d_mean, d_hot = tr_mean - st_mean, tr_hot - st_hot
    print(f"  transient window {args.average_from:g}-{t.max():g} s ({win.sum()} snapshots)")
    print(f"  inlet mean:     rms difference {np.sqrt(np.mean(d_mean ** 2)):.2f} K, largest {np.abs(d_mean).max():.2f} K "
          f"(rack {names[int(np.abs(d_mean).argmax())]})")
    print(f"  hottest band:   rms difference {np.sqrt(np.mean(d_hot ** 2)):.2f} K, largest {np.abs(d_hot).max():.2f} K "
          f"(rack {names[int(np.abs(d_hot).argmax())]})")
    print(f"  largest swing of a hottest-band value inside the window: {swing.max():.2f} K (rack {names[int(swing.argmax())]})")
    print(f"  memory of the transient flow: about {memory:.0f} s, so the {t.max() - args.average_from:g} s window is worth about "
          f"{1 / share:.1f} independent samples")
    beyond = [names[i] for i in range(len(names)) if abs(d_hot[i]) > noise[i]]
    print(f"  sampling error (two standard errors of the difference): median {np.median(noise):.2f} K, largest {noise.max():.2f} K; "
          f"{len(beyond)} of {len(names)} racks differ by more than that" + (f" ({', '.join(beyond)})" if beyond else ""))

    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(11, 5.2), dpi=200)
    ax.set_facecolor(post.BG)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.yaxis.grid(True, color=post.GRID, lw=0.6); ax.set_axisbelow(True)
    top = np.argsort(-st_hot)[:5]
    colors = ["#f28e2b", "#8ab4f8", "#76b7b2", "#e15759", "#b07aa1"]
    for c, i in zip(colors, top):
        ax.plot(t, hot[:, i], color=c, lw=1.6, label=f"rack {names[i]}")
        ax.axhline(st_hot[i], color=c, lw=0.9, ls=(0, (4, 3)))
    ax.axvspan(args.average_from, t.max(), color="#ffffff", alpha=0.04, lw=0)
    ax.text(args.average_from + 1, ax.get_ylim()[1], " averaging window", va="top", fontsize=8.5, color=post.MUTED)
    ax.set_xlabel("time after switching to the transient solver (s)")
    ax.set_ylabel("hottest-band inlet temperature (°C)")
    ax.set_title("Five hottest racks: time-accurate run of the same model (lines) against the steady result (dashed)",
                 loc="left", fontsize=11.5, color=post.INK)
    ax.legend(frameon=False, fontsize=9, ncol=5, loc="lower right", labelcolor=post.INK)
    fig.savefig(HERE / f"transient_{args.run}.png", bbox_inches="tight", pad_inches=0.25)
    print(f"  -> {out}\n  -> {HERE / f'transient_{args.run}.png'}")


if __name__ == "__main__":
    main()
