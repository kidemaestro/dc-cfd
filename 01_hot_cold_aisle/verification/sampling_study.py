#!/usr/bin/env python3
"""How large is the sampling error of a steady run, and is a difference between two runs real?

The steady solver (buoyantSimpleFoam) starts from still air, drifts for thousands of iterations and
then, in an open room, does not settle to one state: its fields keep wandering, and every reported
number is the mean of saved snapshots. This script measures both on long runs and answers five questions:

  1. How long must a run be?  The mean a run stopped after 1,500 ... 6,000 iterations would have reported
     is compared with the mean of the long run from iteration 6,100 on.  (--early names a standard run of
     the same case, whose snapshots cover the first iterations)
  2. How long is the solver's memory after the start-up, and does the wandering repeat?  (correlation
     time of the rack inlet temperatures, and the period of the oscillation if there is one)
  3. Is the error that post.py attaches to a standard run honest?  The long run is cut into windows the
     size of a standard averaging window; the scatter of the window means is the true sampling error and
     is compared with what post.py would have reported for each window.
  4. Do two long runs differ by more than their sampling errors?  (--pair A B)  Each run's error comes from
     the means of batches two correlation times long. A slow run has only a few batches, so the interval uses
     Student's t with the degrees of freedom that leaves, and even so it is only a rough guide. The comparison
     rests on the columns that need no error model: whether the two runs' snapshots overlap at any time, the gap
     between their ranges, and the difference in each half and each third of the record.
  5. How often is post.py's start-up test right?  The long run is cut off at every possible earlier point, the
     test is applied to what a standard run would have saved by then, and the verdict is compared with how far
     that run's result lies from the mean of everything that came later.

    python3 verification/sampling_study.py baseline_long href0_long --early baseline --pair baseline_long href0_long

A long run:  python3 run.py --name baseline_long --set solver.iterations=10000 \
                 --set solver.snapshot_every=100 --set solver.snapshots=61

Output: verification/sampling_<run>.json, .csv and .png; verification/pair_<A>_vs_<B>.csv and .json
"""
import argparse
import inspect
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))

import post  # noqa: E402

KEYS = (("inlet_hot", "hottest 0.4 m band"), ("inlet_mean", "inlet average"))
args_window = 2400.0                       # iterations a standard run averages (the last 40 % of 6000)


def load(run, start=0):
    """Snapshot history of a run from iteration `start` on (all saved snapshots, not only the averaged ones)."""
    d = ROOT / "runs" / run
    raw = json.load(open(d / "result_raw.json"))
    res = json.load(open(d / "result.json"))
    hist = [h for h in raw["history"] if h["iteration"] >= start]
    step = float(np.median(np.diff([h["iteration"] for h in hist])))
    names = [r["rack"] for r in res["racks"]]
    return dict(run=run, step=step, names=names, iters=np.array([h["iteration"] for h in hist]),
                **{k: np.array([h[k] for h in hist]) for k, _ in KEYS})


def acf(a, kmax):
    """Autocorrelation of the columns of a, pooled over columns (each weighted by its variance)."""
    n = len(a)
    d = a - a.mean(axis=0)
    den = float((d ** 2).sum())
    return np.array([1.0] + [float((d[k:] * d[:-k]).sum() / den) * n / (n - k) for k in range(1, kmax + 1)])


def memory(a, step):
    """Integrated correlation time (iterations) of the columns of a, pooled, whatever the record length."""
    rho = acf(a, max(2, len(a) // 3))
    t, k = 0.5, 1
    while k < len(rho) and rho[k] > 0.05:
        t += rho[k]
        k += 1
    return t * step


def oscillation(a, step, kmax):
    """Does the wandering repeat? A straight line is removed from each column first (a slow drift would hide a
    faster oscillation), then the pooled autocorrelation is searched for its first local maximum after it has
    gone negative. Returns the period (iterations; the peak is placed between snapshots with a parabola through
    three lags, so it is good to about half a snapshot step), the correlation at that lag and the racks (column
    indices) whose own autocorrelation is at least 0.5 there and has a local maximum there; None when there is
    no such peak above 0.3."""
    x = np.arange(len(a), dtype=float)
    x -= x.mean()
    d = a - a.mean(axis=0)
    d = d - x[:, None] * ((x[:, None] * d).sum(axis=0) / (x ** 2).sum())
    rho = acf(d, kmax)
    neg = np.where(rho < 0)[0]
    if not len(neg):
        return None
    for k in range(int(neg[0]) + 1, len(rho) - 1):
        if rho[k] >= 0.3 and rho[k] >= rho[k - 1] and rho[k] >= rho[k + 1]:
            def own(j, i):
                return float((d[j:, i] * d[:-j, i]).sum() / max(float((d[:, i] ** 2).sum()), 1e-30)) * len(d) / (len(d) - j)
            racks = [i for i in range(d.shape[1]) if own(k, i) >= 0.5 and own(k, i) >= own(k - 1, i) and own(k, i) >= own(k + 1, i)]
            curve = rho[k - 1] - 2 * rho[k] + rho[k + 1]
            shift = 0.5 * (rho[k - 1] - rho[k + 1]) / curve if curve < 0 else 0.0
            return dict(period=float(round((k + shift) * step, -1)), correlation=round(float(rho[k]), 2), racks=racks)
    return None


def batch_se(a, m):
    """Standard error of the mean of each column from the means of batches of about m samples. The whole record
    is used: it is cut into len(a) // m batches of nearly equal length. With three or four batches the result
    is rough, and it changes with where the cuts fall."""
    nb = max(2, len(a) // m)
    bm = np.array([b.mean(axis=0) for b in np.array_split(a, nb)])
    return bm.std(axis=0, ddof=1) / np.sqrt(nb), nb


def window_test(a, step, n_win, tau):
    """Cut the record into windows of n_win snapshots. Return the rms scatter of the window means (the true
    error of such a window; with nw windows the scatter about their own mean is low by sqrt((nw-1)/nw), which is
    corrected, and with two or three windows the figure is itself rough), the rms error post.py's model
    predicts for such a window, and the share of window means within two predicted errors of the long mean."""
    nw = len(a) // n_win
    w = a[len(a) - nw * n_win:].reshape(nw, n_win, -1)
    means = w.mean(axis=1)
    dev = means - a.mean(axis=0)
    unbias = np.sqrt(nw / (nw - 1)) if nw > 1 else 1.0
    f = min(post._mean_variance_share(n_win, step, tau), 0.9)
    pred = np.sqrt(((w - means[:, None, :]) ** 2).sum(axis=1) / n_win * f / (1 - f))
    naive = w.std(axis=1, ddof=1) / np.sqrt(n_win)
    return dict(windows=int(nw), snapshots_per_window=int(n_win), window_iterations=float(n_win * step),
                true_rms=float(np.sqrt(((means - means.mean(axis=0)) ** 2).mean()) * unbias), predicted_rms=float(np.sqrt((pred ** 2).mean())),
                naive_rms=float(np.sqrt((naive ** 2).mean())),
                within_2se=float(np.mean(np.abs(dev) <= 2 * pred)), within_2se_naive=float(np.mean(np.abs(dev) <= 2 * naive)))


def settling(run, start, block=500):
    """The start-up, as far as the saved snapshots show it: means of blocks of `block` iterations (hottest band,
    per rack) as rms distance over racks from the mean after `start`, and the scatter of such block means
    after `start` for comparison."""
    d, ref = load(run), load(run, start)
    a, it, m = d["inlet_hot"], d["iters"], ref["inlet_hot"].mean(axis=0)
    edges = np.arange(it[0] - 1, it[-1] + 1, block)
    blocks = [(lo + block, float(np.sqrt(((a[(it > lo) & (it <= lo + block)].mean(axis=0) - m) ** 2).mean())))
              for lo in edges if ((it > lo) & (it <= lo + block)).sum() >= 2]
    late = [x for e, x in blocks if e > start]
    level = float(np.sqrt(np.mean(np.square(late)))) if late else 0.0
    return dict(block_iterations=block, blocks=[[int(e), round(x, 3)] for e, x in blocks], late_level=round(level, 3))


def run_length_test(run, early=None, lengths=(1500, 2000, 3000, 4000, 5000, 6000), ref_from=6100, share=0.4):
    """What a shorter run would have reported. For each run length N, the mean of the snapshots in the last
    `share` of the first N iterations is compared with the mean of all snapshots from `ref_from` on (hottest
    band, per rack). `early` names a run of the same case whose snapshots cover the first iterations (the
    solver is deterministic, so two runs of one case follow the same path)."""
    H = {}
    for r in ([early] if early else []) + [run]:
        d = load(r)
        H.update({int(i): row for i, row in zip(d["iters"], d["inlet_hot"])})
    its = np.array(sorted(H))
    ref = np.mean([H[i] for i in its if i >= ref_from], axis=0)
    names = load(run)["names"]
    out = []
    for n in lengths:
        w = [i for i in its if n * (1 - share) < i <= n]
        if len(w) < 3 or w[-1] < n - 200:
            continue
        e = np.mean([H[i] for i in w], axis=0) - ref
        out.append(dict(iterations=int(n), averaged_from=int(w[0]), snapshots=len(w), rms=round(float(np.sqrt((e ** 2).mean())), 2),
                        max=round(float(np.abs(e).max()), 2), rack=names[int(np.abs(e).argmax())]))
    return out


def startup_test_trial(run, early=None, n_win=12, every=200, min_later=2000):
    """How often post.py's start-up test is right, tried on a long run. For every iteration N at which the run
    could have been stopped, take what a run with the standard settings would have saved by then (a snapshot
    every `every` iterations, the last `n_win` averaged), apply post.settling, and compare the mean of that
    window with the mean of all snapshots after N (at least `min_later` iterations of them). A good test passes
    the windows that are close to the later mean and flags the ones that are not.

    Read the counts with care. Stopping points 100 iterations apart share almost all of their 2,400-iteration
    window, so the passed ones amount to `independent_windows` separate windows, not to that many trials. The
    later mean is itself uncertain, and in a room that wanders slowly a window differs from it by the room's
    own wander whether the test passed or not. And the limit of the test was chosen with the baseline's long
    run in view, so the baseline's own trial is not an independent test of it."""
    limit = inspect.signature(post.settling).parameters["limit"].default
    H = {}
    for r in ([early] if early else []) + [run]:
        d = load(r)
        H.update({int(i): row for i, row in zip(d["iters"], d["inlet_hot"])})
    its, names, trials = sorted(H), load(run)["names"], []
    for stop in its:
        grid, g = [], stop
        while g in H:
            grid.append(g)
            g -= every
        grid.reverse()
        later = [i for i in its if i > stop]
        if len(grid) < n_win + 3 or not later or later[-1] - stop < min_later:
            continue
        st = post.settling(dict(history=[dict(iteration=g, inlet_hot=list(H[g])) for g in grid], averaged_iterations=grid[-n_win:]))
        if st is None:
            continue
        e = np.mean([H[g] for g in grid[-n_win:]], axis=0) - np.mean([H[i] for i in later], axis=0)
        trials.append(dict(stopped_at=int(stop), averaged_from=int(grid[-n_win]), passed=bool(st["settled"]),
                           last_block=st["blocks"][-1]["ratio"], rms=round(float(np.sqrt((e ** 2).mean())), 2),
                           max=round(float(np.abs(e).max()), 2), rack=names[int(np.abs(e).argmax())]))
    ok, bad = [x for x in trials if x["passed"]], [x for x in trials if not x["passed"]]
    worst = max(ok, key=lambda x: x["rms"]) if ok else None
    span = (ok[-1]["stopped_at"] - ok[0]["stopped_at"]) if ok else 0
    return dict(snapshots_averaged=n_win, snapshot_every=every, limit=limit, trials=trials, n=len(trials), passed=len(ok), flagged=len(bad),
                window_iterations=n_win * every, independent_windows=int(span // (n_win * every)) + 1 if ok else 0,
                passed_from=ok[0]["stopped_at"] if ok else None, passed_to=ok[-1]["stopped_at"] if ok else None,
                passed_rms_max=worst["rms"] if worst else None, passed_worst=worst,
                passed_rms_median=round(float(np.median([x["rms"] for x in ok])), 2) if ok else None,
                flagged_rms_min=min((x["rms"] for x in bad), default=None),
                flagged_rms_median=round(float(np.median([x["rms"] for x in bad])), 2) if bad else None)


def study(run, start, early=None):
    d = load(run, start)
    step, n = d["step"], len(d["iters"])
    out = dict(run=run, analysed_from=int(start), snapshots=n, snapshot_every=step, window_iterations=n * step,
               settling=settling(run, start), run_length=run_length_test(run, early),
               startup_test=startup_test_trial(run, early), keys={})
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.6), dpi=160, gridspec_kw=dict(wspace=0.26))
    fig.patch.set_facecolor("#0d1017")
    rows = []
    for (key, label), colour in zip(KEYS, ("#e76624", "#338ced")):
        a = d[key]
        kmax = min(n // 3, int(3000 / step))
        rho = acf(a, kmax)
        tau = post.correlation_time(a, step)          # None when the record is shorter than thirty correlation times
        t_use = tau or memory(a, step)
        m = max(1, min(n // 3, int(np.ceil(2 * t_use / step))))
        se, nb = batch_se(a, m)
        sd = a.std(axis=0, ddof=1)
        n_std = max(3, int(round(args_window / step)))              # snapshots covering a standard averaging window
        wt = window_test(a, step, n_std, t_use)
        out["keys"][key] = dict(correlation_time=round(t_use, 0), measured_by_post=tau is not None,
                                sd_rms=float(np.sqrt((sd ** 2).mean())), sd_max=float(sd.max()), sd_max_rack=d["names"][int(sd.argmax())],
                                se_long_rms=float(np.sqrt((se ** 2).mean())), se_long_max=float(se.max()), batches=int(nb),
                                independent_samples=float(n * step / (2 * t_use)), standard_window=wt,
                                oscillation=oscillation(a, step, kmax))
        osc = out["keys"][key]["oscillation"]
        if osc:
            osc["racks"] = [d["names"][i] for i in osc["racks"]]
        for i, name in enumerate(d["names"]):
            rows.append([key, name, round(float(a[:, i].mean()), 3), round(float(sd[i]), 3), round(float(se[i]), 3),
                         round(float(a[:, i].min()), 2), round(float(a[:, i].max()), 2)])
        lags = np.arange(len(rho)) * step
        axes[0].plot(lags, rho, color=colour, lw=2, label=f"{label}: correlation time {t_use:.0f} iterations")
        axes[0].plot(lags, np.exp(-lags / t_use), color=colour, lw=1, ls="--")
    ax = axes[0]
    ax.axhline(0, color="#3a4c66", lw=1)
    ax.set_xlabel("iterations between two snapshots"); ax.set_ylabel("correlation")
    ax.set_title("How long the solver remembers", loc="left")
    # the wandering itself: the four racks that move most
    a = d["inlet_hot"]
    worst = np.argsort(a.std(axis=0))[::-1][:4]
    for i, c in zip(worst, ("#e76624", "#f2c14e", "#57b894", "#338ced")):
        axes[1].plot(d["iters"], a[:, i], color=c, lw=1.6, label=f"rack {d['names'][i]}")
        axes[1].axhline(a[:, i].mean(), color=c, lw=0.8, ls="--")
    full = load(run)                                       # the start-up before the analysed part, in grey
    early = full["iters"] <= d["iters"][0]
    for i, c in zip(worst, ("#e76624", "#f2c14e", "#57b894", "#338ced")):
        axes[1].plot(full["iters"][early], full["inlet_hot"][early, i], color=c, lw=1.2, alpha=0.45)
    if early.any():
        axes[1].axvspan(full["iters"][0], d["iters"][0], color="#ffffff", alpha=0.05, lw=0)
    axes[1].set_xlabel("iteration (shaded: start-up, left out)"); axes[1].set_ylabel("hottest-band inlet temperature, °C")
    axes[1].set_title("The four racks that wander most", loc="left")
    # error of a window mean against the window length
    lens, true, pred = [], [], []
    t_hot = out["keys"]["inlet_hot"]["correlation_time"]
    for nwin in sorted({max(3, int(round(x / step))) for x in (300, 600, 1200, 2400)}):
        if n // nwin >= 2:
            wt = window_test(a, step, nwin, t_hot)
            lens.append(nwin * step); true.append(wt["true_rms"]); pred.append(wt["predicted_rms"])
    axes[2].plot(lens, true, color="#e8edf3", marker="o", lw=2, label="scatter of window means (measured)")
    axes[2].plot(lens, pred, color="#e76624", marker="s", lw=2, ls="--", label="error reported by post.py for such a window")
    axes[2].set_xlabel("length of the averaging window, iterations"); axes[2].set_ylabel("rms over 16 racks, K")
    axes[2].set_ylim(0, None)
    axes[2].set_title("Error of a hottest-band value against window length", loc="left")
    for ax in axes:
        ax.set_facecolor("#0d1017")
        for s in ax.spines.values():
            s.set_color("#3a4c66")
        ax.tick_params(colors="#93a3b8"); ax.xaxis.label.set_color("#93a3b8"); ax.yaxis.label.set_color("#93a3b8")
        ax.title.set_color("#e8edf3"); ax.title.set_fontsize(12); ax.title.set_fontweight("bold")
        ax.grid(color="#24344a", lw=0.6)
        leg = ax.legend(frameon=False, fontsize=8.5)
        for t in leg.get_texts():
            t.set_color("#e8edf3")
    fig.savefig(HERE / f"sampling_{run}.png", bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)
    json.dump(out, open(HERE / f"sampling_{run}.json", "w"), indent=1)
    with open(HERE / f"sampling_{run}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["quantity", "rack", "mean_C", "sd_of_snapshots_K", "standard_error_of_mean_K", "min_C", "max_C"])
        w.writerows(rows)
    st = out["settling"]
    print(f"{run}: start-up: means of {st['block_iterations']}-iteration blocks differ from the settled mean by "
          + ", ".join(f"{x:.2f}" for _, x in st["blocks"][:8]) + f" ... K rms (level after iteration {start}: {st['late_level']:.2f} K)")
    for x in out["run_length"]:
        print(f"   a run of {x['iterations']} iterations (averaged from {x['averaged_from']}) would be off by {x['rms']:.2f} K rms, "
              f"{x['max']:.2f} K at rack {x['rack']}")
    print(f"{run}: analysed from iteration {start}: {n} snapshots every {step:.0f} iterations ({n * step:.0f} iterations)")
    su = out["startup_test"]
    if su["trials"]:
        w = su["passed_worst"]
        print(f"   start-up test tried at {len(su['trials'])} stopping points ({su['trials'][0]['stopped_at']} to {su['trials'][-1]['stopped_at']}): "
              f"passed {su['passed']}, flagged {su['flagged']} (the windows overlap: the passed ones cover about "
              f"{su['independent_windows']} separate window{'s' if su['independent_windows'] != 1 else ''}). "
              + (f"Windows it passed lie {su['passed_rms_median']:.2f} K rms (median) from the mean of the later snapshots, "
                 f"at worst {w['rms']:.2f} K rms and {w['max']:.2f} K at rack {w['rack']} (stopped at {w['stopped_at']}). " if w else "")
              + (f"Windows it flagged: {su['flagged_rms_median']:.2f} K rms (median), at least {su['flagged_rms_min']:.2f}." if su["flagged"] else ""))
    for key, label in KEYS:
        k = out["keys"][key]; wt = k["standard_window"]
        print(f"  {label}: correlation time {k['correlation_time']:.0f} iterations; the window is worth about {k['independent_samples']:.0f} independent samples")
        print(f"     snapshot scatter (1 sd): rms {k['sd_rms']:.2f} K, largest {k['sd_max']:.2f} K (rack {k['sd_max_rack']})")
        if k["oscillation"]:
            print(f"     the wandering repeats about every {k['oscillation']['period']:.0f} iterations "
                  f"(correlation {k['oscillation']['correlation']:.2f} at that lag; clearest at racks {', '.join(k['oscillation']['racks']) or 'none singly'})")
        print(f"     standard error of the long mean: rms {k['se_long_rms']:.2f} K, largest {k['se_long_max']:.2f} K")
        print(f"     a {wt['window_iterations']:.0f}-iteration window: true error {wt['true_rms']:.2f} K rms over {wt['windows']} windows; "
              f"the error model with this long run's memory predicts {wt['predicted_rms']:.2f} K; {100 * wt['within_2se']:.0f} % of window values within two such errors "
              f"(scatter of the window alone: {wt['naive_rms']:.2f} K, {100 * wt['within_2se_naive']:.0f} %)")
    return out


def pair(a_name, b_name, start):
    """Rack-by-rack difference between two long runs (B minus A) over the snapshots from `start` on.

    What can be relied on is model-free: whether the two runs' snapshots ever overlap at a rack, and whether the
    difference keeps its sign and size in each third of the record. The interval is a Student-t interval on
    batch means. With three or four batches of a record that still drifts it is rough: tried on artificial
    records with no real difference, it reports 13 % of racks as outside when both records have a memory of 160
    iterations and 19 to 31 % when the second record's memory is 775 to 3,000. The slower real run was cut into
    three batches, and its estimated memory (775) is a lower bound: on 61 snapshots the estimate levels off near
    700 to 800 for any true memory from 3,000 iterations up. With three batches and such memories the test gives
    25 to 57 % (5 % would be right; see false_alarm_test.py). The count changes with where the batches are cut.
    It is kept as a guide, not as a test."""
    from scipy import stats
    A, B = load(a_name, start), load(b_name, start)
    rows, summary = [], {}
    for key, label in KEYS:
        res = []
        for d in (A, B):
            a = d[key]
            t = memory(a, d["step"])
            se, nb = batch_se(a, max(1, min(len(a) // 3, int(np.ceil(2 * t / d["step"])))))
            res.append(dict(mean=a.mean(axis=0), se=se, batches=nb, lo=a.min(axis=0), hi=a.max(axis=0), memory=t,
                            first=a[: len(a) // 2].mean(axis=0), second=a[len(a) // 2:].mean(axis=0),
                            thirds=np.array([x.mean(axis=0) for x in np.array_split(a, 3)])))
        a, b = res
        diff = b["mean"] - a["mean"]
        se = np.sqrt(a["se"] ** 2 + b["se"] ** 2)
        # Welch-Satterthwaite degrees of freedom: a run with three batches has two, and its error is itself rough
        dof = se ** 4 / np.maximum(a["se"] ** 4 / (a["batches"] - 1) + b["se"] ** 4 / (b["batches"] - 1), 1e-30)
        half = stats.t.ppf(0.975, np.maximum(dof, 1.0)) * se              # 95 % interval half-width
        apart = (b["lo"] > a["hi"]) | (b["hi"] < a["lo"])                  # the two runs never overlap, at any snapshot
        gap = np.where(apart, np.maximum(b["lo"] - a["hi"], a["lo"] - b["hi"]), 0.0)   # how far the two ranges miss each other
        d1, d2 = b["first"] - a["first"], b["second"] - a["second"]
        d3 = b["thirds"] - a["thirds"]                                     # difference in each third of the record
        steady = (np.sign(d3) == np.sign(d3[0])).all(axis=0) & (np.abs(d3).min(axis=0) >= 0.5 * np.abs(d3).max(axis=0))
        for i, name in enumerate(A["names"]):
            rows.append([key, name, round(float(a["mean"][i]), 2), round(float(b["mean"][i]), 2), round(float(diff[i]), 2),
                         round(float(se[i]), 2), round(float(dof[i]), 1), round(float(half[i]), 2), int(abs(diff[i]) > half[i]),
                         int(apart[i]), round(float(gap[i]), 2), round(float(d1[i]), 2), round(float(d2[i]), 2),
                         *(round(float(x), 2) for x in d3[:, i]), int(steady[i])])
        i = int(np.abs(diff).argmax())
        clear = np.abs(diff) > half
        summary[key] = dict(
            rms=float(np.sqrt((diff ** 2).mean())), expected_rms=float(np.sqrt((se ** 2).mean())),
            max=float(diff[i]), max_rack=A["names"][i], max_se=float(se[i]), max_half_width_95=float(half[i]),
            max_first_half=float(d1[i]), max_second_half=float(d2[i]),
            rms_first_half=float(np.sqrt((d1 ** 2).mean())), rms_second_half=float(np.sqrt((d2 ** 2).mean())),
            batches=[int(a["batches"]), int(b["batches"])], memory_iterations=[round(float(a["memory"])), round(float(b["memory"]))],
            degrees_of_freedom=[round(float(dof.min()), 1), round(float(dof.max()), 1)],
            outside_95=int(clear.sum()), outside_95_racks=[n for n, c in zip(A["names"], clear) if c],
            never_overlap=int(apart.sum()), never_overlap_racks=[n for n, c in zip(A["names"], apart) if c],
            never_overlap_min=float(np.abs(diff[apart]).min()) if apart.any() else None,     # mean differences at those racks
            never_overlap_max=float(np.abs(diff[apart]).max()) if apart.any() else None,
            never_overlap_gap_min=float(gap[apart].min()) if apart.any() else None,          # how far the ranges miss each other
            never_overlap_gap_max=float(gap[apart].max()) if apart.any() else None,
            steady_thirds=int(steady.sum()), steady_thirds_racks=[n for n, c in zip(A["names"], steady) if c],
            steady_and_apart_racks=[n for n, c in zip(A["names"], steady & apart) if c],
            max_thirds=[float(x) for x in d3[:, i]], direction=f"{b_name} minus {a_name}",
            interval="Student-t on batch means; rough with so few batches, real coverage below 95 %",
            mean_shift=float(diff.mean()), racks=len(diff))
        s = summary[key]
        print(f"{b_name} minus {a_name}, {label}: rms {s['rms']:.2f} K (first half of the record {s['rms_first_half']:.2f}, second half "
              f"{s['rms_second_half']:.2f}); errors from {s['batches'][0]} and {s['batches'][1]} batches, {s['degrees_of_freedom'][0]:.0f} to "
              f"{s['degrees_of_freedom'][1]:.0f} degrees of freedom")
        print(f"   the two runs never overlap at {s['never_overlap']} of {s['racks']} racks ({', '.join(s['never_overlap_racks'])}); "
              f"the difference keeps its sign and at least half its size in each third of the record at {s['steady_thirds']} "
              f"({', '.join(s['steady_thirds_racks'])})")
        print(f"   outside the rough interval from batch means (nominally 95 %, really less): {s['outside_95']} "
              f"({', '.join(s['outside_95_racks'])})")
        print(f"   largest {s['max']:+.2f} K at rack {s['max_rack']}, rough interval ±{s['max_half_width_95']:.2f} K; "
              f"by thirds of the record {', '.join(f'{x:+.2f}' for x in s['max_thirds'])}")
    with open(HERE / f"pair_{a_name}_vs_{b_name}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["quantity", "rack", a_name + "_C", b_name + "_C", f"difference_K ({b_name} minus {a_name})",
                    "standard_error_of_difference_K (from batch means, rough)", "degrees_of_freedom",
                    "half_width_of_rough_interval_K (nominally 95 %, really less)", "outside_that_interval",
                    "snapshots_never_overlap", "gap_between_the_two_ranges_K", "difference_first_half_K", "difference_second_half_K",
                    "difference_first_third_K", "difference_middle_third_K", "difference_last_third_K",
                    "same_sign_and_at_least_half_the_size_in_each_third"])
        w.writerows(rows)
    json.dump(summary, open(HERE / f"pair_{a_name}_vs_{b_name}.json", "w"), indent=1)
    return summary


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("runs", nargs="*", help="long runs to analyse")
    ap.add_argument("--pair", nargs=2, action="append", metavar=("A", "B"), help="compare two runs, rack by rack")
    ap.add_argument("--early", help="a run of the same case whose saved snapshots cover the first iterations")
    ap.add_argument("--from", dest="start", type=int, default=4000, help="analyse snapshots from this iteration on (after the start-up)")
    args = ap.parse_args()
    for r in args.runs:
        study(r, args.start, args.early if r == args.runs[0] else None)
    for a, b in args.pair or []:
        pair(a, b, args.start)
