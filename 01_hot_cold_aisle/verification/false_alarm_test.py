#!/usr/bin/env python3
"""How often does the rough interval of sampling_study.pair() call a rack different when nothing differs?

Artificial records with no real difference: two independent random processes with an exponential memory, 61
snapshots 100 iterations apart, 16 racks each, like the two 10,000-iteration runs compared in pair(). The first
has the corrected baseline's memory (160 iterations); the memory of the second is varied. Each pair of records is
passed through the same batch means and Student-t interval as pair(), and the share of racks that fall outside
the nominal 95 % interval is counted. A correct interval would give 5 %. The memories are true memories; the
estimate pair() makes from 61 snapshots runs low for long memories, which the second block shows.

    python3 verification/false_alarm_test.py            # a few seconds on one core
"""
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import sampling_study as ss  # noqa: E402

rng = np.random.default_rng(7)


def ar1(n, step, tau, cols):
    r = np.exp(-step / tau)
    x = np.empty((n, cols))
    x[0] = rng.standard_normal(cols)
    for i in range(1, n):
        x[i] = r * x[i - 1] + np.sqrt(1 - r * r) * rng.standard_normal(cols)
    return x


def trial(tau_a, tau_b, n=61, step=100, cols=16, three=False):
    """three=True cuts the second record into three batches, as pair() cut the slower of the two real runs."""
    res = []
    for k, tau in enumerate((tau_a, tau_b)):
        a = ar1(n, step, tau, cols)
        t = ss.memory(a, step)                                  # the memory as pair() would estimate it
        m = len(a) // 3 if three and k == 1 else max(1, min(len(a) // 3, int(np.ceil(2 * t / step))))
        se, nb = ss.batch_se(a, m)
        res.append((a.mean(axis=0), se, nb))
    (ma, sa, na), (mb, sb, nbb) = res
    se = np.sqrt(sa ** 2 + sb ** 2)
    dof = se ** 4 / np.maximum(sa ** 4 / (na - 1) + sb ** 4 / (nbb - 1), 1e-30)   # Welch-Satterthwaite
    half = stats.t.ppf(0.975, np.maximum(dof, 1.0)) * se
    return float((np.abs(mb - ma) > half).mean()), nbb


if __name__ == "__main__":
    print("Records with no real difference; first record's memory 160 iterations, 400 trials per line.")
    for tau_b in (160, 775, 1500, 3000):
        r = [trial(160, tau_b) for _ in range(400)]
        print(f"  memory of the second record {tau_b:5d} iterations: {100 * np.mean([x[0] for x in r]):5.1f} % of racks "
              f"outside the interval (5 % would be right); batches of the second record: median {int(np.median([x[1] for x in r]))}")
    print("The memory as pair() estimates it from 61 snapshots: on a record this short the estimate runs low and")
    print("levels off, so the slower real run's estimate (775 iterations) fits true memories of several thousand:")
    for tau in (160, 775, 1500, 3000, 5000, 10000, 20000):
        est = [ss.memory(ar1(61, 100, tau, 16), 100) for _ in range(200)]
        print(f"  true memory {tau:5d} iterations: estimated {np.median(est):4.0f} (middle half {np.percentile(est, 25):.0f} "
              f"to {np.percentile(est, 75):.0f})")
    print("The interval with the second record cut into three batches (the real comparison had three for the slower run):")
    for tau_b in (160, 775, 1500, 3000, 5000, 10000, 20000):
        r = [trial(160, tau_b, three=True) for _ in range(400)]
        print(f"  memory of the second record {tau_b:5d} iterations: {100 * np.mean([x[0] for x in r]):5.1f} % of racks "
              f"outside the interval")
