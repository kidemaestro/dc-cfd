# Post-hoc diagnostic, written after the outside review of step 4 (December 2026). Nothing it prints is a score.
# It is not part of the frozen protocol: it is not in the PREREG.md hash table and changes no frozen file.
# Run from 04_aau_validation/: python3 -I posthoc/review_checks.py [run names] (standard library, read-only).
"""Post-hoc review checks for step 4. Nothing printed here is a score.

Added after the outside review (December 2026). The registered score stays the one in each run's
result.json. This script only reads finished runs and the data files; it writes nothing. It prints:

  1. per-rack inlet errors and the rack score (MAE, bias, RMSE), recomputed from comparison.csv,
     with each run's total fan-coil airflow;
  2. the centred comparison (each model's mean offset removed) for this model and the paper's,
     with and without rack 5's top front sensor, and two simple references: every rack at the
     observed five-rack mean, and every rack at the closure's mixed return temperature;
  3. the 42 PT100 sensors, the 28 rack rears, the 9 fronts and the pole behind the racks;
  4. the anemometer group means, the point-by-point correlation and the count of low readings;
  5. rack 5's four front sensors bottom-up and its top pair (top sensor minus the one below),
     measured and model, and the
     measured pair in every load period with rack 5's power (channel 3);
  6. the convergence flags (start-up test, correlation time measured or only bounded);
  7. the fan-coil slots and the return temperatures against both measured averages;
  8. the paper's Fig. 7c and 7d profiles against the dataset and against this model, if
     posthoc/paper_fig7cd_digitised.json is present (values read off the paper before the freeze;
     the file itself was added after it and is not in the PREREG.md hash table).

Usage (standard library only, runs in seconds):

    python3 -I posthoc/review_checks.py               # every finished run
    python3 -I posthoc/review_checks.py aau_idle      # named runs only
    python3 -I review_checks.py --base=/path/to/04_aau_validation   # from elsewhere

A run counts as finished when its folder holds both result.json and comparison.csv and both parse.
A run that is still being written is skipped with a note. Runs are read from runs/ and, if a run is
not there, from results/. The two pre-freeze test runs in history/tests_v2/ are read as references
for the rack-bias and air-speed changes, if present.
"""
import csv
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent      # 04_aau_validation/
CP = 1005.0                                        # J/kg K, as in A15
RACKS = ("R2", "R3", "R4", "R5", "R6")
REFS = ("t_v2_idle", "t_v2b_idle")
PERIODS = ("idle", "p25", "p50", "p75", "p100")
# The paper plots the two poles in channel/port order; copy of ALT_Z in aau_post.py (heights that differ)
PAPER_Z = {"velocity 8": 0.45, "velocity 9": 0.58, "velocity 10": 0.81, "velocity 11": 1.12, "velocity 16": 1.56,
           "Temperature mod 4 ch 4": 1.84, "Temperature mod 4 ch 5": 2.30}


# ---------------------------------------------------------------- reading
def read_run(folder):
    res = json.loads((folder / "result.json").read_text())
    rows = []
    with open(folder / "comparison.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            for k in ("x", "y", "z", "measured", "model", "model_speed_with_k"):
                r[k] = float(r[k]) if r.get(k) not in (None, "") else None
            rows.append(r)
    return res, rows


def find_runs(names):
    found = {}
    for root in ("runs", "results"):
        base = HERE / root
        if not base.is_dir():
            continue
        for d in sorted(base.iterdir()):
            if d.name in found or (names and d.name not in names):
                continue
            if (d / "result.json").is_file() and (d / "comparison.csv").is_file():
                found[d.name] = d
    order = sorted(found, key=lambda n: (n != "aau_idle", n))
    return [(n, found[n]) for n in order]


def find_refs():
    out = []
    for n in REFS:
        d = HERE / "history" / "tests_v2" / n
        if (d / "result.json").is_file() and (d / "comparison.csv").is_file():
            out.append((n, d))
    return out


def measured_file(period):
    p = HERE / "data" / f"measured_{period}.json"
    return json.loads(p.read_text()) if p.is_file() else None


# ---------------------------------------------------------------- arithmetic
def stats(err):
    n = len(err)
    b = sum(err) / n
    rmse = math.sqrt(sum(e * e for e in err) / n)
    c = [e - b for e in err]
    return dict(n=n, mae=sum(abs(e) for e in err) / n, bias=b, rmse=rmse,
                max=max(abs(e) for e in err), low=sum(e < 0 for e in err),
                cmae=sum(abs(e) for e in c) / n, crmse=math.sqrt(sum(e * e for e in c) / n),
                share=(b * b / (rmse * rmse)) if rmse > 0 else float("nan"))


def pearson(a, b):
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    sa = math.sqrt(sum((x - ma) ** 2 for x in a))
    sb = math.sqrt(sum((y - mb) ** 2 for y in b))
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / (sa * sb) if sa and sb else float("nan")


def fmt(s, keys=("mae", "bias", "rmse")):
    return "  ".join(f"{k} {s[k]:+.3f}" if k == "bias" else f"{k} {s[k]:.3f}" for k in keys)


def val(rows, q):
    return [r for r in rows if r["kind"] == "validation" and r["quantity"] == q]


def rack_means(rows, drop_r5_top=False):
    by = {}
    for r in val(rows, "T"):
        if r["role"] == "rack_front_inlet":
            by.setdefault(r["name"].split()[0].replace("Rack", "R"), []).append(r)
    if drop_r5_top and "R5" in by:
        by["R5"] = sorted(by["R5"], key=lambda r: r["z"])[:-1]
    meas = {k: sum(r["measured"] for r in v) / len(v) for k, v in by.items()}
    mod = {k: sum(r["model"] for r in v) / len(v) for k, v in by.items()}
    return meas, mod


def mixed_return(meas_json, kind, mflow=None):
    """Mass-weighted return of the two units; kind 'speed_weighted' or 'time_mean'."""
    fc = meas_json["fan_coils"]
    m = mflow or meas_json["fan_coil_airflow_estimate"]["speed_weighted"]["per_unit_kg_s"]
    key = "return_T_speed_weighted" if kind == "speed_weighted" else "return_T_time_mean"
    return sum(m[u] * fc[u][key] for u in m) / sum(m.values())


# ---------------------------------------------------------------- sections
def section_racks(name, res, rows, refs=()):
    meas, mod = rack_means(rows)
    q = sum(f.get("q") or 0.0 for f in res.get("fan_coils", []))
    print(f"\n[{name}]  period {res['period']}, cell {res['inputs'].get('cell_size')} m, "
          f"{res['inputs'].get('iterations')} iterations, fan-coil air {q:.3f} m3/s")
    for k in sorted(meas):
        tag = " (empty, not in the score)" if k == "R1" else ""
        print(f"  {k}: measured {meas[k]:.3f}  model {mod[k]:.3f}  error {mod[k] - meas[k]:+.3f} K{tag}")
    s = stats([mod[k] - meas[k] for k in RACKS])
    reg = res["scores"]["rack_inlet_means_R2_R6"]
    print(f"  racks 2-6: {fmt(s)}  max {s['max']:.3f}  low {s['low']} of 5")
    print(f"  registered in result.json: mae {reg['mae']}  bias {reg['bias']}  rmse {reg['rmse']}")
    shifts = []
    for rn, rrows in refs:
        rm, rc = rack_means(rrows)
        shifts.append(f"{s['bias'] - sum(rc[k] - rm[k] for k in RACKS) / 5:+.3f} vs {rn}")
    if shifts:
        print("  rack-bias shift: " + ", ".join(shifts))


def section_centred(name, res, rows, paper, mj, primary):
    meas, mod = rack_means(rows)
    meas3, mod3 = rack_means(rows, drop_r5_top=True)
    e = [mod[k] - meas[k] for k in RACKS]
    e3 = [mod3[k] - meas3[k] for k in RACKS]
    s, s3 = stats(e), stats(e3)
    keys = ("mae", "bias", "rmse", "cmae", "crmse")
    print(f"\n[{name}] this model, all 4 rack-5 sensors: {fmt(s, keys)}  offset share {100 * s['share']:.1f} %  "
          f"r {pearson([mod[k] for k in RACKS], [meas[k] for k in RACKS]):+.3f}")
    print(f"[{name}] this model, without rack 5's top:  {fmt(s3, keys)}  "
          f"r {pearson([mod3[k] for k in RACKS], [meas3[k] for k in RACKS]):+.3f}")
    if not primary:
        return
    pc, pm = paper["cfd_C"], paper["measured_C"]
    for label, ref in (("paper vs this window", meas), ("paper vs its own figure", pm),
                       ("paper vs this window, without rack 5's top (paper R5 as plotted)", meas3)):
        sp = stats([pc[k] - ref[k] for k in RACKS])
        print(f"  {label}: {fmt(sp, keys)}  offset share {100 * sp['share']:.1f} %  "
              f"r {pearson([pc[k] for k in RACKS], [ref[k] for k in RACKS]):+.3f}")
    print("  References (no CFD):")
    for label, mm in (("all 4 rack-5 sensors", meas), ("without rack 5's top", meas3)):
        mbar = sum(mm[k] for k in RACKS) / 5
        sf = stats([mbar - mm[k] for k in RACKS])
        print(f"    every rack at the observed mean {mbar:.3f} C ({label}): mae {sf['mae']:.3f}  rmse {sf['rmse']:.3f}"
              "  (any constant has this centred error)")
    for kind in ("speed_weighted", "time_mean"):
        t = mixed_return(mj, kind)
        sb = stats([t - meas[k] for k in RACKS])
        print(f"    every rack at the mixed {kind.replace('_', '-')} return {t:.3f} C: {fmt(sb)}"
              f"  (CFD better by {sb['mae'] - s['mae']:+.3f} K MAE)")


def section_pt100(name, rows):
    t = val(rows, "T")
    groups = (("all 42", t), ("without rack 1", [r for r in t if not r["name"].startswith("Rack1")]),
              ("fronts", [r for r in t if r["role"] == "rack_front_inlet"]),
              ("rears", [r for r in t if r["role"] == "rack_rear_outlet"]),
              ("pole behind", [r for r in t if r["role"] == "room_vertical_profile_behind_racks"]))
    parts = []
    for label, g in groups:
        s = stats([r["model"] - r["measured"] for r in g])
        parts.append(f"{label} ({s['n']}): mae {s['mae']:.2f} bias {s['bias']:+.2f} low {s['low']}")
    print(f"  {name:11s} " + " | ".join(parts))


def u_groups(rows):
    u = val(rows, "U")
    g = {"rear L": [r for r in u if r["name"].startswith("Mount L")],
         "rear M": [r for r in u if r["name"].startswith("Mount M")],
         "rear R": [r for r in u if r["name"].startswith("Mount R")],
         "all rear": [r for r in u if r["role"] == "rear_zone_below_fancoil_intake"],
         "front pole": [r for r in u if r["role"] == "room_vertical_profile_in_front_of_racks"],
         "all 14": u}
    return u, g


def section_speeds(name, rows):
    u, g = u_groups(rows)
    mean = lambda rr, k: sum(r[k] for r in rr) / len(rr)
    line = "  ".join(f"{k} {mean(v, 'measured'):.3f}/{mean(v, 'model'):.3f}" for k, v in g.items())
    wk = [r for r in u if r["model_speed_with_k"] is not None]
    low = sum(r["model"] < r["measured"] for r in u)
    lowk = sum(r["model_speed_with_k"] < r["measured"] for r in wk)
    r_plain = pearson([r["model"] for r in u], [r["measured"] for r in u])
    r_k = pearson([r["model_speed_with_k"] for r in wk], [r["measured"] for r in wk]) if wk else float("nan")
    ratio = [r["model"] / r["measured"] for r in u]
    v11 = [r for r in u if r["id"] == "V_11"]
    print(f"  {name:11s} measured/model m/s: {line}")
    mk = mean(wk, "model_speed_with_k") if wk else float("nan")
    print(f"  {'':11s} with k: all 14 model {mk:.3f}; low {low}/{len(u)}, with k {lowk}/{len(wk)}; "
          f"r {r_plain:+.3f} (with k {r_k:+.3f}); model/measured {100 * min(ratio):.0f} to {100 * max(ratio):.0f} %"
          + (f"; V_11 {v11[0]['measured']:.3f}/{v11[0]['model']:.3f}" if v11 else ""))
    print(f"  {'':11s} bias: all 14 {mean(u, 'model') - mean(u, 'measured'):+.3f}, front pole "
          f"{mean(g['front pole'], 'model') - mean(g['front pole'], 'measured'):+.3f}, rear "
          f"{mean(g['all rear'], 'model') - mean(g['all rear'], 'measured'):+.3f}")


def section_speed_changes(name, rows, refs):
    u = {r["id"]: r for r in val(rows, "U")}
    bias = sum(r["model"] - r["measured"] for r in u.values()) / len(u)
    out = []
    for rn, rrows in refs:
        ru = {r["id"]: r for r in val(rrows, "U")}
        rb = sum(r["model"] - r["measured"] for r in ru.values()) / len(ru)
        d = {i: u[i]["model"] - ru[i]["model"] for i in u if i in ru}
        big = max(d, key=lambda i: abs(d[i]))
        out.append(f"vs {rn}: mean bias change {bias - rb:+.3f}, largest single change {d[big]:+.3f} ({big}), "
                   f"{sum(abs(x) > 0.05 for x in d.values())} of {len(d)} move > 0.05")
    print(f"  {name:11s} " + " | ".join(out))


def section_r5(name, rows, conf):
    r5 = sorted([r for r in val(rows, "T") if r["name"].startswith("Rack5 front")], key=lambda r: r["z"])
    if len(r5) < 2:
        return
    a, b = r5[-2], r5[-1]
    rack_err = sum(r["model"] - r["measured"] for r in r5) / len(r5)
    print(f"  {name:11s} top pair (z {a['z']:.2f} -> {b['z']:.2f} m): measured {b['measured'] - a['measured']:+.3f}, "
          f"model {b['model'] - a['model']:+.3f} K; top sensor error {b['model'] - b['measured']:+.3f} K "
          f"(its share of the rack-5 mean error {(b['model'] - b['measured']) / len(r5):+.3f} of {rack_err:+.3f}); "
          f"mapping confidence {conf.get(b['id'], '?')}")
    print(f"  {'':11s} front profile bottom-up, z m: measured/model C: "
          + ", ".join(f"{r['z']:.2f}: {r['measured']:.2f}/{r['model']:.2f}" for r in r5))


def section_r5_loads(sensors):
    col = {r["name"]: r["csv_column"] for r in sensors}
    a, b = col.get("Rack5 front 3"), col.get("Rack5 front 4")
    for p in PERIODS:
        mj = measured_file(p)
        if mj is None or a is None or b is None:
            continue
        ch = mj["channels"]
        ta, tb = ch[a]["mean"], ch[b]["mean"]
        print(f"  {p:5s} rack 5 power (channel 3) {float(mj['power_W']['3']):6.0f} W; front 3 {ta:.2f} C, "
              f"front 4 (top) {tb:.2f} C, top minus front 3 {tb - ta:+.2f} K")


def section_convergence(name, res):
    c = res["convergence"]
    st = c.get("settling") or {}
    a0, a1 = c.get("averaged_iterations", [None, None])
    n = c.get("snapshots") or 0
    win = n * (a1 - a0) / (n - 1) if (a0 is not None and n > 1) else None   # snapshots x spacing
    def tau(s):
        s = s or {}
        flag = "measured" if s.get("tau_measured") else ("lower bound" if s.get("tau_lower_bound") else "none")
        return f"{s.get('tau')} ({flag}, n_eff {s.get('n_eff')})"
    lim = f"{win / 30:.0f}" if win else "?"
    print(f"  {name:11s} start-up test {'pass' if st.get('settled') else 'FAIL'} (settled from {st.get('settled_after')}); "
          f"averaged {a0}-{a1}; tau T {tau(c.get('sampling_T'))}; tau U {tau(c.get('sampling_U'))}; "
          f"tau must be <= {lim} to count as measured; half-window change {c.get('max_half_window_change_T')} K")


def section_fancoils(name, res, rows, mj):
    hb = res["heat_balance"]
    pts = {r["name"]: r for r in rows if r["role"] == "fancoil_return"}
    mflow = {}
    for f in res["fan_coils"]:
        u = f["name"]
        x0, y0, z0, x1, y1, z1 = f["slot"]
        h = hb.get(u, {})
        mflow[u] = h.get("m_out", f.get("mdot"))
        tr = h.get("t_return_flux_mean")
        m = mj["fan_coils"][u]
        tm, sw = m["return_T_time_mean"], m["return_T_speed_weighted"]
        duty = mflow[u] * CP * (sw - f["t_supply"])
        pname = "Back cooling wall" if u == "wall" else "Back cooling window"
        p = pts.get(pname)
        ptxt = f"; point sample {p['model']:.3f} vs {p['measured']:.3f} ({p['model'] - p['measured']:+.3f})" if p else ""
        print(f"  {name:11s} {u:6s} slot {1000 * (z1 - z0):.0f} mm x {y1 - y0:.3f} m, {f.get('u_slot')} m/s "
              f"(measured {f.get('u_measured')}), {f.get('momentum_N')} N; supply {f['t_supply']:.3f} C")
        if tr is not None:
            print(f"  {'':11s} {'':6s} flux-mean return {tr:.3f} C: {tr - tm:+.3f} vs time mean {tm:.3f}, "
                  f"{tr - sw:+.3f} vs speed-weighted {sw:.3f}{ptxt}; CFD heat {h.get('heat_W', 0):.1f} W, "
                  f"m cp (speed-weighted return - supply) {duty:.1f} W")
    if all(hb.get(u, {}).get("t_return_flux_mean") is not None for u in mflow):
        cfd = sum(mflow[u] * hb[u]["t_return_flux_mean"] for u in mflow) / sum(mflow.values())
        print(f"  {'':11s} mixed return: CFD {cfd:.4f} C; measured, mass-weighted with this run's flows: "
              f"speed-weighted {mixed_return(mj, 'speed_weighted', mflow):.4f}, time mean {mixed_return(mj, 'time_mean', mflow):.4f}; "
              f"heat out {hb.get('total_heat_W')} W vs IT {hb.get('it_power_W')} W")


def section_paper_profiles(name, rows, sensors, fig, show_paper):
    col = {r["id"]: r["csv_column"] for r in sensors}
    for key, role, unit in (("fig7d_speed_m_s", "room_vertical_profile_in_front_of_racks", "m/s"),
                            ("fig7c_temperature_C", "room_vertical_profile_behind_racks", "K")):
        f = fig.get(key)
        if not f:
            continue
        pole = {col[r["id"]]: r for r in val(rows, "U" if "speed" in key else "T") if r["role"] == role}
        chans = f["channels_bottom_up"]
        if not all(c in pole for c in chans):
            continue
        ds = [pole[c]["measured"] for c in chans]          # dataset, in the paper's order
        d_meas = [m - d for m, d in zip(f["measured"], ds)]
        e_paper = [c - d for c, d in zip(f["cfd"], ds)]
        lab = sorted(pole.values(), key=lambda r: r["z"])   # dataset, in the labelled-image order
        e_lab = [c - r["measured"] for c, r in zip(f["cfd"], lab)]
        e_this = [r["model"] - r["measured"] for r in lab]
        mae = lambda e: sum(abs(x) for x in e) / len(e)
        if show_paper:
            print(f"  {key}: the paper's plotted measured values minus the dataset (paper order) "
                  f"{min(d_meas):+.3f} to {max(d_meas):+.3f} {unit}; the paper's CFD against the dataset: MAE "
                  f"{mae(e_paper):.3f} (paper order), {mae(e_lab):.3f} (labelled order)")
        print(f"  {name:11s} {key}: this model MAE {mae(e_this):.3f} {unit} (labelled order)")


def check_inputs(name, rows, sensors, mj):
    col = {r["id"]: r["csv_column"] for r in sensors}
    bad = 0
    n = 0
    for r in rows:
        c = col.get(r["id"])
        ch = (mj.get("channels") or {}).get(c) if c else None
        if ch is None or r["measured"] is None:
            continue
        n += 1
        bad += abs(ch["mean"] - r["measured"]) > 5e-4
    return n, bad


# ---------------------------------------------------------------- main
def main(argv):
    global HERE
    for a in argv:
        if a.startswith("--base="):
            HERE = Path(a.split("=", 1)[1]).resolve()
    names = [a for a in argv if not a.startswith("-")]
    runs, skipped = [], []
    for n, d in find_runs(names):
        try:
            runs.append((n, *read_run(d)))
        except (ValueError, KeyError, OSError) as exc:      # half-written by a running batch
            skipped.append(f"{n} ({type(exc).__name__})")
    if not runs:
        sys.exit("no finished runs found")
    refs = [(n, *read_run(d)) for n, d in find_refs()]
    paper = json.loads((HERE / "data" / "paper_fig7b_digitised.json").read_text())
    with open(HERE / "data" / "sensors.csv", newline="") as fh:
        sensors = list(csv.DictReader(fh))
    conf = {r["id"]: r.get("mapping_confidence", "?") for r in sensors}
    mjs = {}
    for _, res, _ in runs + refs:
        mjs.setdefault(res["period"], measured_file(res["period"]))
    allr = runs + [(n + " (pre-freeze ref)", res, rows) for n, res, rows in refs]

    print("Post-hoc review checks, step 4 (not scores). Finished runs: " + ", ".join(n for n, _, _ in runs))
    if skipped:
        print("Skipped, not readable yet: " + ", ".join(skipped))
    print("\n0. Inputs: measured values in comparison.csv against data/measured_<period>.json")
    for n, res, rows in runs:
        k, bad = check_inputs(n, rows, sensors, mjs[res["period"]])
        print(f"  {n:11s} {k} sensors compared, {bad} differ by more than 0.0005")

    print("\n1. Rack inlets, racks 2-6 (rack 5 = mean of its four front sensors)")
    for n, res, rows in allr:
        is_run = any(n == m for m, _, _ in runs)
        rr = [(rn, rrows) for rn, _, rrows in refs] if (res["period"] == "idle" and is_run) else []
        section_racks(n, res, rows, rr)

    print("\n2. Centred comparison (post hoc): each model's mean offset removed; idle runs only")
    for n, res, rows in runs:
        if res["period"] == "idle":
            section_centred(n, res, rows, paper, mjs["idle"], primary=(n == "aau_idle"))

    print("\n3. PT100 sensors (model minus measured, K; 'low' = model reads low)")
    for n, res, rows in allr:
        section_pt100(n, rows)

    print("\n4. Anemometers (14): group means measured/model, m/s")
    for n, res, rows in allr:
        section_speeds(n, rows)
    if refs:
        print("\n4b. Air-speed changes against the two pre-freeze 0.1 m test runs (idle runs only)")
        for n, res, rows in runs:
            if res["period"] == "idle":
                section_speed_changes(n, rows, [(rn, rr) for rn, _, rr in refs])

    print("\n5. Rack 5 front, top sensor minus the one below (order bottom-up by z)")
    for n, res, rows in allr:
        section_r5(n, rows, conf)
    print("  Measured only, every load period in data/:")
    section_r5_loads(sensors)

    print("\n6. Convergence flags (rule 2 as worded needs both tau flags true; they exclude each other)")
    for n, res, rows in allr:
        section_convergence(n, res)

    print("\n7. Fan coils: slots, and the model's return temperatures against both measured averages")
    for n, res, rows in allr:
        section_fancoils(n, res, rows, mjs[res["period"]])

    figp = HERE / "posthoc" / "paper_fig7cd_digitised.json"
    if figp.is_file():
        print("\n8. The paper's Fig. 7c and 7d profiles against the dataset (values read off before the freeze; "
              "file added after it)")
        fig = json.loads(figp.read_text())
        first = True
        for n, res, rows in runs:
            if res["period"] == "idle":
                section_paper_profiles(n, rows, sensors, fig, first)
                first = False


if __name__ == "__main__":
    main(sys.argv[1:])
