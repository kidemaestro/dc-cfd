#!/usr/bin/env python3
"""Collect finished runs into the files the viewer page reads.

    python3 viewer/build_data.py

Writes viewer/data/<run>.json for the 3D scenes (through export_view.py),
viewer/data/study.json with every number quoted on the page (scenario table,
verification studies, Gulf hour count) and copies the figures the page shows
into viewer/img/. It stops, before changing anything, when a run or a figure the
page shows is missing; with --partial it leaves such runs out and keeps the
previous image of a missing figure. Data and images are written to new folders
that replace viewer/data and viewer/img only when everything has been written.
"""
import csv
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
ROOM = HERE.parent / "01_hot_cold_aisle"
GULF = HERE.parent / "03_gulf_free_cooling" / "results"
AAU = HERE.parent / "04_aau_validation"
sys.path.insert(0, str(ROOM))

import export_view  # noqa: E402
import foamcase     # noqa: E402

# run name, title in the scene menu, one-line description
SCENES = [
    ("baseline", "AI rack in a legacy row (baseline)",
     "Rack A4 holds three air-cooled 8-GPU servers, 43 kW in total. The other 15 racks stay at 5 kW and the room "
     "still gets the airflow it was sized for."),
    ("legacy", "Legacy room, 16 racks of 5 kW",
     "The room before the AI rack arrives. Supply air exceeds what the racks draw by 17 %."),
    ("hac", "Baseline with hot-aisle containment",
     "The hot aisles are boxed in up to the ceiling, where the return grilles sit. Supply air is unchanged."),
    ("cac", "Baseline with cold-aisle containment",
     "The cold aisle gets a roof and end doors. Supply air is unchanged, so the racks get less air than they ask for."),
    ("air8p5", "Baseline with 29 % more supply air",
     "Same room, supply raised from 6.6 to 8.5 m³/s (114 % of what the racks draw)."),
    ("air10", "Baseline with 52 % more supply air",
     "Supply raised from 6.6 to 10 m³/s, still without containment."),
    ("cac_air7p5", "Cold-aisle containment with matched supply air",
     "The cold aisle is closed and the supply is raised from 6.6 to 7.5 m³/s, about what the racks are designed to draw."),
    ("rdhx", "Baseline with a rear-door cooler on the AI rack",
     "A rear-door heat exchanger removes 80 % of the AI rack's heat before the air leaves the rack."),
    ("liq135", "135 kW liquid-cooled rack in the row",
     "Rack A4 is a 135 kW direct-liquid-cooled rack. 90 % of its heat leaves in water; 13.5 kW still goes to room air."),
    ("liq227", "227 kW liquid-cooled rack in the row",
     "Rack A4 is a 227 kW rack with 96 % of the heat in water; about 9 kW still goes to room air."),
    ("leg25", "Legacy room with standard 25 % open tiles",
     "Same legacy room, but the floor tiles are 25 % open instead of 40 %: the stronger tile force draws warm room air in at the row ends."),
    ("href0_long", "Baseline with the earlier return-grille setting",
     "Same room and inputs as the baseline, with the pressure setting on the return grilles that was used before the "
     "independent review, run for 10,000 iterations. Compare the racks at the row ends with the baseline."),
]

# studies shown on the page: key -> (title, [(run, label, x value or None)])
STUDIES = {
    "power": ("AI rack power", [("legacy", "5 kW (legacy)", 5), ("ai14", "14.3 kW (1 server)", 14.3),
                                ("ai29", "28.6 kW (2 servers)", 28.6), ("baseline", "43 kW (3 servers)", 43)]),
    "airflow": ("Supply airflow with the 43 kW rack", [("baseline", "6.6 m³/s (as built)", 6.6), ("air7p5", "7.5 m³/s", 7.5),
                                                       ("air8p5", "8.5 m³/s", 8.5), ("air10", "10 m³/s", 10)]),
    "fixes": ("Ways to make the 43 kW rack fit", [("baseline", "Do nothing", None), ("air8p5", "More supply air (8.5 m³/s)", None),
                                                  ("cac", "Cold-aisle containment", None),
                                                  ("cac_air7p5", "Cold-aisle containment + 7.5 m³/s", None),
                                                  ("hac", "Hot-aisle containment", None),
                                                  ("rdhx", "Rear-door cooler on the AI rack", None)]),
    "liquid": ("Liquid-cooled racks in the same slot", [("baseline", "43 kW air-cooled", None),
                                                        ("liq135", "135 kW, 90 % to water", None),
                                                        ("liq227", "227 kW, 96 % to water", None),
                                                        ("liq135_l85", "135 kW, 85 % to water", None),
                                                        ("liq155_l85", "155 kW, 85 % to water", None),
                                                        ("liq135_dt10", "135 kW, 90 % to water, 10 K air rise", None),
                                                        ("liq135_dt20", "135 kW, 90 % to water, 20 K air rise", None)]),
    "tiles_legacy": ("Tile open area, legacy room", [("leg25", "25 % open", 25), ("legacy", "40 % open", 40),
                                                     ("leg56", "56 % open", 56), ("leg100", "no tile force", 100)]),
    "tiles_baseline": ("Tile open area, baseline", [("base_t25", "25 % open", 25), ("baseline", "40 % open", 40),
                                                    ("base_t56", "56 % open", 56)]),
    "tile_model": ("Tile force settings, legacy room with 25 % tiles",
                   [("leg25", "reference: layer 0.15 m, factor 1.0, 0.10 m cells", None),
                    ("leg25_h10", "layer 0.10 m", None), ("leg25_h30", "layer 0.30 m", None),
                    ("leg25_c16", "momentum factor 1.6", None),
                    ("leg25_m15", "0.15 m cells", None), ("leg25_m075", "0.075 m cells", None)]),
    "tile_model_40_legacy": ("Tile force settings, legacy room with 40 % tiles",
                             [("legacy", "reference: layer 0.15 m, factor 1.0", None),
                              ("legacy_h30", "layer 0.30 m", None), ("legacy_c16", "momentum factor 1.6", None)]),
    "tile_model_40_base": ("Tile force settings, baseline (40 % tiles, 43 kW rack)",
                           [("baseline", "reference: layer 0.15 m, factor 1.0", None),
                            ("base_h30", "layer 0.30 m", None), ("base_c16", "momentum factor 1.6", None)]),
    # 0.10 m is the baseline run itself; the 0.075 m run has 8,000 iterations because a finer mesh settles later
    "mesh": ("Cell size, baseline", [("m15", "0.15 m", 0.15), ("baseline", "0.10 m", 0.10), ("m075", "0.075 m", 0.075)]),
    "turbulence": ("Turbulence model, baseline", [("baseline", "standard k-ε", None), ("base_rng", "RNG k-ε", None)]),
    "fan": ("Rack fan stiffness, baseline", [("base_dp150", "150 Pa", 150), ("baseline", "300 Pa", 300),
                                             ("base_dp600", "600 Pa", 600)]),
    "prandtl": ("Turbulent Prandtl number, baseline", [("baseline", "0.85", 0.85), ("base_prt1", "1.0 (solver default)", 1.0)]),
    "relaxation": ("Solver relaxation factors, baseline",
                   [("baseline", "default (pressure 0.7, velocity 0.3, energy 0.5, turbulence 0.5)", None),
                    ("base_rx", "faster set (pressure 0.3, velocity 0.7, energy 0.8, turbulence 0.7)", None)]),
    # two 10,000-iteration runs averaged over iterations 4,000 to 10,000; the page takes the size of the
    # difference from verification/pair_*.json, where each run's own solver memory sets its error
    "return_bc": ("Pressure condition on the return grilles, 10,000-iteration runs",
                  [("baseline_long", "uniform static pressure", None), ("href0_long", "as before the review", None)]),
}

FIGURES = [
    (GULF / "gulf_free_cooling_matrix.png", "gulf_matrix.png"),
    (GULF / "gulf_tradeoff.png", "gulf_tradeoff.png"),
    (GULF / "gulf_heat_vs_humidity.png", "gulf_heat_vs_humidity.png"),
    (GULF / "carpet_dubai.png", "carpet_dubai.png"),
    (ROOM / "verification" / "transient_m15.png", "transient.png"),
    (ROOM / "runs" / "baseline" / "figures" / "convergence.png", "convergence.png"),
    (ROOM / "verification" / "sampling_baseline_long.png", "sampling.png"),
]


SKIP = set()          # runs left out of a --partial build because files are missing


def read_aau():
    """Step 4: every finished Aalborg run, as summarise.py tabulates it (sensor list left out), with the paper's Fig. 7b."""
    if not (AAU / "summarise.py").exists() or not (AAU / "runs").exists():
        return None
    sys.path.insert(0, str(AAU))
    import summarise
    rows = [summarise.row(json.loads(f.read_text())) for f in sorted((AAU / "runs").glob("*/result.json"))]
    if not rows:
        return None
    idle = {r["inputs"]["physics_sha256_without_period"]: r for r in rows
            if r["period"] == "idle" and r["inputs"].get("physics_sha256_without_period")}
    for r in rows:
        mate = idle.get(r["inputs"].get("physics_sha256_without_period"))
        r["load_response"] = summarise.response(r, mate) if (mate and r["period"] != "idle") else None
        r["load_response_vs"] = mate["name"] if (mate and r["period"] != "idle") else None
    runs = {}
    for r in rows:
        sens = r.pop("sensors", None) or {}
        r["sensor_notes"] = {k: sens[k] for k in ("Rack5 front 4",) if k in sens}   # the hot spot at the top of rack 5
        cmp_csv = AAU / "runs" / r["name"] / "comparison.csv"
        if cmp_csv.exists():      # measured rack means at full precision (result.json rounds them to 3 dp; the page
                                  # rounds again). Scores stay as aau_post.py computed them.
            import csv, re
            rows_c = list(csv.DictReader(open(cmp_csv)))
            meas, model = {}, {}
            for x in rows_c:
                m = re.match(r"Rack(\d)", x["name"]) if x["role"] == "rack_front_inlet" else None
                if m:
                    meas.setdefault("R" + m.group(1), []).append(float(x["measured"]))
                    model.setdefault("R" + m.group(1), []).append(float(x["model"]))
            mean = lambda v: sum(v) / len(v)
            for k in meas:
                if k in r["racks"]:
                    r["racks"][k]["meas"] = round(mean(meas[k]), 5)
        runs[r["name"]] = r
    paper = json.loads((AAU / "data" / "paper_fig7b_digitised.json").read_text())
    racks = ["R2", "R3", "R4", "R5", "R6"]
    d = [paper["cfd_C"][k] - paper["measured_C"][k] for k in racks]
    paper["scores_digitised"] = dict(mae=round(sum(abs(x) for x in d) / len(d), 3), bias=round(sum(d) / len(d), 3),
                                     max_abs=round(max(abs(x) for x in d), 3))
    if "aau_idle" in runs:        # the paper's model against the same steady window the scored run uses
        m = runs["aau_idle"]["racks"]
        d = [paper["cfd_C"][k] - m[k]["meas"] for k in racks]
        paper["scores_vs_idle_window"] = dict(mae=round(sum(abs(x) for x in d) / len(d), 3), bias=round(sum(d) / len(d), 3),
                                              max_abs=round(max(abs(x) for x in d), 3))
    return dict(runs=runs, paper=paper)


def read_run(name):
    case = ROOM / "runs" / name
    if name in SKIP or not (case / "result.json").exists():
        return None
    res = json.load(open(case / "result.json"))
    P = yaml.safe_load(open(case / "params_used.yaml"))
    L = foamcase.layout(P)
    racks, room, chk = res["racks"], res["room"], res["checks"]
    hot = np.array([r["inlet_hot"] for r in racks])
    mean = np.array([r["inlet_mean"] for r in racks])
    special = [r for r in racks if r["label"]]
    ai = special[0] if special else None
    rec = np.array([r.get("inlet_mean_recomputed", np.nan) for r in racks])
    out = dict(
        run=name, cells=res["cells"], cell_size=float(P["mesh"]["cell_size"]), iterations=int(P["solver"]["iterations"]),
        it_kw=L["power"] / 1000, air_kw=L["room_heat"] / 1000, supply_m3s=L["q_supply"], demand_m3s=L["q_racks"],
        open_fraction=L["open_fraction"], plenum_pa=L["plenum_pa"], containment=L["containment"],
        hottest=float(hot.max()), hottest_rack=racks[int(hot.argmax())]["rack"], mean_inlet=float(mean.mean()),
        n=len(racks), n_rec=room["racks_above_recommended"], n_a1=room["racks_above_allowable"],
        n_rec_range=room.get("racks_above_recommended_range"), n_a1_range=room.get("racks_above_allowable_range"),
        hot_se=[round(float(r.get("inlet_hot_se", 0)), 3) for r in racks],
        hottest_se=float(racks[int(hot.argmax())].get("inlet_hot_se", 0)),
        se_max=float(max(r.get("inlet_hot_se", 0) for r in racks)),
        snapshots=(chk.get("sampling") or {}).get("snapshots"), n_eff=(chk.get("sampling") or {}).get("inlet_hot_n_eff"),
        residuals={k: v["final"] for k, v in (chk.get("residuals") or {}).items()},
        rci_hi_a1=room["rci_hi_A1"], rci_hi_h1=room["rci_hi_H1"], shi=room["shi"], rti=room["rti"],
        rci_hi=room.get("rci_hi", room["rci_hi_A1"]), rci_star=bool(room.get("rci_hi_over_allowable", False)),
        rci_intakes=room.get("rci_intakes"), limit_class=room.get("limit_class", "A1"),
        rec_c=room.get("recommended_c", 27.0), allow_c=room.get("allowable_c", 32.0),
        return_c=room["return_temp_c"], bypass=res.get("bypass"),
        rack_flow=room["rack_flow_m3s"], rack_flow_design=room["rack_flow_design_m3s"],
        mass_in=chk["m_in"], mass_out=chk["m_out"], heat_out=chk["heat_out_kw"], heat_in=chk["power_kw"],
        heat_expected=chk.get("expected_kw", chk["power_kw"] - chk.get("lift_kw", 0.0)),
        lift_kw=chk.get("lift_kw", 0.0), supply_mixing_kw=chk.get("supply_mixing_kw", 0.0),
        heat_out_range=chk.get("heat_out_range_kw"),
        spread_max=float(max(r.get("inlet_hot_spread", 0) for r in racks)),
        recheck_max=float(np.nanmax(np.abs(rec - mean))) if np.isfinite(rec).any() else None,
        ends_hot=float(np.mean([r["inlet_hot"] for r in racks if r["rack"][1:] in ("1", str(len(racks) // 2))])),
        mid_hot=float(np.mean([r["inlet_hot"] for r in racks if r["rack"][1:] not in ("1", str(len(racks) // 2))])),
        least_fresh=min((r.get("fresh_fraction") for r in racks if r.get("fresh_fraction") is not None), default=None),
        racks=[r["rack"] for r in racks], inlet_hot=[round(float(v), 2) for v in hot],
        inlet_mean=[round(float(v), 2) for v in mean],
    )
    RAW[name] = dict(inlet_hot=hot, inlet_mean=mean, hot_se=np.array([float(r.get("inlet_hot_se", 0)) for r in racks]),
                     mean_se=np.array([float(r.get("inlet_mean_se", 0)) for r in racks]))
    samp = chk.get("sampling") or {}
    st = chk.get("settling") or {}
    avg = res.get("averaged_iterations") or [None]
    out.update(settled=st.get("settled"), settled_after=st.get("settled_after"), startup_level=st.get("level"),
               startup_ratio=(st.get("blocks") or [{}])[-1].get("ratio"), startup_blocks=st.get("blocks"),
               avg_from=avg[0], avg_to=avg[-1])
    out.update(window_iterations=samp.get("window_iterations"), tau=samp.get("inlet_hot_tau"),
               tau_measured=bool(samp.get("inlet_hot_tau_measured")), batch_ratio=samp.get("inlet_hot_batch_ratio"),
               se_rough=bool(samp.get("inlet_hot_tau_lower_bound")),       # too few independent states: the error is rough
               mass_error_pct=float(abs(chk["m_out"] - chk["m_in"]) / chk["m_in"] * 100))
    if ai:
        out["ai"] = dict(rack=ai["rack"], power_kw=ai["power_kw"], air_kw=ai["air_kw"], inlet_hot=ai["inlet_hot"],
                         inlet_mean=ai["inlet_mean"], exhaust=ai["exhaust_mean"], flow=ai["flow_m3s"],
                         flow_design=ai["flow_design_m3s"], fresh=ai.get("fresh_fraction"),
                         rise=ai["exhaust_mean"] - ai["inlet_mean"])
    return {k: (round(v, 6 if k == "mass_error_pct" else 4) if isinstance(v, float) else v) for k, v in out.items()}


RAW = {}        # unrounded per-rack values of every run read, for the comparisons


def differences(a, b):
    """rms and largest difference between two runs, rack by rack (mean inlet and hottest band).

    The differences are judged against the sampling error of the two snapshot averages: 'expected_rms' is the
    rms difference that sampling alone would produce, 'ratio' the rms of difference / its standard error
    (about 1 when the two runs differ by no more than their sampling error), and 'beyond_noise' the number of
    racks whose difference exceeds two standard errors of the difference. Computed from unrounded values."""
    A, B = RAW[a["run"]], RAW[b["run"]]
    out = {}
    for key, se in (("inlet_mean", "mean_se"), ("inlet_hot", "hot_se")):
        d = A[key] - B[key]
        sd = np.sqrt(A[se] ** 2 + B[se] ** 2)
        # four decimals are kept so that the page, which rounds for display, does not round twice
        out[key] = dict(rms=round(float(np.sqrt(np.mean(d ** 2))), 4), max=round(float(np.abs(d).max()), 4),
                        rack=a["racks"][int(np.abs(d).argmax())],
                        expected_rms=round(float(np.sqrt(np.mean(sd ** 2))), 4),
                        ratio=round(float(np.sqrt(np.mean((d / np.maximum(sd, 0.02)) ** 2))), 2),
                        beyond_noise=int((np.abs(d) > 2 * sd).sum()), noise_median=round(float(np.median(2 * sd)), 2),
                        noise_max=round(float((2 * sd).max()), 2))
    return out


LONG_RUNS = {"baseline_long": "baseline", "href0_long": None, "air7p5_long": "air7p5", "air8p5_long": "air8p5",
             "air10_long": "air10"}      # 10,000-iteration runs and the 6,000-iteration runs they extend (late shift)


def main(partial=False):
    # Rebuilding replaces everything in viewer/data. Stop before changing anything if runs the page shows are not
    # on this machine (for example in the archive, which keeps only their numbers, or after a few runs of your own).
    need = {}
    for n in [n for n, _, _ in SCENES] + [n for _, rows in STUDIES.values() for n, _, _ in rows] + list(LONG_RUNS):
        need.setdefault(n, {"result.json", "params_used.yaml"})
    for n, _, _ in SCENES:
        need[n] |= {"result.vtu", "result_return.vtp", "result_raw.json"}
    for n, short in LONG_RUNS.items():
        need[n].add("result_raw.json")
        if short:
            need.setdefault(short, {"result.json", "params_used.yaml"}).add("result_raw.json")
    missing = sorted(f"{n} ({', '.join(sorted(f for f in files if not (ROOM / 'runs' / n / f).exists()))})"
                     for n, files in need.items() if any(not (ROOM / "runs" / n / f).exists() for f in files))
    missing += [f"figure {src.relative_to(HERE.parent)}" for src, _ in FIGURES if not src.exists()]
    if missing and not partial:
        raise SystemExit("Not rebuilt: files of runs the page uses are missing in 01_hot_cold_aisle/runs: " + "; ".join(missing)
                         + ".\nRebuilding now would drop them from the page; viewer/data is left as it is. Make them first "
                         "(bash studies.sh), or rebuild with only the runs you have: python3 viewer/build_data.py --partial")
    if missing:
        print("  --partial: left out " + "; ".join(missing) + " (a missing figure keeps its previous image)")
    SKIP.update(n for n, files in need.items() if any(not (ROOM / "runs" / n / f).exists() for f in files))
    data = HERE / "data_new"
    if data.exists():
        shutil.rmtree(data)
    data.mkdir()
    img_new = HERE / "img_new"
    try:
        build(data)
        if img_new.exists():                    # page images: staged the same way
            shutil.rmtree(img_new)
        if (HERE / "img").exists():
            shutil.copytree(HERE / "img", img_new)
        else:
            img_new.mkdir()
        for src, name in FIGURES:
            if src.exists():
                shutil.copy(src, img_new / name)
        aau_fig = AAU / "runs" / "aau_idle" / "figures" / "parity.png"   # step 4: shown only once the scored run exists
        if aau_fig.exists():
            shutil.copy(aau_fig, img_new / "aau_parity.png")
    except BaseException:
        shutil.rmtree(data, ignore_errors=True)        # leave viewer/data and viewer/img as they were
        shutil.rmtree(img_new, ignore_errors=True)
        raise
    for new, final in ((data, HERE / "data"), (img_new, HERE / "img")):   # everything written: swap the new folders in
        old = final.with_name(final.name + "_old")
        if old.exists():
            shutil.rmtree(old)
        if final.exists():
            final.rename(old)
        new.rename(final)
        if old.exists():
            shutil.rmtree(old)


def build(data):
    index = []
    for name, title, blurb in SCENES:
        if name not in SKIP and (ROOM / "runs" / name / "result.vtu").exists():
            index.append(export_view.export(name, data, title=title, blurb=blurb))
    (data / "index.json").write_text(json.dumps(index, indent=1))

    runs = {}
    names = {n for _, rows in STUDIES.values() for n, _, _ in rows} | {n for n, _, _ in SCENES}
    for name in sorted(names):
        r = read_run(name)
        if r:
            runs[name] = r
    studies = {}
    for key, (title, rows) in STUDIES.items():
        have = [dict(run=n, label=lab, x=x) for n, lab, x in rows if n in runs]
        if have:
            studies[key] = dict(title=title, rows=have)
    # differences against the reference run of each verification study
    refs = dict(mesh=None, turbulence="baseline", fan="baseline", tile_model="leg25", prandtl="baseline",
                tile_model_40_legacy="legacy", tile_model_40_base="baseline",
                relaxation="baseline", return_bc="baseline_long")
    for key, ref in refs.items():
        if key not in studies:
            continue
        ref = ref or studies[key]["rows"][-1]["run"]            # finest mesh available
        if ref not in runs:
            continue
        studies[key]["reference"] = ref
        for row in studies[key]["rows"]:
            row["diff"] = differences(runs[row["run"]], runs[ref])
    # the two long runs: each has its own solver memory, which post.py cannot measure on the slower one, so
    # the size of their difference and its error are taken from verification/sampling_study.py --pair
    pair = ROOM / "verification" / "pair_baseline_long_vs_href0_long.json"
    if "return_bc" in studies and pair.exists():
        pj = json.load(open(pair))
        for row in studies["return_bc"]["rows"]:
            if row["run"] == "href0_long" and "diff" in row:
                # no count of racks "beyond two standard errors" for this pair: the slower run has three or four batches,
                # so its standard errors are rough. The table shows the racks whose snapshots never overlap instead.
                for q in ("inlet_hot", "inlet_mean"):
                    row["diff"][q].update(rms=round(pj[q]["rms"], 2), max=round(abs(pj[q]["max"]), 2), rack=pj[q]["max_rack"],
                                          max_signed=round(pj[q]["max"], 2), expected_rms=round(pj[q]["expected_rms"], 2),
                                          beyond_noise=None, ratio=None, noise_median=None, expected_rough=True,
                                          steady_and_apart=len(pj[q].get("steady_and_apart_racks") or []),
                                          noise_max=round(pj[q]["max_half_width_95"], 2), never_overlap=pj[q]["never_overlap"])
    # the same differences addressed by run name, for the sentences on the page
    diffs = {key: {row["run"]: row["diff"] for row in st["rows"] if "diff" in row} for key, st in studies.items()}

    checks = {}
    if runs:
        vals = list(runs.values())
        checks["runs"] = len(vals)
        checks["mass_error_max_pct"] = round(max(v["mass_error_pct"] for v in vals), 4)
        heat = [v["heat_out"] / v["heat_expected"] for v in vals]
        checks["heat_closure_min_pct"], checks["heat_closure_max_pct"] = round(100 * min(heat), 1), round(100 * max(heat), 1)
        # single snapshots are not in balance: the worst one, as a share of the heat expected at the return
        snap = [max(abs(x - v["heat_expected"]) for x in v["heat_out_range"]) / v["heat_expected"]
                for v in vals if v.get("heat_out_range")]
        if snap:
            checks["heat_snapshot_worst_pct"] = round(100 * max(snap), 1)
        checks["lift_pct"] = [round(100 * min(v["lift_kw"] / v["heat_in"] for v in vals), 2),
                              round(100 * max(v["lift_kw"] / v["heat_in"] for v in vals), 2)]
        checks["supply_mixing_pct"] = [round(100 * min(v["supply_mixing_kw"] / v["heat_in"] for v in vals), 2),
                                       round(100 * max(v["supply_mixing_kw"] / v["heat_in"] for v in vals), 2)]
        # typical error of the rooms that do not settle (contained rooms and the rear-door room settle and their
        # error is ~0). Left out: runs whose error is only rough, and the long repeat of a run that is counted itself.
        # Also left out: runs not yet repeated at the present run length (no start-up test), whose errors were
        # computed on a window inside the start-up drift.
        unsteady = [v for v in vals if v["se_max"] > 0.05 and not v.get("se_rough") and v.get("settled") is not None
                    and not (v["run"].endswith("_long") and v["run"][:-5] in runs)]
        checks["se_rough_runs"] = sorted(v["run"] for v in vals if v.get("se_rough"))
        if unsteady:
            checks["se2_typical_k"] = round(2 * float(np.sqrt(np.mean([x ** 2 for v in unsteady for x in v["hot_se"]]))), 2)
        checks["tau_iterations"] = next((v["tau"] for v in vals if v.get("tau")), None)
        checks["tau_measured_runs"] = {v["run"]: v["tau"] for v in vals if v.get("tau_measured")}
        rc = [v["recheck_max"] for v in vals if v["recheck_max"] is not None]
        if rc:
            checks["recheck_max_k"], checks["recheck_runs"] = round(max(rc), 2), len(rc)
        checks["spread_max_k"] = round(max(v["spread_max"] for v in vals), 2)
        # largest error among the runs with the corrected return-grille setting (the run with the old setting
        # wanders far more slowly; its error is a lower bound and is reported with that comparison)
        ok = [v for v in vals if not v.get("se_rough") and v.get("settled") is not None] or vals
        worst_se = max(ok, key=lambda v: v["se_max"])
        checks["se2_max_k"], checks["se2_max_run"] = round(2 * worst_se["se_max"], 2), worst_se["run"]
        checks["se2_median_k"] = round(2 * float(np.median([x for v in vals for x in v["hot_se"]])), 2)
        checks["snapshots"] = max((v["snapshots"] or 0) for v in vals)
        res = [v["residuals"] for v in vals if v.get("residuals")]
        if res:
            checks["residual_max"] = {k: float(f"{max(r.get(k, 0) for r in res):.1e}") for k in ("p_rgh", "h", "Uy", "k")}
    if "legacy" in runs:                                        # a symmetric room must give a symmetric answer
        r = runs["legacy"]
        t = dict(zip(r["racks"], r["inlet_hot"]))
        n = r["n"] // 2
        pairs = [abs(t[f"A{i}"] - t[f"B{i}"]) for i in range(1, n + 1)] + \
                [abs(t[f"{row}{i}"] - t[f"{row}{n + 1 - i}"]) for row in "AB" for i in range(1, n // 2 + 1)]
        checks["symmetry_max_k"] = round(max(pairs), 2)
    tr = ROOM / "verification" / "transient_m15.csv"
    if tr.exists():
        rows = list(csv.DictReader(open(tr)))
        d_mean = np.array([float(r["transient_inlet_mean_c"]) - float(r["steady_inlet_mean_c"]) for r in rows])
        d_hot = np.array([float(r["transient_inlet_hot_band_c"]) - float(r["steady_inlet_hot_band_c"]) for r in rows])
        checks["transient"] = dict(
            mean_rms=round(float(np.sqrt(np.mean(d_mean ** 2))), 2), mean_max=round(float(np.abs(d_mean).max()), 2),
            hot_rms=round(float(np.sqrt(np.mean(d_hot ** 2))), 2), hot_max=round(float(np.abs(d_hot).max()), 2),
            hot_max_rack=rows[int(np.abs(d_hot).argmax())]["rack"],
            swing_max=round(max(float(r["transient_hot_band_swing_k"]) for r in rows), 2))
        if "transient_hot_band_se_k" in rows[0]:
            # the steady error is the one of the run as it is post-processed now, when that run is available
            st_se = RAW["m15"]["hot_se"] if "m15" in RAW else np.array([float(r["steady_hot_band_se_k"]) for r in rows])
            noise = 2 * np.sqrt(np.array([float(r["transient_hot_band_se_k"]) for r in rows]) ** 2 + st_se ** 2)
            tr_se = np.array([float(r["transient_hot_band_se_k"]) for r in rows])
            checks["transient"].update(beyond_noise=int((np.abs(d_hot) > noise).sum()), racks=len(rows),
                                       noise_median=round(float(np.median(noise)), 2),
                                       se2_median=round(2 * float(np.median(tr_se)), 2), se2_max=round(2 * float(tr_se.max()), 2),
                                       se2_max_rack=rows[int(tr_se.argmax())]["rack"])
    ver = ROOM / "verification"
    # solver memory, the run-length table and the paired comparison of the two long runs
    checks["sampling"] = {f.stem[9:]: json.load(open(f)) for f in sorted(ver.glob("sampling_*.json"))}
    for sj in checks["sampling"].values():                      # the period to the nearest hundred, for "about every ..."
        for k in (sj.get("keys") or {}).values():
            if k.get("oscillation"):
                k["oscillation"]["period_about"] = int(round(k["oscillation"]["period"], -2))
    checks["sampling_study"] = checks["sampling"].get("baseline_long")
    if checks["sampling_study"]:                                # the row of the run-length table at the default length
        rl = checks["sampling_study"].get("run_length") or []
        checks["run_length_default"] = next((x for x in rl if x["iterations"] == 6000), rl[-1] if rl else None)
    checks["pairs"] = {f.stem[5:]: json.load(open(f)) for f in sorted(ver.glob("pair_*.json"))}
    for f in sorted(ver.glob("pair_*.csv")):                     # rack-by-rack differences of each pair
        rows = list(csv.DictReader(open(f)))
        pr = checks["pairs"].setdefault(f.stem[5:], {})
        pr["rows"] = rows
        for q, short in (("inlet_hot", "hot"), ("inlet_mean", "mean")):   # the same, addressed by rack
            def col(r, start):                                      # the column whose name starts with ...
                return r[next(k for k in r if k.startswith(start))]
            pr[short] = {r["rack"]: dict(d=float(col(r, "difference_K")), se=float(col(r, "standard_error_of_difference_K")),
                                         half=float(col(r, "half_width_of_")), apart=r["snapshots_never_overlap"] == "1",
                                         gap=float(r["gap_between_the_two_ranges_K"]),
                                         d1=float(r["difference_first_half_K"]), d2=float(r["difference_second_half_K"]),
                                         d3=[float(r["difference_first_third_K"]), float(r["difference_middle_third_K"]),
                                             float(r["difference_last_third_K"])],
                                         steady=r["same_sign_and_at_least_half_the_size_in_each_third"] == "1")
                         for r in rows if r["quantity"] == q}
            if q in pr:                                             # the racks where the two runs never overlap, in words
                pr[q]["never_overlap_text"] = ", ".join(pr[q].get("never_overlap_racks") or [])
                pr[q]["half_range"] = sorted([round(abs(pr[q]["max_first_half"]), 1), round(abs(pr[q]["max_second_half"]), 1)])
                pr[q]["steady_text"] = ", ".join(pr[q].get("steady_and_apart_racks") or [])
                pr[q]["max_thirds_text"] = ", ".join(f"{x:+.1f}".replace("-", "\u2212") for x in pr[q].get("max_thirds") or [])
    # late shift: scenario runs repeated for 10,000 iterations. The published 6,000-iteration result of each is
    # compared with the mean of the long run's snapshots from iteration 6,100 on (hottest band, per rack).
    # 'same_path' is the largest difference between the two runs at the snapshots they share: the solver is
    # deterministic, so it should be zero and the long run is the continuation of the published one.
    late, labels = {}, {"air7p5": "7.5 m³/s", "air8p5": "8.5 m³/s", "air10": "10 m³/s", "ai29": "28.6 kW", "baseline": "baseline"}
    import post                                                  # the project's own error model
    for d in sorted((ROOM / "runs").glob("*_long")):
        short = d.name[:-5]
        if (short not in runs or d.name in SKIP or not (d / "result_raw.json").exists() or not (d / "result.json").exists()
                or not (ROOM / "runs" / short / "result_raw.json").exists()):
            continue
        hist = json.load(open(d / "result_raw.json"))["history"]
        later = np.array([h["inlet_hot"] for h in hist if h["iteration"] >= 6100])
        if len(later) < 20:
            continue
        own = {h["iteration"]: h["inlet_hot"] for h in json.load(open(ROOM / "runs" / short / "result_raw.json"))["history"]}
        shared = [np.abs(np.array(h["inlet_hot"]) - np.array(own[h["iteration"]])).max() for h in hist if h["iteration"] in own]
        # like for like: the mean of the published run's own snapshots over its averaged part (each snapshot's
        # hottest band) against the mean of the later snapshots of the long run
        av_short = set(json.load(open(ROOM / "runs" / short / "result_raw.json")).get("averaged_iterations") or [])
        pub = np.array([own[i] for i in sorted(av_short) if i in own])
        pub = pub.mean(axis=0) if len(pub) else RAW[short]["inlet_hot"]
        e = pub - later.mean(axis=0)
        # yardstick from the long run itself: how far a standard window stopped later (6,100 to 8,000) lies from
        # the mean of everything after it (verification/sampling_<run>.json, startup_test)
        trials = ((checks["sampling"].get(d.name) or {}).get("startup_test") or {}).get("trials") or []
        yard = [t["rms"] for t in trials if t["stopped_at"] > 6000]
        i = int(np.abs(e).argmax())
        long_res = json.load(open(d / "result.json"))
        # what sampling alone would give: the error of the published window and of the later stretch, combined
        tail = [h for h in hist if h["iteration"] >= 6100]
        st_tail = post.snapshot_stats(dict(history=tail, averaged_iterations=[h["iteration"] for h in tail]), len(e))
        se_tail = np.array([x["se"] for x in st_tail["inlet_hot"]])
        expected = float(np.sqrt((RAW[short]["hot_se"] ** 2 + se_tail ** 2).mean()))
        rec, allow = long_res["room"]["recommended_c"], long_res["room"]["allowable_c"]
        if runs[short].get("containment") not in (None, "none"):   # contained rooms settle; nothing to compare
            continue
        late[short] = dict(expected_rms=round(expected, 3), ratio=round(float(np.sqrt((e ** 2).mean())) / max(expected, 1e-9), 2),
                           later_rms_median=round(float(np.median(yard)), 3) if yard else None,
                           later_rms_max=round(float(max(yard)), 3) if yard else None, later_windows=len(yard),
                           n_rec_later=int((later.mean(axis=0) > rec).sum()), n_a1_later=int((later.mean(axis=0) > allow).sum()),
                           n_rec_6000=int((pub > rec).sum()), n_a1_6000=int((pub > allow).sum()),
                           contained=bool(runs[short].get("containment") not in (None, "none", "open")),
                           rms=round(float(np.sqrt((e ** 2).mean())), 3), max=round(float(np.abs(e).max()), 3), signed=round(float(e[i]), 3),
                           rack=runs[short]["racks"][i], label=labels.get(short, short), snapshots_later=len(later),
                           same_path=round(float(max(shared)), 3) if shared else None,
                           hottest_6000=round(float(RAW[short]["inlet_hot"].max()), 2), hottest_later=round(float(later.mean(axis=0).max()), 2),
                           hottest_rack_later=runs[short]["racks"][int(later.mean(axis=0).argmax())],
                           n_rec_long=long_res["room"]["racks_above_recommended"], n_a1_long=long_res["room"]["racks_above_allowable"])
    if "baseline" in late:                                       # the baseline's long run is the reference of the run-length study
        checks["default_vs_long"] = late.pop("baseline")
    # a run that the start-up test flags, repeated with more iterations: how far did its result move? A small move
    # means the flag comes from a slow creep that is small in kelvin (the test's unit is the run's own scatter,
    # which is tiny in a room that nearly settles), not from a start-up that was not over.
    flagged_dir = ROOM / "verification" / "flagged_at_6000_iterations"
    repeats = {}
    for f in sorted(flagged_dir.glob("*.json")):
        name = f.stem
        if name not in runs or runs[name]["iterations"] <= 6000:
            continue
        old = {r["rack"]: r["inlet_hot"] for r in json.load(open(f))["racks"]}
        new = json.load(open(ROOM / "runs" / name / "result.json"))
        d = np.array([r["inlet_hot"] - old[r["rack"]] for r in new["racks"]])
        st = new["checks"]["settling"]
        repeats[name] = dict(iterations_before=6000, iterations=runs[name]["iterations"],
                             rms=round(float(np.sqrt((d ** 2).mean())), 3), max=round(float(np.abs(d).max()), 3),
                             rack=new["racks"][int(np.abs(d).argmax())]["rack"],
                             last_block_ratio=st["blocks"][-1]["ratio"], unit_k=st["unit"],
                             last_block_k=round(st["blocks"][-1]["ratio"] * st["unit"], 2), settled=st["settled"])
    if repeats:
        checks["flagged_repeats"] = repeats
    if late:
        worst = max(late, key=lambda k: late[k]["max"])
        checks["late_shift"] = dict(runs=late, n=len(late), rms_min=min(v["rms"] for v in late.values()),
                                    rms_max=max(v["rms"] for v in late.values()), max=late[worst]["max"],
                                    max_rack=late[worst]["rack"], max_run=worst, max_run_label=late[worst]["label"],
                                    expected_min=min(v["expected_rms"] for v in late.values()),
                                    expected_max=max(v["expected_rms"] for v in late.values()),
                                    ratio_max=max(v["ratio"] for v in late.values()),
                                    later_max=max((v["later_rms_max"] for v in late.values() if v["later_rms_max"] is not None), default=None),
                                    within_later=all(v["later_rms_max"] is not None and v["rms"] <= v["later_rms_max"] + 0.005
                                                     for v in late.values()),
                                    counts_same=all(v["n_rec_later"] == v["n_rec_6000"] and v["n_a1_later"] == v["n_a1_6000"]
                                                    for v in late.values()))
    # the record of the run-length correction: every run as first published (1,500 iterations, averaged
    # over iterations 950 to 1,500) against the same case run to the present length
    old_dir, ba = ver / "results_at_1500_iterations", {}
    for f in sorted(old_dir.glob("*.json")) if old_dir.exists() else []:
        if f.stem not in runs or runs[f.stem]["iterations"] <= 1500:
            continue
        o, n = json.load(open(f)), runs[f.stem]
        oh = np.array([r["inlet_hot"] for r in o["racks"]])
        d = oh - RAW[f.stem]["inlet_hot"]
        ba[f.stem] = dict(rms=round(float(np.sqrt(np.mean(d ** 2))), 4), max=round(float(np.abs(d).max()), 4),
                          rack=n["racks"][int(np.abs(d).argmax())], signed=round(float(d[int(np.abs(d).argmax())]), 4),
                          settled=n.get("settled"),
                          old_hottest=round(float(oh.max()), 2), old_hottest_rack=n["racks"][int(oh.argmax())],
                          old_n_rec=o["room"]["racks_above_recommended"], old_n_a1=o["room"]["racks_above_allowable"],
                          old_rci=o["room"].get("rci_hi"), contained=n["containment"] != "none")
    if ba:
        scen = {r["run"] for k in ("power", "airflow", "fixes", "liquid") for r in studies.get(k, {}).get("rows", [])}
        open_runs = {k: v for k, v in ba.items() if not v["contained"] and k in scen}
        other = {k: v for k, v in ba.items() if k not in scen}
        worst = max(open_runs, key=lambda k: open_runs[k]["max"]) if open_runs else None
        checks["before_after"] = dict(
            runs=ba, n=len(ba), n_open=len(open_runs),
            open_rms_min=min((v["rms"] for v in open_runs.values()), default=None),
            open_rms_max=max((v["rms"] for v in open_runs.values()), default=None),
            open_rms_median=round(float(np.median([v["rms"] for v in open_runs.values()])), 2) if open_runs else None,
            worst_run=worst, worst=open_runs.get(worst),
            contained_rms_max=max((v["rms"] for v in ba.values() if v["contained"]), default=None),
            open_max_other=max((v["max"] for k, v in open_runs.items() if k != "baseline"), default=None),
            n_scen=len([k for k in ba if k in scen]), n_other=len(other) or None,
            other_rms_max=max((v["rms"] for v in other.values()), default=None),
            other_max=max((v["max"] for v in other.values()), default=None),
            other_worst=max(other, key=lambda k: other[k]["max"]) if other else None,
            scen_counts_changed=len([k for k, v in ba.items() if k in scen and (v["old_n_rec"] != runs[k]["n_rec"] or v["old_n_a1"] != runs[k]["n_a1"])]),
            counts_changed=len([k for k, v in ba.items() if v["old_n_rec"] != runs[k]["n_rec"] or v["old_n_a1"] != runs[k]["n_a1"]]),
            counts_changed_runs=sorted(k for k, v in ba.items() if v["old_n_rec"] != runs[k]["n_rec"] or v["old_n_a1"] != runs[k]["n_a1"]))
    if "baseline" in runs:
        b = runs["baseline"]
        checks["standard"] = dict(iterations=b["iterations"], snapshots=b["snapshots"], avg_from=b["avg_from"],
                                  avg_to=b["avg_to"], n_eff=b["n_eff"], tau=b["tau"])
    # the start-up test of every run: which were averaged after the start-up had ended
    checks["settled"] = {v["run"]: v["settled"] for v in runs.values()}
    checks["not_settled"] = sorted(k for k, v in checks["settled"].items() if v is False)
    checks["no_startup_test"] = sorted(k for k, v in checks["settled"].items() if v is None)
    checks["iterations_by_run"] = {v["run"]: v["iterations"] for v in runs.values()}
    tested = [k for k, v in checks["settled"].items() if v is not None]
    checks["startup_summary"] = dict(tested=len(tested), passed=sum(1 for k in tested if checks["settled"][k]),
                                     runs=len(runs), flagged_n=len(checks["not_settled"]) or None)
    # the spread of the headline numbers over the inputs that have no single correct value (baseline room, same mesh)
    sens = sorted({r["run"] for k in ("turbulence", "fan", "prandtl", "relaxation") for r in studies.get(k, {}).get("rows", [])
                   if r["run"] in runs})
    # only once all of them are at the present run length; runs that did not pass the start-up test are named
    if sens and all(checks["settled"][k] is not None and (runs[k]["iterations"] or 0) >= 6000 for k in sens):
        checks["sens_range"] = dict(
            runs=sens,
            hottest_min=round(min(runs[k]["hottest"] for k in sens), 2), hottest_max=round(max(runs[k]["hottest"] for k in sens), 2),
            n_rec_min=min(runs[k]["n_rec"] for k in sens), n_rec_max=max(runs[k]["n_rec"] for k in sens),
            n_a1_min=min(runs[k]["n_a1"] for k in sens), n_a1_max=max(runs[k]["n_a1"] for k in sens),
            hottest_racks=sorted({runs[k]["hottest_rack"] for k in sens}),
            flagged=[k for k in sens if checks["settled"][k] is False] or None)
    v1 = ver / "v1_mesh_study.csv"

    gulf = json.load(open(GULF / "gulf_free_cooling.json")) if (GULF / "gulf_free_cooling.json").exists() else None
    study = dict(runs=runs, studies=studies, diffs=diffs, checks=checks, gulf=gulf, v1_mesh_study=v1.exists(), aau=read_aau())
    (data / "study.json").write_text(json.dumps(study))

    print(f"  scenes: {len(index)}   runs in study.json: {len(runs)}   studies: {', '.join(studies)}")
    print(f"  checks: {checks}")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Collect the run results into viewer/data and viewer/img.")
    ap.add_argument("--partial", action="store_true", help="rebuild even if some runs shown on the page are missing (they are left out)")
    main(partial=ap.parse_args().partial)
