"""Sample the solved Aalborg room at the sensor positions and compare with the measured steady-window means.

Writes runs/<name>/result.json, comparison.csv, result.vtu (averaged T, U, k), post_cache.json (sensor-cell
histories and heat balance, so the comparison can be redone after the raw output is deleted) and figures/.
Sensors used to set boundary values (fan-coil supply faces and the two discharge anemometers) and the two
return-face sensors (they enter the airflow closure) are reported in a separate boundary check and left out of
every score.
"""
import copy
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "01_hot_cold_aisle"))
import post as step1_post                    # noqa: E402  (residual parser, snapshot statistics, patch reader)
import aau_case                               # noqa: E402

BC_ROLES = {"fancoil_supply", "fancoil_supply_jet"}     # set boundary values
CLOSURE_ROLES = {"fancoil_return"}                       # enter the airflow closure (measured return - supply)
GROUPS = {
    "rack_front_inlet": "rack fronts (PT100)",
    "rack_rear_outlet": "rack rears (PT100)",
    "room_vertical_profile_behind_racks": "pole behind the racks (PT100)",
    "rear_zone_below_fancoil_intake": "anemometers behind the racks",
    "room_vertical_profile_in_front_of_racks": "anemometer pole in front of the racks",
}
POLES = ("room_vertical_profile_behind_racks", "room_vertical_profile_in_front_of_racks")
PT100_SETUP_K = 0.21   # stated set-up uncertainty of the PT100 sensors (paper)
# Alternative sensor heights (DWG z): the paper's Fig. 7c/7d plot the gradient pole and the front velocity pole in
# plain channel/port order, which differs from the dataset's labelled images (used as the primary map).
ALT_Z = {"velocity 8": 0.45, "velocity 9": 0.58, "velocity 10": 0.81, "velocity 11": 1.12, "velocity 16": 1.56,
         "Temperature mod 4 ch 4": 1.84, "Temperature mod 4 ch 5": 2.30}


def sensors():
    with open(HERE / "data" / "sensors.csv", newline="") as f:
        return list(csv.DictReader(f))


def kind(role):
    return "bc_input" if role in BC_ROLES else "closure_input" if role in CLOSURE_ROLES else "validation"


def sample_point(s, p, z=None):
    """Model point for a sensor: points on a cabinet or fan-coil face move to just outside the model face."""
    NUDGE = float((p.get("post") or {}).get("nudge", 0.01))
    x, y, z = float(s["x_m"]), float(s["y_m"]), float(s["z_m"] if z is None else z)
    role = s["role"]
    if role == "rack_front_inlet":
        cab = next(c for c in p["cabinets"].values() if c[1] <= y <= c[4])
        return (cab[3] + NUDGE, y, z)
    if role == "rack_rear_outlet":
        cab = next(c for c in p["cabinets"].values() if c[1] <= y <= c[4])
        return (cab[0] - NUDGE, y, z)
    if role == "fancoil_supply":
        u = next(b["box"] for b in p["fan_coils"]["units"].values() if b["box"][1] <= y <= b["box"][4])
        return (u[3] + NUDGE, y, z)
    if role == "fancoil_return":
        u = next(b["box"] for b in p["fan_coils"]["units"].values() if b["box"][1] <= y <= b["box"][4])
        return (u[0] - NUDGE, y, z)
    return (x, y, z)


def load(case, n_avg, pts):
    """Read every saved state. Return the mesh, the window-averaged T (C), U, k and, for every probe point, the
    cell values at each saved state."""
    reader = pv.OpenFOAMReader(str(case / "case.foam"))
    times = [t for t in reader.time_values if t > 0]
    if not times:
        raise SystemExit(f"No solver output in {case}")
    avg_times = times[-n_avg:]
    acc = {}
    mesh, cid = None, None
    series = dict(iteration=[], T=[], U=[], k=[])
    for t in times:
        reader.set_active_time_value(t)
        m = reader.read()["internalMesh"]
        if mesh is None:
            mesh = m
            cid = np.asarray(mesh.find_containing_cell(np.asarray(pts, dtype=float)))
            if (cid < 0).any():
                raise SystemExit(f"probe points outside the fluid mesh: {np.asarray(pts)[cid < 0].tolist()}")
        T = np.asarray(m.cell_data["T"], dtype=float) - 273.15
        U = np.asarray(m.cell_data["U"], dtype=float)
        k = np.asarray(m.cell_data["k"], dtype=float)
        series["iteration"].append(int(t))
        series["T"].append(T[cid]); series["U"].append(U[cid]); series["k"].append(k[cid])
        if t in avg_times:
            for name, a in (("T", T), ("U", U), ("k", k)):
                acc[name] = acc.get(name, 0) + a / len(avg_times)
    series = {k: np.asarray(v) for k, v in series.items()}
    return mesh, acc, series, cid, [int(t) for t in avg_times]


def _n_faces(case, patch):
    txt = (case / "constant" / "polyMesh" / "boundary").read_text()
    m = re.search(r"\n\s*" + re.escape(patch) + r"\s*\n\s*\{[^}]*?nFaces\s+(\d+);", txt)
    if not m:
        raise SystemExit(f"patch {patch} not in the boundary file")
    return int(m.group(1))


def _patch(case, tdir, field, patch):
    v = np.asarray(step1_post._patch_values(tdir / field, patch), dtype=float)
    n = _n_faces(case, patch)
    if v.ndim == 1 and v.size == 1 and n > 1:
        v = np.full(n, v[0])          # OpenFOAM writes 'uniform' when all faces are equal
    if v.shape[0] != n:
        raise SystemExit(f"{field} on {patch}: {v.shape[0]} values for {n} faces")
    return v


def heat_balance_at(case, L, t):
    """Heat carried out of the room by the air at time t (W): fan coils (enthalpy out minus in) and the door gap."""
    out = {}
    tdir = case / f"{t:g}"
    for f in L["fcus"]:
        ps = _patch(case, tdir, "phi", f"{f['name']}_supply")
        pr = _patch(case, tdir, "phi", f"{f['name']}_return")
        tr = _patch(case, tdir, "T", f"{f['name']}_return") - 273.15
        m_in, m_out = float(-ps.sum()), float(pr.sum())
        t_ret = float((pr * tr).sum() / m_out)
        out[f["name"]] = dict(m_in=m_in, m_out=m_out, t_return_flux_mean=t_ret,
                              heat_W=aau_case.CP * (m_out * t_ret - m_in * f["t_supply"]))
    po = _patch(case, tdir, "phi", "opening")
    to = _patch(case, tdir, "T", "opening") - 273.15
    out["opening"] = dict(net_kg_s=float(po.sum()), exchange_kg_s=float(np.abs(po).sum() / 2),
                          heat_W=float(aau_case.CP * (po * to).sum()))
    return out


def heat_balance(case, L, times):
    """Window average of heat_balance_at, with the residual against the IT heat."""
    rows = [heat_balance_at(case, L, t) for t in times]
    avg = {}
    for key in rows[0]:
        avg[key] = {k: round(float(np.mean([r[key][k] for r in rows])), 5) for k in rows[0][key]}
    total = sum(v["heat_W"] for v in avg.values())
    avg["total_heat_W"] = round(total, 1)
    avg["it_power_W"] = round(L["power"], 1)
    avg["residual_W"] = round(L["power"] - total, 1)
    avg["residual_fraction"] = round((L["power"] - total) / L["power"], 4)
    avg["supply_mass_error"] = max(abs(avg[f["name"]]["m_in"] / f["mdot"] - 1) for f in L["fcus"])
    avg["snapshots"] = len(times)
    return avg


def stats(diffs):
    d = np.asarray(diffs, dtype=float)
    if d.size == 0:
        return dict(n=0, mae=None, bias=None, rmse=None, max_abs=None)
    return dict(n=int(d.size), mae=round(float(np.abs(d).mean()), 3), bias=round(float(d.mean()), 3),
                rmse=round(float(np.sqrt((d ** 2).mean())), 3), max_abs=round(float(np.abs(d).max()), 3))


def _physics_hash(p, drop_period=False):
    q = copy.deepcopy(p)
    for k in ("name", "provenance"):
        q.pop(k, None)
    q.get("solver", {}).pop("cores", None)
    if drop_period:
        q.pop("period", None)
    return hashlib.sha256(json.dumps(q, sort_keys=True).encode()).hexdigest()


def make_results(p, case):
    case = Path(case)
    L = aau_case.layout(p)
    meas = L["measured"]["channels"]
    n_avg = int(p["solver"].get("snapshots", 40))
    sens = sensors()
    pts = [sample_point(s, p) for s in sens]
    # the two poles again under the paper's plain channel/port order (sensors not in ALT_Z keep their height)
    alt_idx = [i for i, s in enumerate(sens) if s["role"] in POLES]
    alt_pts = [sample_point(sens[i], p, ALT_Z.get(sens[i]["csv_column"])) for i in alt_idx]
    cache_file = case / "post_cache.json"
    raw = (case / "constant" / "polyMesh" / "owner").exists()
    if raw:
        mesh, avg, series, cid, av_iters = load(case, n_avg, pts + alt_pts)
        balance = heat_balance(case, L, av_iters)
        cache_file.write_text(json.dumps(dict(
            iterations=series["iteration"].tolist(), averaged_iterations=av_iters, cells=cid.tolist(),
            T=np.round(series["T"], 5).tolist(), U=np.round(series["U"], 6).tolist(), k=np.round(series["k"], 7).tolist(),
            heat_balance=balance)))
    elif cache_file.exists() and (case / "result.vtu").exists():
        c = json.loads(cache_file.read_text())
        mesh = pv.read(case / "result.vtu")
        avg = {k: np.asarray(mesh.cell_data[k], dtype=float) for k in ("T", "U", "k")}
        series = dict(iteration=np.asarray(c["iterations"]), T=np.asarray(c["T"]), U=np.asarray(c["U"]), k=np.asarray(c["k"]))
        cid, av_iters, balance = np.asarray(c["cells"]), c["averaged_iterations"], c["heat_balance"]
        if len(cid) != len(pts) + len(alt_pts) or (np.asarray(mesh.find_containing_cell(np.asarray(pts + alt_pts))) != cid).any():
            raise SystemExit("post_cache.json does not match the current sensor points: re-solve or keep the raw data")
        print("  (raw output gone: using result.vtu and post_cache.json)")
    else:
        raise SystemExit(f"No solver output and no cache in {case}")
    win = np.isin(series["iteration"], av_iters)
    n_main = len(pts)
    T_hist, U_hist, k_hist = series["T"][:, :n_main], series["U"][:, :n_main], series["k"][:, :n_main]
    S_hist = np.linalg.norm(U_hist, axis=2)

    rows = []
    for i, s in enumerate(sens):
        mv = meas[s["csv_column"]]
        kd = kind(s["role"])
        if s["quantity"] == "T":
            model = float(T_hist[win, i].mean())
            extra = mean_speed = None
        else:
            model = float(np.linalg.norm(U_hist[win, i].mean(axis=0)))                   # |mean U|, as result.vtu
            mean_speed = float(S_hist[win, i].mean())                                    # mean |U|: diagnostic
            extra = float(np.sqrt(model ** 2 + 2 * k_hist[win, i].mean()))               # upper estimate incl. turbulence
        rows.append(dict(
            id=s["id"], name=s["name"], quantity=s["quantity"], role=s["role"], kind=kd,
            used_for_bc=kd != "validation", point=[round(float(v), 3) for v in pts[i]],
            measured=mv["mean"], measured_std=mv["std"], measured_std_10min=mv["std_10min_means"],
            model=round(model, 3), model_speed_with_k=None if extra is None else round(extra, 3),
            model_mean_speed=None if mean_speed is None else round(mean_speed, 3),
            diff=round(model - mv["mean"], 3),
        ))
    val = [r for r in rows if r["kind"] == "validation"]

    # ---- scores ------------------------------------------------------------------------------------
    scores = {}
    for role, label in GROUPS.items():
        d = [r["diff"] for r in val if r["role"] == role]
        if d:
            scores[role] = dict(label=label, **stats(d))
        dk = [r["model_speed_with_k"] - r["measured"] for r in val if r["role"] == role and r["quantity"] == "U"]
        if dk:
            scores[role + "_with_k"] = dict(label=label + ", model sqrt(|U|^2 + 2k)", **stats(dk))
    t_val = [r["diff"] for r in val if r["quantity"] == "T"]
    u_val = [r["diff"] for r in val if r["quantity"] == "U"]
    scores["all_temperatures"] = dict(label="all validation PT100 (fronts, rears, pole)", **stats(t_val))
    scores["all_temperatures_without_R1"] = dict(label="all validation PT100 except the empty rack 1",
                                                 **stats([r["diff"] for r in val if r["quantity"] == "T"
                                                          and not r["name"].startswith("Rack1")]))
    scores["all_speeds"] = dict(label="all validation anemometers", **stats(u_val))
    scores["all_speeds_with_k"] = dict(label="all validation anemometers, model sqrt(|U|^2 + 2k)",
                                       **stats([r["model_speed_with_k"] - r["measured"] for r in val if r["quantity"] == "U"]))
    # the paper's comparison: one mean inlet temperature per rack (racks 2-6; rack 5 has four front sensors)
    rack_rows = {}
    for r in val:
        if r["role"] == "rack_front_inlet":
            cab = r["name"].split()[0].replace("Rack", "R")
            rack_rows.setdefault(cab, []).append(r)
    racks = {}
    for cab, rr in sorted(rack_rows.items()):
        racks[cab] = dict(measured=round(float(np.mean([r["measured"] for r in rr])), 3),
                          model=round(float(np.mean([r["model"] for r in rr])), 3), sensors=len(rr))
        racks[cab]["diff"] = round(racks[cab]["model"] - racks[cab]["measured"], 3)
    scores["rack_inlet_means_R2_R6"] = dict(label="mean inlet per rack, racks 2-6 (the paper's metric)",
                                            **stats([racks[c]["diff"] for c in ("R2", "R3", "R4", "R5", "R6")]))

    # ---- the two poles under the paper's sensor order ------------------------------------------------------
    alt = {}
    for j, i in enumerate(alt_idx):
        s = sens[i]
        col = n_main + j
        if s["quantity"] == "T":
            v = float(series["T"][win, col].mean())
        else:
            v = float(np.linalg.norm(series["U"][win, col].mean(axis=0)))
        alt.setdefault(s["role"], []).append(v - meas[s["csv_column"]]["mean"])
    scores["alternative_sensor_order"] = {k: dict(label=GROUPS[k] + ", paper's sensor order", **stats(v))
                                          for k, v in alt.items()}

    # ---- face-averaged inlet temperature per rack (first cell layer in front of the server heights) -----------
    cc = mesh.cell_centers().points
    dx = float(p["mesh"]["cell_size"])
    vols = mesh.compute_cell_sizes(length=False, area=False)["Volume"]
    for cab, b in p["cabinets"].items():
        if cab not in racks:
            continue
        first = (cc[:, 0] > b[3]) & (cc[:, 0] < b[3] + dx) & (cc[:, 1] > b[1]) & (cc[:, 1] < b[4])
        on_server = np.zeros(len(cc), dtype=bool)
        for sv in L["servers"]:
            if sv["cabinet"] == cab:
                on_server |= (cc[:, 2] > sv["box"][2]) & (cc[:, 2] < sv["box"][5])
        band = first & (cc[:, 2] > 0.175) & (cc[:, 2] < 1.95)
        sel = first & on_server
        # rack 1 has no servers: no face mean
        racks[cab]["model_face_mean"] = (round(float((avg["T"][sel] * vols[sel]).sum() / vols[sel].sum()), 3)
                                         if sel.any() else None)
        racks[cab]["model_band_mean"] = round(float((avg["T"][band] * vols[band]).sum() / vols[band].sum()), 3)
    scores["rack_inlet_face_means_R2_R6"] = dict(
        label="mean over the server fronts of each rack (first cell layer), racks 2-6",
        **stats([racks[c]["model_face_mean"] - racks[c]["measured"] for c in ("R2", "R3", "R4", "R5", "R6")]))
    scores["rack_inlet_band_means_R2_R6"] = dict(
        label="mean over the front band z 0.175-1.95 of each rack, racks 2-6 (secondary)",
        **stats([racks[c]["model_band_mean"] - racks[c]["measured"] for c in ("R2", "R3", "R4", "R5", "R6")]))

    # ---- convergence: settling test and sampling error on the validation sensors ---------------------------
    vi = [i for i, r in enumerate(rows) if r["kind"] == "validation"]
    ti = [i for i in vi if rows[i]["quantity"] == "T"]
    ui = [i for i in vi if rows[i]["quantity"] == "U"]
    its = [int(x) for x in series["iteration"]]
    shim = dict(averaged_iterations=av_iters, history=[
        dict(iteration=it, inlet_hot=[round(float(x), 3) for x in T_hist[n, ti]],
             inlet_mean=[round(float(x), 3) for x in T_hist[n, ti]]) for n, it in enumerate(its)])
    settle = step1_post.settling(shim)
    se_T = step1_post.snapshot_stats(shim, len(ti))
    shim_u = dict(averaged_iterations=av_iters, history=[
        dict(iteration=it, inlet_hot=[round(float(x), 3) for x in S_hist[n, ui]],
             inlet_mean=[round(float(x), 3) for x in S_hist[n, ui]]) for n, it in enumerate(its)])
    se_U = step1_post.snapshot_stats(shim_u, len(ui))
    for j, i in enumerate(ti):
        rows[i]["model_se"] = se_T["inlet_hot"][j]["se"]
    for j, i in enumerate(ui):
        rows[i]["model_se"] = se_U["inlet_hot"][j]["se"]
    for j, i in enumerate(ui):
        # direction wander: mean |U| above |mean U| by more than 2 sampling errors
        rows[i]["direction_wander"] = bool(rows[i]["model_mean_speed"] - rows[i]["model"] > 2 * max(rows[i]["model_se"], 1e-3))
    half = len(av_iters) // 2
    win_T = T_hist[win][:, ti]
    drift = float(np.abs(win_T[half:].mean(axis=0) - win_T[:half].mean(axis=0)).max())

    res = step1_post._residual_history(case / "log.solver") if (case / "log.solver").exists() else {}
    if not res and (case / "result.json").exists():
        res = {k: [v] for k, v in json.loads((case / "result.json").read_text())["convergence"]["final_residuals"].items()}

    # boundary check: the inputs, model against measured (never scored)
    bc_check = dict(sensors=[dict(name=r["name"], kind=r["kind"], quantity=r["quantity"], measured=r["measured"],
                                  model=r["model"], diff=r["diff"]) for r in rows if r["kind"] != "validation"],
                    fan_coils=[dict(name=f["name"], q_m3s=round(f["q"], 4), slot_area_m2=round(f["a_slot"], 4),
                                    slot_speed=round(f["u_slot"], 3), measured_discharge_speed=round(f["u_measured"], 3),
                                    momentum_N=round(f["momentum_N"], 4), momentum_target_N=round(f["momentum_target_N"], 4),
                                    anemometer_in_slot=f["anemometer_in_slot"],
                                    instruments_in_slot=f.get("instruments_in_slot")) for f in L["fcus"]])

    result = dict(
        name=p["name"], period=p["period"], window=L["measured"]["window"], cells=int(mesh.n_cells),
        it_power_W=round(L["power"], 1), power_source=L["power_source"],
        fan_coils=[{k: (round(v, 4) if isinstance(v, float) else v) for k, v in f.items() if k != "box"} for f in L["fcus"]],
        scores=scores, noise=dict(pt100_setup_K=PT100_SETUP_K, note="per-sensor 10-min std is in sensors[].measured_std_10min"),
        racks=racks, sensors=rows, bc_check=bc_check, heat_balance=balance,
        convergence=dict(averaged_iterations=[av_iters[0], av_iters[-1]], snapshots=len(av_iters), settling=settle,
                         sampling_T=dict(max_se=max(x["se"] for x in se_T["inlet_hot"]),
                                         **{k[len("inlet_hot_"):]: v for k, v in se_T.items() if k.startswith("inlet_hot_")}),
                         sampling_U=dict(max_se=max(x["se"] for x in se_U["inlet_hot"]),
                                         **{k[len("inlet_hot_"):]: v for k, v in se_U.items() if k.startswith("inlet_hot_")}),
                         max_half_window_change_T=round(drift, 3),
                         final_residuals={k: v[-1] for k, v in res.items()}),
        history=dict(iterations=its,
                     rack_front_mean=[round(float(T_hist[n, [i for i in ti if rows[i]['role'] == 'rack_front_inlet']].mean()), 3)
                                      for n in range(len(its))]),
    )
    paper = json.loads((HERE / "data" / "paper_fig7b_digitised.json").read_text())
    result["paper_fig7b"] = paper
    files = [HERE / n for n in ("aau_case.py", "aau_post.py", "run_aau.py", "make_inputs.py", "data/sensors.csv",
                                f"data/measured_{p['period']}.json", "data/paper_fig7b_digitised.json")]
    files += [HERE.parent / "01_hot_cold_aisle" / n for n in ("foamcase.py", "post.py", "run.py")]
    prov = p.get("provenance") or {}
    fc = p["fan_coils"]
    result["inputs"] = dict(
        fan_coils=fc.get("airflow"), supply_temperature=fc.get("supply_temperature"),
        airflow_scale=fc.get("airflow_scale", 1.0), discharge=fc.get("discharge", "slot"),
        jet_speed=fc.get("jet_speed", "momentum"), power_per=p["servers"].get("power_per", "entry"),
        heated_depth=p["servers"].get("heated_depth"), blank_empty_fronts=bool(p.get("blank_empty_fronts", False)),
        turbulence_model=p["solver"].get("turbulence_model", "kEpsilon"),
        cell_size=p["mesh"]["cell_size"], iterations=p["solver"]["iterations"],
        scored_mesh=float(p["mesh"]["cell_size"]) <= 0.05 + 1e-9,
        params_file=prov.get("params_file"), params_file_sha256=prov.get("params_file_sha256"),
        overrides=prov.get("overrides", []),
        physics_sha256=_physics_hash(p), physics_sha256_without_period=_physics_hash(p, drop_period=True),
        file_sha256={str(f.relative_to(HERE.parent)): hashlib.sha256(f.read_bytes()).hexdigest() for f in files})
    (case / "result.json").write_text(json.dumps(result, indent=1))
    with open(case / "comparison.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "name", "quantity", "role", "kind", "x", "y", "z", "measured", "measured_std_10min",
                    "model", "model_se", "model_minus_measured", "model_speed_with_k", "model_mean_speed"])
        for r in rows:
            w.writerow([r["id"], r["name"], r["quantity"], r["role"], r["kind"], *r["point"], r["measured"],
                        r["measured_std_10min"], r["model"], r.get("model_se", ""), r["diff"],
                        "" if r["model_speed_with_k"] is None else r["model_speed_with_k"],
                        "" if r["model_mean_speed"] is None else r["model_mean_speed"]])

    # averaged fields for figures
    if raw:
        small = pv.UnstructuredGrid(mesh.cells, mesh.celltypes, np.asarray(mesh.points, dtype=np.float32))
        small.cell_data["T"] = avg["T"].astype(np.float32)
        small.cell_data["U"] = avg["U"].astype(np.float32)
        small.cell_data["k"] = avg["k"].astype(np.float32)
        small.save(case / "result.vtu")
    else:
        small = mesh
    figures(case, result, small, p)
    s = scores
    fp, mt = s["room_vertical_profile_in_front_of_racks"], s["rear_zone_below_fancoil_intake"]
    print(f"  rack inlet means (racks 2-6): MAE {s['rack_inlet_means_R2_R6']['mae']:.2f} K, bias {s['rack_inlet_means_R2_R6']['bias']:+.2f} K")
    print(f"  all validation PT100 ({s['all_temperatures']['n']}): MAE {s['all_temperatures']['mae']:.2f} K, "
          f"bias {s['all_temperatures']['bias']:+.2f} K; anemometers ({s['all_speeds']['n']}): "
          f"MAE {s['all_speeds']['mae']:.2f} m/s, bias {s['all_speeds']['bias']:+.2f} m/s")
    print(f"  anemometer pole in front of the racks: bias {fp['bias']:+.2f} m/s; behind the racks: bias {mt['bias']:+.2f} m/s")
    for f in bc_check["fan_coils"]:
        jet = next(r for r in bc_check["sensors"] if r["quantity"] == "U" and r["name"].lower().endswith(f["name"]))
        print(f"  input check {f['name']}: discharge anemometer model {jet['model']:.2f} vs measured {jet['measured']:.2f} m/s "
              f"(slot speed {f['slot_speed']:.2f})")
    print(f"  heat out {balance['total_heat_W']:.0f} W vs IT {L['power']:.0f} W (residual {100 * balance['residual_fraction']:+.1f} %); "
          f"settled: {None if settle is None else settle['settled']}; half-window change {drift:.2f} K")
    return result


def figures(case, result, grid, p):
    out = case / "figures"
    out.mkdir(exist_ok=True)
    rows = [r for r in result["sensors"] if r["kind"] == "validation"]
    colours = {"rack_front_inlet": "#4ea1ff", "rack_rear_outlet": "#ff7b54", "room_vertical_profile_behind_racks": "#7ee787"}
    fig, ax = plt.subplots(1, 2, figsize=(11, 5))
    for role, c in colours.items():
        rr = [r for r in rows if r["role"] == role]
        ax[0].scatter([r["measured"] for r in rr], [r["model"] for r in rr], s=18, color=c, label=GROUPS[role])
    lo = min(min(r["measured"], r["model"]) for r in rows if r["quantity"] == "T") - 0.5
    hi = max(max(r["measured"], r["model"]) for r in rows if r["quantity"] == "T") + 0.5
    inp = [r for r in result["sensors"] if r["kind"] != "validation" and r["quantity"] == "T"]
    ax[0].scatter([r["measured"] for r in inp], [r["model"] for r in inp], s=18, facecolors="none", edgecolors="#999",
                  label="inputs (not scored)")
    ax[0].plot([lo, hi], [lo, hi], color="#888", lw=1)
    ax[0].set_xlabel("measured, C"); ax[0].set_ylabel("model, C"); ax[0].legend(fontsize=8)
    ax[0].set_title(f"Temperatures, {result['period']}")
    uu = [r for r in rows if r["quantity"] == "U"]
    ax[1].scatter([r["measured"] for r in uu], [r["model"] for r in uu], s=18, color="#e3a008", label="speed |U|")
    ax[1].scatter([r["measured"] for r in uu], [r["model_speed_with_k"] for r in uu], s=12, color="#e3a008",
                  marker="x", label="sqrt(|U|^2 + 2k)")
    ax[1].plot([0, 3], [0, 3], color="#888", lw=1)
    ax[1].set_xlabel("measured, m/s"); ax[1].set_ylabel("model, m/s"); ax[1].legend(fontsize=8)
    ax[1].set_title("Air speeds")
    fig.tight_layout()
    fig.savefig(out / "parity.png", dpi=130)
    plt.close(fig)

    from matplotlib.collections import PolyCollection
    sl = grid.slice(normal="z", origin=(0, 0, 1.19))
    faces, polys, i = np.asarray(sl.faces), [], 0
    while i < len(faces):
        n = int(faces[i])
        polys.append(sl.points[faces[i + 1:i + 1 + n], :2])
        i += n + 1
    vals = np.asarray(sl.cell_data["T"])
    fig, ax = plt.subplots(figsize=(6, 7.5))
    sc = PolyCollection(polys, array=vals, cmap="inferno", edgecolors="none")
    sc.set_clim(float(np.percentile(vals, 1)), float(np.percentile(vals, 99)))
    ax.add_collection(sc)
    ax.set_xlim(0.05, 4.35); ax.set_ylim(0.05, 6.1)
    lk = p["geometry"]["solids"]["lockers"]
    ax.add_patch(plt.Rectangle((lk[0], lk[1]), lk[3] - lk[0], lk[4] - lk[1], fill=True, fc="#333", ec="#aaa", lw=0.6))
    ax.text(0.5 * (lk[0] + lk[3]), 0.5 * (lk[1] + lk[4]), "lockers", color="#ccc", fontsize=7, rotation=90, ha="center", va="center")
    for u in p["fan_coils"]["units"].values():
        b = u["box"]
        ax.add_patch(plt.Rectangle((b[0], b[1]), b[3] - b[0], b[4] - b[1], fill=False, ec="#7fd4ff", lw=0.8, ls="--"))
    for name, c in p["cabinets"].items():
        ax.add_patch(plt.Rectangle((c[0], c[1]), c[3] - c[0], c[4] - c[1], fill=False, ec="w", lw=0.8))
        ax.text(c[3] + 0.05, 0.5 * (c[1] + c[4]), name, color="w", fontsize=8, va="center")
    ax.set_aspect("equal"); ax.set_xlabel("x, m"); ax.set_ylabel("y, m")
    ax.set_title(f"Air temperature at 1.19 m, {result['period']} (model)")
    plt.colorbar(sc, ax=ax, label="C", shrink=0.7)
    fig.tight_layout()
    fig.savefig(out / "plan_1p19m.png", dpi=130)
    plt.close(fig)
