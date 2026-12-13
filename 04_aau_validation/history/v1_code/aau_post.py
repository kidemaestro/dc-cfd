"""Sample the solved Aalborg room at the sensor positions and compare with the measured steady-window means.

Writes runs/<name>/result.json, comparison.csv, result.vtu (averaged T, U, k) and figures/.
Sensors used to set boundary values (fan-coil supply faces and the two discharge anemometers) are listed but
left out of every score.
"""
import csv
import hashlib
import json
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

BC_ROLES = {"fancoil_supply", "fancoil_supply_jet"}
GROUPS = {
    "rack_front_inlet": "rack fronts (PT100)",
    "rack_rear_outlet": "rack rears (PT100)",
    "room_vertical_profile_behind_racks": "pole behind the racks (PT100)",
    "fancoil_return": "fan-coil return faces (PT100, check only)",
    "rear_zone_below_fancoil_intake": "anemometers behind the racks",
    "room_vertical_profile_in_front_of_racks": "anemometer pole in front of the racks",
}
NUDGE = 0.01      # m: sensors on a face are read in the first cell outside it
# Alternative sensor heights (DWG z): the paper's Fig. 7c/7d plot the gradient pole and the front velocity pole in
# plain channel/port order, which differs from the dataset's labelled images (used as the primary map).
ALT_Z = {"velocity 8": 0.45, "velocity 9": 0.58, "velocity 10": 0.81, "velocity 11": 1.12, "velocity 16": 1.56,
         "Temperature mod 4 ch 4": 1.84, "Temperature mod 4 ch 5": 2.30}


def sensors():
    with open(HERE / "data" / "sensors.csv", newline="") as f:
        return list(csv.DictReader(f))


def sample_point(s, p):
    """Model point for a sensor: points on a cabinet or fan-coil face move to just outside the model face."""
    x, y, z = float(s["x_m"]), float(s["y_m"]), float(s["z_m"])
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


def load(case, n_avg):
    reader = pv.OpenFOAMReader(str(case / "case.foam"))
    times = [t for t in reader.time_values if t > 0]
    if not times:
        raise SystemExit(f"No solver output in {case}")
    avg_times = times[-n_avg:]
    acc, hist = {}, []
    mesh = None
    for t in times:
        reader.set_active_time_value(t)
        m = reader.read()["internalMesh"]
        if mesh is None:
            mesh = m
        T = np.asarray(m.cell_data["T"], dtype=float) - 273.15
        U = np.asarray(m.cell_data["U"], dtype=float)
        k = np.asarray(m.cell_data["k"], dtype=float)
        hist.append((int(t), T, U, k))
        if t in avg_times:
            for name, a in (("T", T), ("U", U), ("k", k)):
                acc[name] = acc.get(name, 0) + a / len(avg_times)
    return mesh, acc, hist, [int(t) for t in avg_times]


def heat_balance(case, L, t):
    """Heat taken out by the fan coils at time t, from the face fluxes (W), and the mass balance."""
    out = {}
    tdir = case / f"{t:g}"
    for f in L["fcus"]:
        ps = step1_post._patch_values(tdir / "phi", f"{f['name']}_supply")
        pr = step1_post._patch_values(tdir / "phi", f"{f['name']}_return")
        tr = step1_post._patch_values(tdir / "T", f"{f['name']}_return") - 273.15
        if tr.size == 1:
            tr = np.full(pr.size, tr[0])
        m_out = float(pr.sum())
        t_ret = float((pr * tr).sum() / m_out)
        out[f["name"]] = dict(m_in=round(float(-ps.sum()), 5), m_out=round(m_out, 5), t_return_flux_mean=round(t_ret, 3),
                              heat_W=round(aau_case.CP * m_out * (t_ret - f["t_supply"]), 1))
    po = step1_post._patch_values(tdir / "phi", "opening")
    out["opening_net_kg_s"] = round(float(po.sum()), 6)
    out["total_heat_W"] = round(sum(v["heat_W"] for k, v in out.items() if isinstance(v, dict)), 1)
    return out


def stats(diffs):
    d = np.asarray(diffs, dtype=float)
    return dict(n=int(d.size), mae=round(float(np.abs(d).mean()), 3), bias=round(float(d.mean()), 3),
                rmse=round(float(np.sqrt((d ** 2).mean())), 3), max_abs=round(float(np.abs(d).max()), 3))


def make_results(p, case):
    case = Path(case)
    L = aau_case.layout(p)
    meas = L["measured"]["channels"]
    n_avg = int(p["solver"].get("snapshots", 40))
    mesh, avg, hist, av_iters = load(case, n_avg)
    sens = sensors()
    pts = np.array([sample_point(s, p) for s in sens])
    cid = mesh.find_containing_cell(pts)
    missing = [s["id"] for s, c in zip(sens, cid) if c < 0]
    if missing:
        raise SystemExit(f"sensors outside the fluid mesh: {missing}")

    rows = []
    T_hist = np.array([h[1][cid] for h in hist])            # snapshots x sensors
    S_hist = np.array([np.linalg.norm(h[2][cid], axis=1) for h in hist])
    for i, s in enumerate(sens):
        mv = meas[s["csv_column"]]
        if s["quantity"] == "T":
            model = float(avg["T"][cid[i]])
            extra = None
        else:
            spd = float(np.linalg.norm(avg["U"][cid[i]]))
            model = spd
            extra = float(np.sqrt(spd ** 2 + 2 * avg["k"][cid[i]]))   # upper estimate incl. turbulent fluctuations
        rows.append(dict(
            id=s["id"], name=s["name"], quantity=s["quantity"], role=s["role"],
            used_for_bc=s["role"] in BC_ROLES, point=[round(float(v), 3) for v in pts[i]],
            measured=mv["mean"], measured_std=mv["std"], measured_std_10min=mv["std_10min_means"],
            model=round(model, 3), model_speed_with_k=None if extra is None else round(extra, 3),
            diff=round(model - mv["mean"], 3),
        ))

    # ---- scores ------------------------------------------------------------------------------------
    scores = {}
    for role, label in GROUPS.items():
        d = [r["diff"] for r in rows if r["role"] == role]
        if d:
            scores[role] = dict(label=label, **stats(d))
    t_val = [r["diff"] for r in rows if r["quantity"] == "T" and not r["used_for_bc"] and r["role"] != "fancoil_return"]
    u_val = [r["diff"] for r in rows if r["quantity"] == "U" and not r["used_for_bc"]]
    scores["all_temperatures"] = dict(label="all validation PT100 (fronts, rears, pole)", **stats(t_val))
    scores["all_speeds"] = dict(label="all validation anemometers", **stats(u_val))
    # the paper's comparison: one mean inlet temperature per rack (racks 2-6; rack 5 has four front sensors)
    rack_rows = {}
    for r in rows:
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
    for i, s in enumerate(sens):
        if s["csv_column"] in ALT_Z:
            q = np.array([[pts[i][0], pts[i][1], ALT_Z[s["csv_column"]]]])
            c = int(mesh.find_containing_cell(q)[0])
            v = float(avg["T"][c]) if s["quantity"] == "T" else float(np.linalg.norm(avg["U"][c]))
            alt.setdefault(s["role"], []).append(v - meas[s["csv_column"]]["mean"])
    scores["alternative_sensor_order"] = {GROUPS[k]: stats(v) for k, v in alt.items()}

    # ---- face-averaged inlet temperature per rack (first cell layer in front of the server heights) -----------
    cc = mesh.cell_centers().points
    dx = float(p["mesh"]["cell_size"])
    for cab, b in p["cabinets"].items():
        sel = (cc[:, 0] > b[3]) & (cc[:, 0] < b[3] + dx) & (cc[:, 1] > b[1]) & (cc[:, 1] < b[4]) \
            & (cc[:, 2] > 0.175) & (cc[:, 2] < 1.95)
        vol = mesh.compute_cell_sizes(length=False, area=False)["Volume"][sel]
        if cab in racks:
            racks[cab]["model_face_mean"] = round(float((avg["T"][sel] * vol).sum() / vol.sum()), 3)
    scores["rack_inlet_face_means_R2_R6"] = dict(
        label="face-averaged inlet per rack (z 0.175-1.95), racks 2-6",
        **stats([racks[c]["model_face_mean"] - racks[c]["measured"] for c in ("R2", "R3", "R4", "R5", "R6")]))

    # ---- convergence: settling test and sampling error on the validation sensors ---------------------------
    vi = [i for i, r in enumerate(rows) if not r["used_for_bc"]]
    ti = [i for i in vi if rows[i]["quantity"] == "T"]
    ui = [i for i in vi if rows[i]["quantity"] == "U"]
    shim = dict(averaged_iterations=av_iters, history=[
        dict(iteration=it, inlet_hot=[round(float(x), 3) for x in T_hist[n, ti]],
             inlet_mean=[round(float(x), 3) for x in S_hist[n, ti]]) for n, (it, *_r) in enumerate(hist)])
    settle = step1_post.settling(shim)
    se_T = step1_post.snapshot_stats(shim, len(ti))
    shim_u = dict(averaged_iterations=av_iters, history=[
        dict(iteration=it, inlet_hot=[round(float(x), 3) for x in S_hist[n, ui]],
             inlet_mean=[round(float(x), 3) for x in S_hist[n, ui]]) for n, (it, *_r) in enumerate(hist)])
    se_U = step1_post.snapshot_stats(shim_u, len(ui))
    for j, i in enumerate(ti):
        rows[i]["model_se"] = se_T["inlet_hot"][j]["se"]
    for j, i in enumerate(ui):
        rows[i]["model_se"] = se_U["inlet_hot"][j]["se"]
    half = len(av_iters) // 2
    av_mask = [h[0] in av_iters for h in hist]
    win_T = T_hist[np.array(av_mask)][:, ti]
    drift = float(np.abs(win_T[half:].mean(axis=0) - win_T[:half].mean(axis=0)).max())

    balance = heat_balance(case, L, av_iters[-1])
    res = step1_post._residual_history(case / "log.solver")

    result = dict(
        name=p["name"], period=p["period"], window=L["measured"]["window"], cells=int(mesh.n_cells),
        it_power_W=round(L["power"], 1), fan_coils=[{k: (round(v, 4) if isinstance(v, float) else v)
                                                      for k, v in f.items() if k not in ("box", "jet_box")} for f in L["fcus"]],
        scores=scores, racks=racks, sensors=rows, heat_balance=balance,
        convergence=dict(averaged_iterations=[av_iters[0], av_iters[-1]], snapshots=len(av_iters), settling=settle,
                         sampling_T=dict(n_eff=se_T.get("inlet_hot_n_eff"), tau=se_T.get("inlet_hot_tau"),
                                         max_se=max(x["se"] for x in se_T["inlet_hot"])),
                         sampling_U=dict(max_se=max(x["se"] for x in se_U["inlet_hot"])),
                         max_half_window_change_T=round(drift, 3),
                         final_residuals={k: v[-1] for k, v in res.items()}),
        history=dict(iterations=[h[0] for h in hist],
                     rack_front_mean=[round(float(T_hist[n, [i for i in ti if rows[i]['role'] == 'rack_front_inlet']].mean()), 3)
                                      for n in range(len(hist))]),
    )
    paper = json.loads((HERE / "data" / "paper_fig7b_digitised.json").read_text())
    result["paper_fig7b"] = paper
    files = [HERE / n for n in ("aau_case.py", "aau_post.py", "run_aau.py", "make_inputs.py", "data/sensors.csv",
                                f"data/measured_{p['period']}.json", "data/paper_fig7b_digitised.json")]
    files += [HERE.parent / "01_hot_cold_aisle" / n for n in ("foamcase.py", "post.py", "run.py")]
    result["inputs"] = dict(
        fan_coils=p["fan_coils"].get("airflow"), supply_temperature=p["fan_coils"].get("supply_temperature"),
        airflow_scale=p["fan_coils"].get("airflow_scale", 1.0), power_per=p["servers"].get("power_per", "entry"),
        cell_size=p["mesh"]["cell_size"], iterations=p["solver"]["iterations"],
        params_sha256=hashlib.sha256(json.dumps(p, sort_keys=True).encode()).hexdigest(),
        file_sha256={str(f.relative_to(HERE.parent)): hashlib.sha256(f.read_bytes()).hexdigest() for f in files})
    (case / "result.json").write_text(json.dumps(result, indent=1))
    with open(case / "comparison.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "name", "quantity", "role", "used_for_bc", "x", "y", "z", "measured", "measured_std_10min",
                    "model", "model_se", "model_minus_measured"])
        for r in rows:
            w.writerow([r["id"], r["name"], r["quantity"], r["role"], r["used_for_bc"], *r["point"], r["measured"],
                        r["measured_std_10min"], r["model"], r.get("model_se", ""), r["diff"]])

    # averaged fields for figures
    small = pv.UnstructuredGrid(mesh.cells, mesh.celltypes, np.asarray(mesh.points, dtype=np.float32))
    small.cell_data["T"] = avg["T"].astype(np.float32)
    small.cell_data["U"] = avg["U"].astype(np.float32)
    small.cell_data["k"] = avg["k"].astype(np.float32)
    small.save(case / "result.vtu")
    figures(case, result, small, p)
    s = scores
    print(f"  rack inlet means (racks 2-6): MAE {s['rack_inlet_means_R2_R6']['mae']:.2f} K, bias {s['rack_inlet_means_R2_R6']['bias']:+.2f} K")
    print(f"  all validation PT100 ({s['all_temperatures']['n']}): MAE {s['all_temperatures']['mae']:.2f} K, "
          f"bias {s['all_temperatures']['bias']:+.2f} K; anemometers ({s['all_speeds']['n']}): "
          f"MAE {s['all_speeds']['mae']:.2f} m/s, bias {s['all_speeds']['bias']:+.2f} m/s")
    print(f"  heat out through the fan coils {balance['total_heat_W']:.0f} W vs IT {L['power']:.0f} W; "
          f"settled: {None if settle is None else settle['settled']}; half-window change {drift:.2f} K")
    return result


def figures(case, result, grid, p):
    out = case / "figures"
    out.mkdir(exist_ok=True)
    rows = [r for r in result["sensors"] if not r["used_for_bc"]]
    colours = {"rack_front_inlet": "#4ea1ff", "rack_rear_outlet": "#ff7b54", "room_vertical_profile_behind_racks": "#7ee787",
               "fancoil_return": "#c297ff"}
    fig, ax = plt.subplots(1, 2, figsize=(11, 5))
    for role, c in colours.items():
        rr = [r for r in rows if r["role"] == role]
        ax[0].scatter([r["measured"] for r in rr], [r["model"] for r in rr], s=18, color=c, label=GROUPS[role])
    lo = min(min(r["measured"], r["model"]) for r in rows if r["quantity"] == "T") - 0.5
    hi = max(max(r["measured"], r["model"]) for r in rows if r["quantity"] == "T") + 0.5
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

    sl = grid.slice(normal="z", origin=(0, 0, 1.19))
    cc = sl.cell_centers().points
    fig, ax = plt.subplots(figsize=(6, 7.5))
    sc = ax.tripcolor(cc[:, 0], cc[:, 1], sl.cell_data["T"], cmap="inferno", shading="gouraud",
                      vmin=float(np.percentile(sl.cell_data["T"], 1)), vmax=float(np.percentile(sl.cell_data["T"], 99)))
    for name, c in p["cabinets"].items():
        ax.add_patch(plt.Rectangle((c[0], c[1]), c[3] - c[0], c[4] - c[1], fill=False, ec="w", lw=0.8))
        ax.text(c[3] + 0.05, 0.5 * (c[1] + c[4]), name, color="w", fontsize=8, va="center")
    ax.set_aspect("equal"); ax.set_xlabel("x, m"); ax.set_ylabel("y, m")
    ax.set_title(f"Air temperature at 1.19 m, {result['period']} (model)")
    plt.colorbar(sc, ax=ax, label="C", shrink=0.7)
    fig.tight_layout()
    fig.savefig(out / "plan_1p19m.png", dpi=130)
    plt.close(fig)
