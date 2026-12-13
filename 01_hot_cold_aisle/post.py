"""Read the OpenFOAM result, compute the numbers and draw the figures.

Outputs in runs/<name>/figures/:
    summary.png      16:9 card for posting (plan view + section + rack inlet chart)
    plan.png         temperature and airflow on a horizontal slice
    section.png      temperature and airflow on a vertical slice through the focus rack
    rack_inlets.png  inlet air temperature for every rack
    convergence.png  solver residuals and the hottest inlets at every saved snapshot, with the averaged part shaded
    hero3d.png       3D view (only if off-screen 3D rendering is available)
    racks.csv        the numbers behind the chart
and in runs/<name>/:
    result.vtu, result_return.vtp   averaged fields (small; enough to redo every figure)
    result.json                     all numbers: rack table, room metrics, balances, convergence
"""
import csv
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pyvista as pv
from matplotlib.patches import Rectangle

import airpaths
import foamcase

BG = "#0d1117"        # figure background
INK = "#e8eaed"       # primary text
MUTED = "#9aa3ad"     # secondary text, axes
GRID = "#2a313a"
CMAP = "inferno"
OK, WARN, CRIT = "#6b8fb5", "#e3a008", "#e5484d"

# ASHRAE TC 9.9 Thermal Guidelines, 5th edition (2021), rack inlet air, deg C:
# (recommended low, recommended high, allowable low, allowable high)
ASHRAE = {"A1": (18.0, 27.0, 15.0, 32.0), "A2": (18.0, 27.0, 10.0, 35.0), "A3": (18.0, 27.0, 5.0, 40.0),
          "A4": (18.0, 27.0, 5.0, 45.0), "H1": (18.0, 22.0, 15.0, 25.0)}

# Bump when the meaning of a cached number changes: results cached by an older version are then brought up to
# date from the raw solver output (if it was kept) instead of being mixed with new ones.
POST_VERSION = 9

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11,
    "text.color": INK, "axes.labelcolor": MUTED, "axes.edgecolor": GRID,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG,
})


def limits(P):
    """(recommended max, allowable max, label) used for colours and flags."""
    lim = P.get("limits") or {}
    cls = str(lim.get("class", "A1")).upper()
    if cls not in ASHRAE:
        raise SystemExit(f"limits.class must be one of {', '.join(ASHRAE)} (got {cls})")
    base = ASHRAE[cls]
    return float(lim.get("recommended_c", base[1])), float(lim.get("allowable_c", base[3])), cls


# --------------------------------------------------------------------------
# Loading
# --------------------------------------------------------------------------
def _patch_values(path, patch):
    """Boundary values of one patch from an ASCII OpenFOAM field file."""
    txt = Path(path).read_text()
    txt = txt[txt.index("boundaryField"):]
    m = re.search(r"\b%s\s*\{" % re.escape(patch), txt)
    blk = txt[m.end():]
    blk = blk[:blk.index("}")]
    m = re.search(r"\bvalue\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(([^)]*)\)", blk)
    if m:
        return np.array(m.group(2).split(), dtype=float)
    m = re.search(r"\bvalue\s+uniform\s+([-+\d.eE]+)", blk)
    return np.array([float(m.group(1))]) if m else np.array([])


def _residual_history(log):
    """Initial residual of each equation at every iteration, from log.solver."""
    hist = {}
    if not Path(log).exists():
        return hist
    pat = re.compile(r"Solving for (\w+), Initial residual = ([-+\d.eE]+)")
    it, seen = 0, set()
    for line in open(log, errors="ignore"):
        if line.startswith("Time = "):
            it += 1
            seen = set()
            continue
        m = pat.search(line)
        if m and m.group(1) not in seen:           # first solve of the field in this iteration
            seen.add(m.group(1))
            hist.setdefault(m.group(1), []).append(float(m.group(2)))
    return {k: v for k, v in hist.items() if len(v) > 5}


def load(case, L, P, n_avg=12):
    """Return (mesh, return_patch, meta) with T and U averaged over the last
    n_avg snapshots. The averaged fields and all numbers that need the raw
    solver output are cached (result.vtu, result_return.vtp, result_raw.json)
    so that the bulky OpenFOAM output can be deleted afterwards."""
    case = Path(case)
    n_avg = int((P.get("solver") or {}).get("snapshots", n_avg))
    small, small_ret, raw = case / "result.vtu", case / "result_return.vtp", case / "result_raw.json"
    if small.exists() and small_ret.exists() and raw.exists():
        mesh, ret, meta = pv.read(small), pv.read(small_ret), json.load(open(raw))
        times = meta["averaged_iterations"]
        # version 4 changed only how the sampling error is computed from the stored snapshot history
        if meta.get("post_version", 0) < 3 and all((case / f"{t:g}" / "phi").exists() for t in times):
            # cached by an older version of this file and the raw output is still there: redo what changed
            meta["alphat_supply"] = _alphat_supply(case, times)
            try:
                paths = airpaths.compute(case, times, L, mesh.cell_centers().points)
            except Exception as e:
                print(f"  (air-path analysis failed and is skipped: {type(e).__name__}: {str(e)[:100]})")
                paths = None
            if paths:
                mesh.cell_data["fresh"] = paths.pop("fresh_cells")
            meta["airpaths"], meta["post_version"] = paths, POST_VERSION
            mesh.save(small)
            json.dump(meta, open(raw, "w"))
        return mesh, ret, meta

    if not (case / "constant" / "polyMesh" / "owner").exists():
        raise SystemExit(f"No result found in {case}: run it first (python3 run.py --name {case.name})")
    reader = pv.OpenFOAMReader(str(case / "case.foam"))
    all_times = [t for t in reader.time_values if t > 0]
    if not all_times:
        raise SystemExit(f"No solver output found in {case}")
    times = all_times[-n_avg:]
    acc, history, bal = {}, [], []
    centres = None
    for t in all_times:
        reader.set_active_time_value(t)
        data = reader.read()
        m, r = data["internalMesh"], data["boundary"]["return"]
        if centres is None:
            centres = m.cell_centers().points
        T = np.asarray(m.cell_data["T"], dtype=float)
        U = np.asarray(m.cell_data["U"], dtype=float)
        rows = rack_numbers(centres, T - 273.15, U[:, 0], L, P)
        history.append(dict(iteration=int(t), inlet_hot=[round(x["inlet_hot"], 3) for x in rows],
                            inlet_mean=[round(x["inlet_mean"], 3) for x in rows]))
        tdir = case / f"{t:g}"
        if (tdir / "phi").exists():                 # exact mass and heat balance from the face fluxes
            phi_s, phi_r = _patch_values(tdir / "phi", "supply"), _patch_values(tdir / "phi", "return")
            T_r = _patch_values(tdir / "T", "return")
            if T_r.size == 1:
                T_r = np.full(phi_r.size, T_r[0])
            bal.append(dict(iteration=int(t), m_in=float(-phi_s.sum()), m_out=float(phi_r.sum()),
                            heat_out_kw=float(foamcase.CP * np.sum(phi_r * (T_r - L["t_supply"])) / 1000)))
        if t in times:
            for key, block in (("mesh", m), ("ret", r)):
                for name in ("T", "U"):
                    acc[key, name] = acc.get((key, name), 0) + np.asarray(block.cell_data[name], dtype=float) / len(times)
    mesh = pv.UnstructuredGrid(m.cells, m.celltypes, np.asarray(m.points, dtype=np.float32))
    ret = r.extract_surface()
    for name in list(ret.cell_data.keys()) + list(ret.point_data.keys()):
        ret.cell_data.pop(name, None); ret.point_data.pop(name, None)
    for name in ("T", "U"):
        mesh.cell_data[name] = acc["mesh", name].astype(np.float32)
        ret.cell_data[name] = acc["ret", name].astype(np.float32)

    try:
        paths = airpaths.compute(case, times, L, centres)
    except Exception as e:                       # the temperature result does not depend on this step
        print(f"  (air-path analysis failed and is skipped: {type(e).__name__}: {str(e)[:100]})")
        paths = None
    if paths:
        mesh.cell_data["fresh"] = paths.pop("fresh_cells")

    res = _residual_history(case / "log.solver")
    step = max(1, len(next(iter(res.values()), [])) // 400)
    meta = dict(
        averaged_iterations=[int(t) for t in times], history=history,
        balance=[b for b in bal if b["iteration"] in [int(t) for t in times]],
        residuals={k: [float(f"{x:.3e}") for x in v[::step]] for k, v in res.items()}, residual_step=step,
        cells=int(mesh.n_cells), airpaths=paths, alphat_supply=_alphat_supply(case, [int(t) for t in times]),
        post_version=POST_VERSION,
    )
    mesh.save(small)
    ret.save(small_ret)
    json.dump(meta, open(raw, "w"))
    return mesh, ret, meta


def _alphat_supply(case, times):
    """Turbulent heat-mixing coefficient on the supply opening (kg/m/s), mean over the averaging snapshots."""
    vals = [_patch_values(Path(case) / f"{t:g}" / "alphat", "supply").mean() for t in times
            if (Path(case) / f"{t:g}" / "alphat").exists()]
    return float(np.mean(vals)) if vals else None


def sample_plane(points_mesh, axis_u, axis_v, fixed_axis, fixed_value, size, res=0.02):
    """Sample T and U on an axis-aligned plane. Returns (u, v, T[degC], U[..., 3])."""
    eps = 1e-3
    u = np.arange(eps, size[axis_u] - eps, res)
    v = np.arange(eps, size[axis_v] - eps, res)
    uu, vv = np.meshgrid(u, v)
    pts = np.zeros((uu.size, 3))
    pts[:, axis_u], pts[:, axis_v], pts[:, fixed_axis] = uu.ravel(), vv.ravel(), fixed_value
    probe = pv.PolyData(pts).sample(points_mesh)
    T = np.asarray(probe.point_data["T"]).reshape(uu.shape) - 273.15
    U = np.asarray(probe.point_data["U"]).reshape(uu.shape + (3,))
    return u, v, T, U


# --------------------------------------------------------------------------
# Numbers
# --------------------------------------------------------------------------
def layer_edges(z, zs):
    """Lower and upper edge of the cell layer that each cell-centre height z belongs to.

    The mesh has equal layers between the block heights zs, but the layer height differs from block to
    block, so averages over a rack face have to be weighted with it."""
    zu = np.unique(np.round(z, 6))
    edges = [zs[0]]
    for a, b in zip(zs[:-1], zs[1:]):
        k = int(np.sum((zu > a) & (zu < b)))
        edges += list(np.linspace(a, b, k + 1)[1:]) if k else [b]
    edges = np.array(edges)
    i = np.clip(np.searchsorted(edges, z) - 1, 0, len(edges) - 2)
    return edges[i], edges[i + 1]


def rack_numbers(c, T, Ux, L, P):
    """Per-rack numbers from cell-centre arrays (c: centres, T in deg C, Ux).

    The inlet temperature is read in the first layer of cells in front of the
    intake face. Three views of it are reported:
      inlet_mean   average over the whole face
      inlet_hot    hottest horizontal band of the face (band height
                   plots.inlet_band_m, default 0.4 m = roughly one 8-GPU server);
                   this is the number compared with the limits
      inlet_max    hottest single cell (depends on the mesh; for reference only)
    plus the averages of the bottom, middle and top thirds of the face, which
    is where sensors are normally placed.
    """
    band = float((P.get("plots") or {}).get("inlet_band_m", 0.4))
    z_lo, z_hi = layer_edges(c[:, 2], L["zs"])
    dz = z_hi - z_lo
    rows = []
    for r in L["racks"]:
        in_yz = (c[:, 1] > r["y0"]) & (c[:, 1] < r["y1"]) & (c[:, 2] < r["z1"])
        s = -r["direction"]                      # outward normal of the intake face
        d_in = (c[:, 0] - r["intake_x"]) * s     # distance in front of the intake
        d_out = (c[:, 0] - r["exhaust_x"]) * -s  # distance behind the exhaust
        front, back = in_yz & (d_in > 0), in_yz & (d_out > 0)
        intake = front & (d_in < 1.5 * d_in[front].min())      # first cell layer only
        exhaust = back & (d_out < 1.5 * d_out[back].min())
        inside = in_yz & (c[:, 0] > r["x0"]) & (c[:, 0] < r["x1"])
        # volume flow referred to supply-air density, so that it compares with the design value
        dens = L["t_supply"] / (T[inside] + 273.15)
        q = abs(np.average(Ux[inside] * dens, weights=dz[inside])) * (r["y1"] - r["y0"]) * (r["z1"] - r["z0"])
        lo, hi, Ti = z_lo[intake], z_hi[intake], T[intake]

        def band_mean(a, b):
            """Average over the part of the intake face between heights a and b (cells cut exactly)."""
            wgt = np.clip(np.minimum(hi, b) - np.maximum(lo, a), 0, None)
            return float((Ti * wgt).sum() / wgt.sum())

        def bands(n):
            e = np.linspace(r["z0"], r["z1"], n + 1)
            return [band_mean(e[i], e[i + 1]) for i in range(n)]

        nb = max(3, int(round((r["z1"] - r["z0"]) / band)))
        third, per_band = bands(3), bands(nb)
        rows.append(dict(
            rack=f"{r['row']}{r['pos']}", label=r["label"], power_kw=r["power"] / 1000,
            air_kw=r["air_power"] / 1000,
            inlet_mean=band_mean(r["z0"], r["z1"]), inlet_hot=max(per_band), inlet_max=float(Ti.max()),
            inlet_bands=[round(x, 3) for x in per_band],          # bottom to top; each band is one "intake" for the RCI
            inlet_bottom=third[0], inlet_middle=third[1], inlet_top=third[2],
            exhaust_mean=float(np.average(T[exhaust], weights=dz[exhaust])), flow_m3s=float(q),
            flow_design_m3s=r["q"],
        ))
    return rows


def rack_metrics(mesh, L, P):
    return rack_numbers(mesh.cell_centers().points, np.asarray(mesh.cell_data["T"]) - 273.15,
                        np.asarray(mesh.cell_data["U"])[:, 0], L, P)


def supply_mixing_kw(mesh, L, meta):
    """Heat that turbulent mixing carries from the room back into the supply opening, kW.

    The supply air has a fixed temperature at the opening and the air just above it is slightly warmer, so the
    solver's energy equation conducts a little heat out of the room there. It is small, but of the same size
    as the lifting work, so the heat balance is not closed without it."""
    a = meta.get("alphat_supply")
    if a is None:
        return 0.0
    sized = mesh.compute_cell_sizes(length=False, area=False, volume=True)
    c, V = mesh.cell_centers().points, np.asarray(sized.cell_data["Volume"])
    T = np.asarray(mesh.cell_data["T"], dtype=float)
    z_lo, z_hi = layer_edges(c[:, 2], L["zs"])
    first = z_lo <= L["zs"][0] + 1e-9
    total = 0.0
    for x0, y0, x1, y1 in L["supply_rects"]:
        sel = first & (c[:, 0] > x0) & (c[:, 0] < x1) & (c[:, 1] > y0) & (c[:, 1] < y1)
        footprint = V[sel] / (z_hi[sel] - z_lo[sel])
        total += float(np.sum(footprint * (T[sel] - L["t_supply"]) / (c[sel, 2] - L["zs"][0])))
    return (a + foamcase.MU / 0.71) * foamcase.CP * total / 1000


def energy_check(ret, L, meta, mesh=None):
    """Mass and heat leaving through the return openings vs. what was put in.

    Uses the solver's own face fluxes when they were available at load time
    (exact), otherwise the cell-centre values next to the return openings.
    expected_kw is what should leave with the return air: the rack heat, less the work spent lifting the air
    to the ceiling, less the heat mixed back into the supply opening."""
    m_in = L["rho_supply"] * L["q_supply"]
    heat_in = sum(r["room_heat"] for r in L["racks"]) / 1000
    mix = supply_mixing_kw(mesh, L, meta) if mesh is not None else 0.0
    if meta.get("balance"):
        b = meta["balance"]
        m_out = float(np.mean([x["m_out"] for x in b]))
        heat = [x["heat_out_kw"] for x in b]
        out = dict(m_in=float(np.mean([x["m_in"] for x in b])), m_out=m_out, heat_out_kw=float(np.mean(heat)),
                   heat_out_range_kw=[float(min(heat)), float(max(heat))], exact=True)
    else:
        ret = ret.compute_cell_sizes(length=False, area=True, volume=False)
        A = np.asarray(ret.cell_data["Area"])
        T = np.asarray(ret.cell_data["T"])
        w = np.asarray(ret.cell_data["U"])[:, 2]
        rho = foamcase.P_ATM / (foamcase.R_AIR * T)
        heat = foamcase.CP * float(np.sum(rho * w * A * (T - L["t_supply"])))
        m_out = float(np.sum(rho * w * A))
        out = dict(m_in=m_in, m_out=m_out, heat_out_kw=heat / 1000, exact=False)
    lift = m_out * 9.81 * (L["zs"][-1] - L["zs"][0]) / 1000
    out.update(power_kw=heat_in, lift_kw=lift, supply_mixing_kw=mix, expected_kw=heat_in - lift - mix)
    return out


def _rci(temps, lo_rec, hi_rec, lo_all, hi_all):
    """Rack Cooling Index (Herrlin 2005): 100 % = no intake outside the recommended range.

    temps holds every equipment intake, not one value per rack."""
    t = np.asarray(temps)
    hi = 100 * (1 - np.clip(t - hi_rec, 0, None).sum() / ((hi_all - hi_rec) * t.size))
    lo = 100 * (1 - np.clip(lo_rec - t, 0, None).sum() / ((lo_rec - lo_all) * t.size))
    return float(hi), float(lo)


def room_metrics(rows, L, P, chk):
    """Standard air-management indices for the whole room."""
    Ts = L["t_supply"] - 273.15
    on = [r for r in rows if r["flow_design_m3s"] > 0]
    m = np.array([r["flow_m3s"] for r in on])                    # weights: actual rack airflow
    Tin = np.array([r["inlet_mean"] for r in on])
    Tout = np.array([r["exhaust_mean"] for r in on])
    hot = [r["inlet_hot"] for r in on]
    # every band of every powered rack is one equipment intake (Herrlin's N = total number of intakes)
    intakes = [t for r in on for t in r.get("inlet_bands", [r["inlet_hot"]])]
    rec, allow, cls = limits(P)
    T_ret = Ts + chk["heat_out_kw"] * 1000 / (foamcase.CP * chk["m_out"]) if chk["m_out"] > 0 else float("nan")
    dT_equip = float(np.sum(m * (Tout - Tin)) / m.sum())
    out = dict(
        limit_class=cls, recommended_c=rec, allowable_c=allow,
        racks_above_recommended=int(sum(t > rec for t in hot)),
        racks_above_allowable=int(sum(t > allow for t in hot)),
        hottest_inlet_c=float(max(hot)), hottest_rack=on[int(np.argmax(hot))]["rack"],
        # share of the heat picked up by the cold air before it reaches the racks (0 = none)
        shi=float(np.sum(m * (Tin - Ts)) / np.sum(m * (Tout - Ts))),
        # return temperature rise / equipment temperature rise; below 100 % = bypass, above = recirculation
        rti=float(100 * (T_ret - Ts) / dT_equip),
        return_temp_c=float(T_ret), equipment_dt=dT_equip,
        rack_flow_m3s=float(m.sum()), rack_flow_design_m3s=float(L["q_racks"]), supply_m3s=float(L["q_supply"]),
    )
    out["rhi"] = 1 - out["shi"]
    out["rci_intakes"] = len(intakes)
    for name, (a, b, c_, d) in ASHRAE.items():
        out[f"rci_hi_{name}"], out[f"rci_lo_{name}"] = _rci(intakes, a, b, c_, d)
    out["rci_hi"], out["rci_lo"] = out[f"rci_hi_{cls}"], out[f"rci_lo_{cls}"]
    # Herrlin marks the index with an asterisk when any intake is outside the allowable range
    out["rci_hi_over_allowable"] = bool(max(intakes) > ASHRAE[cls][3])
    out["rci_lo_under_allowable"] = bool(min(intakes) < ASHRAE[cls][2])
    return out


def snapshot_spread(meta, rows):
    """How much each rack's inlet_hot moved over the averaged snapshots (max - min, K)."""
    return [s["range"] for s in snapshot_stats(meta, len(rows))["inlet_hot"]]


# Once the start-up is over, the steady solver still wanders a little: its fields are correlated over a
# couple of hundred iterations. This is the correlation time (iterations) measured on a 10,000-iteration run of
# the baseline room after its start-up (verification/sampling_study.py). It is used when a run's averaging window
# holds too few snapshots to measure its own. It belongs to the default relaxation factors and the 0.10 m mesh:
# with other solver.relaxation values the memory counted in iterations is different (shorter with the faster set
# tried in studies.sh), and a room can wander far more slowly than this (the old return-grille setting: about 775).
TAU_ITERATIONS = 160.0


def settling(meta, block=3, limit=1.35):
    """Is a start-up drift visible in the snapshots saved before the averaging began?

    A steady run starts from still air at supply temperature. The rack inlet temperatures first swing, then
    drift slowly towards their final level, and only then wander around it. Averaging during the drift gives
    numbers that look steady and are wrong by degrees (the baseline room needs 3,000 to 3,500 iterations).

    The test uses every snapshot saved during the run. 'level' is the scatter of the averaged snapshots about
    their own mean, after removing a straight-line trend per rack (hottest band, rms over racks). The snapshots
    before the averaging window are taken in blocks of `block`, going back from the window, and each block's
    rms distance from the window mean is given in units of that level ('unit'; never less than 0.05 K, so that
    a run that has settled to a single state is not judged against a scatter of zero). A block from the settled
    part reads between about 0.5 and 1.5 with the default window. The start-up counts as over after the last
    block that reads more than `limit`, and the test is passed when the block just before the window is within
    the limit.

    What a pass means: no drift towards the averaged values is visible inside this run. It cannot rule out a
    shift that comes later. The baseline room with the old return-grille setting passes at 6,000 iterations
    and then moves by 6 K at one rack (see verification/sampling_study.py, which also counts how often the
    test is right on the two 10,000-iteration runs). A room that wanders more slowly than the averaging window
    is flagged too, and more iterations do not cure that. The limit of 1.35 is a rule of thumb for the default
    window (12 snapshots, 200 iterations apart). The test needs at least `block` snapshots before the window and
    six inside it; it returns None otherwise. The block values are printed and convergence.png shows the whole
    history."""
    av = meta.get("averaged_iterations", [])
    hist = meta.get("history", [])
    win = np.array([h["inlet_hot"] for h in hist if h["iteration"] in av])
    pre = [h for h in hist if h["iteration"] < av[0]] if av else []
    if len(win) < 6 or len(pre) < block:
        return None
    m = win.mean(axis=0)
    x = np.array([h["iteration"] for h in hist if h["iteration"] in av], dtype=float)
    x -= x.mean()
    resid = win - m - x[:, None] * ((x[:, None] * (win - m)).sum(axis=0) / (x ** 2).sum())
    level = float(np.sqrt((resid ** 2).sum() / ((len(win) - 2) * win.shape[1])))
    unit = max(level, 0.05)
    blocks, k = [], len(pre)
    while k >= block:
        b = pre[k - block:k]
        k -= block
        r = float(np.sqrt(np.mean([(np.array(h["inlet_hot"]) - m) ** 2 for h in b])) / unit)
        blocks.append(dict(first=int(b[0]["iteration"]), last=int(b[-1]["iteration"]), ratio=round(r, 2)))
    blocks.reverse()
    late = [b["last"] for b in blocks if b["ratio"] > limit]
    return dict(level=round(level, 3), unit=round(unit, 3), blocks=blocks, limit=limit, settled_after=int(late[-1]) if late else 0,
                averaging_from=int(av[0]), settled=bool(blocks[-1]["ratio"] <= limit))


def _mean_variance_share(n, step, tau):
    """Variance of the mean of n equally spaced samples (spacing `step` iterations) of a process with
    exponential autocorrelation time `tau`, as a share of the process variance."""
    k = np.arange(1, n)
    return float((1 + 2 * np.sum(np.exp(-k * step / tau) * (1 - k / n))) / n)


def correlation_estimate(a, step):
    """Integrated autocorrelation time (iterations) of the columns of a, pooled, and whether the record is long
    enough to trust it (thirty correlation times: on a record of 61 snapshots a true memory of 400 iterations is estimated
    at about 275, so a lower threshold would accept records that are too short). (None, False) with fewer than 40 samples. When the record
    is too short the estimate is too small, because a slow drift inside the record is taken out with the mean."""
    n = len(a)
    if n < 40:
        return None, False
    d = a - a.mean(axis=0)
    den = float((d ** 2).sum())
    if den <= 0:
        return None, False
    tau, k = 0.5, 1
    while k < n // 3:
        rho = float((d[k:] * d[:-k]).sum() / den) * n / (n - k)
        if rho <= 0.05:
            break
        tau += rho
        k += 1
    tau *= step
    return tau, bool(n * step >= 30 * tau)


def correlation_time(a, step):
    """The same, or None when the record is too short to measure it."""
    tau, enough = correlation_estimate(a, step)
    return tau if enough else None


def snapshot_stats(meta, n_racks, tau=None):
    """Sampling error of the snapshot average.

    The steady solver does not settle to one state: the fields keep wandering, and every number is the mean
    of the saved snapshots. Snapshots a few hundred iterations apart are still correlated, so a short
    averaging window holds little independent information and its own scatter understates the error.
    The standard error is therefore taken from a model: a process with correlation time tau, sampled n
    times at the snapshot spacing. With f = variance of such a mean as a share of the process variance,
        process variance = sum of squared deviations / (n (1 - f)),   SE^2 = f x process variance.
    tau is measured from the run itself when its window holds 40 or more snapshots and is long enough (about
    thirty correlation times). With fewer snapshots TAU_ITERATIONS is used. When there are enough snapshots but the
    record is too short for the memory it shows, the larger of that estimate and TAU_ITERATIONS is used and the
    error is marked as rough (key + "_tau_lower_bound"): such a window holds only a few independent states, and
    one memory is used for every rack, so the error is about right for the room as a whole, too large at racks
    that swing fast and too small at racks that drift slowly. All of this assumes the start-up is over: see settling(). For long windows the result is checked
    against batch means (batches of two correlation times) and raised to that level if the batch means are larger."""
    av = meta.get("averaged_iterations", [])
    hist = [h for h in meta.get("history", []) if h["iteration"] in av]
    out = dict(snapshots=len(hist))
    step = float(np.median(np.diff(av))) if len(av) > 1 else 0.0
    out["window_iterations"] = float(step * len(hist))
    for key in ("inlet_hot", "inlet_mean"):
        if len(hist) < 3 or step <= 0:
            out[key] = [dict(range=0.0, se=0.0)] * n_racks
            continue
        a = np.array([h[key] for h in hist])
        n = len(a)
        d = a - a.mean(axis=0)
        est, enough = correlation_estimate(a, step)
        measured = est if enough else None
        lower = tau is None and est is not None and not enough    # memory too long for this record
        t = float(tau or (max(est, TAU_ITERATIONS) if lower else measured or TAU_ITERATIONS))
        f = min(_mean_variance_share(n, step, t), 0.9)          # 0.9: window far shorter than tau, SE is a floor
        se = np.sqrt((d ** 2).sum(axis=0) / n * f / (1 - f))
        m = int(np.ceil(2 * t / step))                          # snapshots per batch of two correlation times
        nb = n // m
        if nb >= 4:
            bm = a[n - nb * m:].reshape(nb, m, -1).mean(axis=1)
            se_bm = bm.std(axis=0, ddof=1) / np.sqrt(nb)
            ratio = float(np.sqrt((se_bm ** 2).sum() / max((se ** 2).sum(), 1e-30)))
            out[key + "_batch_ratio"] = round(ratio, 2)
            se = se * max(1.0, ratio)
        out[key] = [dict(range=float(round(x, 2)), se=float(round(y, 3)))
                    for x, y in zip(a.max(axis=0) - a.min(axis=0), se)]
        out[key + "_tau"] = round(t, 0)
        out[key + "_tau_measured"] = measured is not None and tau is None
        out[key + "_tau_lower_bound"] = bool(lower)
        out[key + "_n_eff"] = round(1 / f, 1)                   # independent samples the window is worth
    return out


def limit_counts(rows, rec, allow):
    """Racks above each limit, with the range allowed by two standard errors of the snapshot mean."""
    out = {}
    for key, lim in (("recommended", rec), ("allowable", allow)):
        on = [r for r in rows if r["flow_design_m3s"] > 0]
        out[f"racks_above_{key}_range"] = [int(sum(r["inlet_hot"] - 2 * r.get("inlet_hot_se", 0) > lim for r in on)),
                                           int(sum(r["inlet_hot"] + 2 * r.get("inlet_hot_se", 0) > lim for r in on))]
    return out


def final_residuals(meta, window=0.4):
    """Last initial residual of each equation and its change (decades) over the averaging window (over the last
    `window` share of the run when the window is not known). The residuals swing by half a decade and more
    with the room's own wander, so the change is taken between the mean of the first quarter of the window and
    the mean of its last quarter, not between two single samples."""
    out = {}
    av, step = meta.get("averaged_iterations") or [], meta.get("residual_step", 1)
    for k, v in (meta.get("residuals") or {}).items():
        if len(v) > 10:
            i = int(len(v) * (1 - window))
            if av and step:
                i = max(0, min(len(v) - 8, int(round(av[0] / step))))
            q = max(1, (len(v) - i) // 4)
            out[k] = dict(final=float(v[-1]), decades_over_window=float(round(np.log10(np.mean(v[i:i + q]) / np.mean(v[-q:])), 2)))
    return out


# --------------------------------------------------------------------------
# Drawing
# --------------------------------------------------------------------------
def _streams(ax, u, v, Uu, Uv, density=1.7):
    speed = np.hypot(Uu, Uv)
    lw = 0.35 + 1.1 * np.clip(speed / max(np.percentile(speed, 98), 1e-6), 0, 1)
    ax.streamplot(u, v, Uu, Uv, color=(1, 1, 1, 0.55), linewidth=lw, density=density,
                  arrowsize=0.55, arrowstyle="-|>", broken_streamlines=True)


def _style(ax, xlabel, ylabel):
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.tick_params(length=3, labelsize=9)
    for s in ax.spines.values():
        s.set_color(GRID)


def _containment(ax, L, plane, value):
    """Outline the containment panels cut by a plane ('z' for plan, 'y' for section)."""
    for kind, (x0, y0, z0, x1, y1, z1) in L.get("baffles", []):
        if kind != "containment":
            continue
        if plane == "z" and z0 - 0.02 <= value <= z1 + 0.02 and (z1 - z0) > 0.05:
            ax.plot([y0, y1], [x0, x1], color="#7dd3fc", lw=2.0, solid_capstyle="butt", zorder=6)
        if plane == "y" and y0 - 0.02 <= value <= y1 + 0.02 and (y1 - y0) > 0.05:
            ax.plot([x0, x1], [z0, z1], color="#7dd3fc", lw=2.0, solid_capstyle="butt", zorder=6)


def draw_plan(ax, mesh_pt, L, P, compact=False):
    """Horizontal slice. compact=True drops labels and axes (for small multiples)."""
    z = min(float(P["plots"]["plan_height"]), L["zs"][-1] - 0.05)
    y, x, T, U = sample_plane(mesh_pt, 1, 0, 2, z, L["size"], res=0.04 if compact else 0.02)
    lim = (P["plots"]["t_min_c"], P["plots"]["t_max_c"])
    im = ax.imshow(T, extent=(0, L["size"][1], 0, L["size"][0]), origin="lower", cmap=CMAP,
                   vmin=lim[0], vmax=lim[1], interpolation="bilinear")
    _streams(ax, y, x, U[..., 1], U[..., 0], density=0.9 if compact else 1.7)
    for r in L["racks"]:
        if z < r["z1"]:
            ax.add_patch(Rectangle((r["y0"], r["x0"]), r["y1"] - r["y0"], r["x1"] - r["x0"], fill=False,
                                   ec="white", lw=2.2 if r["special"] else 0.6, alpha=1 if r["special"] else 0.5))
        if r["special"] and r["label"] and not compact:
            ax.annotate(r["label"], ((r["y0"] + r["y1"]) / 2, (r["x0"] + r["x1"]) / 2), color="white",
                        ha="center", va="center", fontsize=9, fontweight="bold", rotation=90)
    _containment(ax, L, "z", z)
    ax.set_xlim(0, L["size"][1]); ax.set_ylim(0, L["size"][0]); ax.set_aspect("equal")
    if compact:
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color(GRID)
        return im
    xs = L["xs"]
    for name, xc in (("hot aisle", (xs[0] + xs[1]) / 2), ("cold aisle", (xs[2] + xs[3]) / 2), ("hot aisle", (xs[4] + xs[5]) / 2)):
        ax.text(0.12, xc, name.upper(), color="white", fontsize=8, va="center", ha="left", alpha=0.85)
    _style(ax, "along the rows (m)", "across the rows (m)")
    ax.set_title(f"Plan view, {z:.1f} m above the floor", loc="left", fontsize=11, color=INK)
    return im


def draw_section(ax, mesh_pt, L, P, rack):
    yc = (rack["y0"] + rack["y1"]) / 2
    x, z, T, U = sample_plane(mesh_pt, 0, 2, 1, yc, L["size"])
    lim = (P["plots"]["t_min_c"], P["plots"]["t_max_c"])
    im = ax.imshow(T, extent=(0, L["size"][0], 0, L["size"][2]), origin="lower", cmap=CMAP,
                   vmin=lim[0], vmax=lim[1], interpolation="bilinear")
    _streams(ax, x, z, U[..., 0], U[..., 2])
    for r in L["racks"]:
        if r["pos"] == rack["pos"]:
            ax.add_patch(Rectangle((r["x0"], 0), r["x1"] - r["x0"], r["z1"], fill=False, ec="white",
                                   lw=2.2 if r["special"] else 0.8, alpha=1 if r["special"] else 0.6))
            tag = r["label"] if r["special"] and r["label"] else f"{r['power'] / 1000:g} kW"
            ax.text((r["x0"] + r["x1"]) / 2, r["z1"] / 2, tag, color="white", ha="center", va="center",
                    fontsize=9, fontweight="bold" if r["special"] else "normal")
    xs = L["xs"]
    ax.text((xs[2] + xs[3]) / 2, 0.08, "▲ supply", color="white", fontsize=8, ha="center", va="bottom", alpha=0.9)
    for xc in ((xs[0] + xs[1]) / 2, (xs[4] + xs[5]) / 2):
        ax.text(xc, L["size"][2] - 0.08, "▲ return", color="white", fontsize=8, ha="center", va="top", alpha=0.9)
    _containment(ax, L, "y", yc)
    ax.set_xlim(0, L["size"][0]); ax.set_ylim(0, L["size"][2]); ax.set_aspect("equal")
    _style(ax, "", "height (m)")
    ax.set_title(f"Section through rack {rack['row']}{rack['pos']}", loc="left", fontsize=11, color=INK)
    return im


def draw_bars(ax, rows, P):
    rec, allow, cls = limits(P)
    names = [r["rack"] for r in rows]
    hot = np.array([r["inlet_hot"] for r in rows])
    vmean = np.array([r["inlet_mean"] for r in rows])
    base = P["cooling"]["supply_temp_c"]
    colors = [CRIT if v > allow else WARN if v > rec else OK for v in hot]
    x = np.arange(len(rows))
    ax.bar(x, hot - base, bottom=base, width=0.62, color=colors, zorder=3)
    ax.scatter(x, vmean, marker="_", s=150, color="white", linewidths=1.6, zorder=4)
    top = max(hot.max(), allow) + 4.5
    for y, text in ((rec, f"recommended\nmax {rec:g} °C"), (allow, f"{cls} allowable\nmax {allow:g} °C")):
        ax.axhline(y, color=MUTED, lw=0.8, ls=(0, (4, 3)), zorder=2)
        ax.text(len(rows) - 0.25, y, text, color=MUTED, fontsize=8, ha="left", va="center", clip_on=False, linespacing=1.15)
    for i, r in enumerate(rows):
        if r["label"] or hot[i] > rec:
            ax.text(i, hot[i] + 0.35, f"{hot[i]:.0f}°", ha="center", va="bottom", fontsize=8.5, color=INK, zorder=5)
    labels = [f"{n}\n{r['label'].split()[0]}" if r["label"] else n for n, r in zip(names, rows)]
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylim(base, top); ax.set_xlim(-0.6, len(rows) - 0.4)
    ax.yaxis.grid(True, color=GRID, lw=0.6, zorder=0); ax.set_axisbelow(True)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(length=0, labelsize=9)
    ax.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(5))
    ax.set_ylabel("°C (axis starts at supply temp.)", fontsize=9)
    handles = [Rectangle((0, 0), 1, 1, color=c) for c in (OK, WARN, CRIT)]
    names_l = ["within recommended", "above recommended", "above allowable"]
    present = [c in colors for c in (OK, WARN, CRIT)]
    handles = [h for h, p in zip(handles, present) if p] + [plt.Line2D([], [], color="white", marker="_", ls="", ms=10, mew=1.6)]
    names_l = [n for n, p in zip(names_l, present) if p] + ["average over the whole face"]
    ax.legend(handles, names_l, loc="upper left", ncol=len(handles), frameon=False, fontsize=8,
              handlelength=1.0, columnspacing=1.2, borderaxespad=0.1)
    band = float((P.get("plots") or {}).get("inlet_band_m", 0.4))
    ax.set_title(f"Rack inlet air temperature: hottest {band:g} m band of each intake face", loc="left", fontsize=11, color=INK)


def mark_model(fig):
    """The line every posted figure carries, under the plot."""
    fig.canvas.draw()
    bb = fig.get_tightbbox(fig.canvas.get_renderer())        # inches, everything drawn so far
    fig.text(bb.x0 / fig.get_figwidth(), (bb.y0 - 0.06) / fig.get_figheight(), "Model result, not a measurement.",
             fontsize=8, color=MUTED, ha="left", va="top")


def draw_convergence(path, meta, rows, P):
    """Left: solver residuals. Right: inlet temperature of the hottest racks at each saved snapshot."""
    rec, allow, _ = limits(P)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.6), dpi=200, gridspec_kw=dict(wspace=0.22))
    step = meta.get("residual_step", 1)
    res = dict(meta.get("residuals", {}))
    comps = [res[k] for k in ("Ux", "Uy", "Uz") if k in res]
    if comps:                                              # largest of the three velocity components
        n = min(len(v) for v in comps)
        res["U"] = list(np.max([v[:n] for v in comps], axis=0))
    shown = {"U": "velocity (largest component)", "h": "energy", "p_rgh": "pressure", "k": "turbulence (k)",
             "epsilon": "turbulence (ε)"}
    cols = ["#5aa9e6", "#f6821f", "#e8eaed", "#6fcf97", "#9d8df1"]
    for (key, name), col in zip(shown.items(), cols):
        v = res.get(key)
        if v:
            a1.semilogy(np.arange(len(v)) * step, v, lw=1.1, color=col, label=name)
    a1.set_xlabel("iteration"); a1.set_ylabel("initial residual")
    a1.legend(frameon=False, fontsize=8, ncol=2, loc="upper right")
    a1.set_title("Solver residuals", loc="left", fontsize=11, color=INK)
    hist, st = meta.get("history", []), settling(meta)
    if hist:
        its = np.array([h["iteration"] for h in hist])
        arr = np.array([h["inlet_hot"] for h in hist])
        order = np.argsort(-np.array([r["inlet_hot"] for r in rows]))[:5]
        for n, i in enumerate(order):
            a2.plot(its, arr[:, i], marker="o", ms=3, lw=1.2, color=plt.cm.inferno(0.92 - 0.14 * n), label=rows[i]["rack"])
        av = meta.get("averaged_iterations", [])
        if av:
            a2.axvspan(av[0], av[-1], color="white", alpha=0.06, lw=0)
        a2.set_xlim(its[0] - 0.02 * (its[-1] - its[0]), its[-1] + 0.08 * (its[-1] - its[0]))
        shown_part = its >= its[0] + 0.1 * (its[-1] - its[0])       # the first swing may leave the scale
        lo, hi = arr[shown_part][:, order].min(), arr[shown_part][:, order].max()
        if hi - lo < 3:                                   # do not magnify noise
            lo, hi = (lo + hi) / 2 - 1.5, (lo + hi) / 2 + 1.5
        a2.set_ylim(lo - 0.06 * (hi - lo), hi + 0.12 * (hi - lo))
        # rack names at the right end of each line, moved apart where two lines end close together
        gap = 0.045 * (a2.get_ylim()[1] - a2.get_ylim()[0])
        ends = sorted((float(arr[-1, i]), rows[i]["rack"]) for i in order)
        ys = [e[0] for e in ends]
        for _ in range(20):
            for k in range(1, len(ys)):
                if ys[k] - ys[k - 1] < gap:
                    mid = (ys[k] + ys[k - 1]) / 2
                    ys[k - 1], ys[k] = mid - gap / 2, mid + gap / 2
        for y, (_, name) in zip(ys, ends):
            a2.annotate(name, (its[-1], y), xytext=(5, 0), textcoords="offset points", fontsize=8, color=INK, va="center")
        if av:
            a2.text(av[0], a2.get_ylim()[1], " averaged for the result", fontsize=8, color=MUTED, va="top")
        if st and st["settled_after"] > 0:
            a2.axvline(st["settled_after"], color=MUTED, lw=0.9, ls=(0, (4, 3)))
            a2.text(st["settled_after"], a2.get_ylim()[0], " no start-up drift seen from here " if st["settled"] else " test not passed ",
                    fontsize=8, color=MUTED, va="bottom", ha="right")
    a2.set_xlabel("iteration"); a2.set_ylabel("inlet temperature, hottest band (°C)")
    a2.set_title("The five hottest rack inlets at each saved snapshot", loc="left", fontsize=11, color=INK)
    for ax in (a1, a2):
        ax.grid(True, color=GRID, lw=0.5)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(length=3, labelsize=9)
    mark_model(fig)
    fig.savefig(path, bbox_inches="tight", pad_inches=0.25)
    plt.close(fig)


def _colorbar(fig, im, cax, orientation="horizontal"):
    cb = fig.colorbar(im, cax=cax, orientation=orientation)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2, labelsize=9, colors=MUTED)
    cb.set_label("air temperature (°C)", color=MUTED, fontsize=9)
    return cb


def _headline(P, L, rows):
    special = [r for r in L["racks"] if r["special"]]
    std = P["racks"]["power_kw"]
    worst = max(rows, key=lambda r: r["inlet_hot"])
    if special:
        sp = special[0]
        what = f"{sp['power'] / 1000:g} kW {sp['label'] or 'rack'}"
        if sp["liquid_fraction"] > 0:
            what += f" ({sp['air_power'] / 1000:.3g} kW to air)"
        title = f"{what} in a row of {std:g} kW racks: air temperature and airflow"
    else:
        title = f"Hot aisle / cold aisle room, {std:g} kW racks: air temperature and airflow"
    extra = {"cold_aisle": "  ·  cold aisle contained", "hot_aisle": "  ·  hot aisles contained"}.get(L["containment"], "")
    sub = (f"Supply {P['cooling']['supply_temp_c']:g} °C, {L['q_supply']:.1f} m³/s through {100 * L['open_fraction']:.0f} % open floor tiles  ·  "
           f"racks designed for {L['q_racks']:.1f} m³/s  ·  {L['room_heat'] / 1000:.0f} kW to room air{extra}  ·  "
           f"hottest inlet {worst['inlet_hot']:.0f} °C at rack {worst['rack']}")
    return title, sub


def draw_hero3d(mesh_pt, L, P, path, title=""):
    """3D view: where the focus rack's air comes from and where it goes."""
    lim = (P["plots"]["t_min_c"], P["plots"]["t_max_c"])
    m = mesh_pt.copy()
    m["T_C"] = np.asarray(m["T"]) - 273.15
    sx, sy, sz = L["size"]
    focus = ([r for r in L["racks"] if r["special"]] or [L["racks"][len(L["racks"]) // 4]])[0]
    args = dict(scalars="T_C", cmap=CMAP, clim=lim, lighting=False)

    pl = pv.Plotter(off_screen=True, window_size=(2400, 1350))
    pl.set_background(BG)
    pl.add_mesh(m.slice(normal="z", origin=(sx / 2, sy / 2, 0.05)), show_scalar_bar=False, **args)
    for r in L["racks"]:
        box = pv.Box((r["x0"], r["x1"], r["y0"], r["y1"], r["z0"], r["z1"]))
        pl.add_mesh(box, color="#e6edf3" if r["special"] else "#30363d", opacity=0.30 if r["special"] else 0.45,
                    show_edges=True, edge_color="white" if r["special"] else "#8b949e", line_width=3 if r["special"] else 1)

    # faint background streamlines from the floor tiles
    xs, ys = L["xs"], L["ys"]
    tiles = pv.Plane(center=((xs[2] + xs[3]) / 2, sy / 2, 0.08), direction=(0, 0, 1),
                     i_size=(xs[3] - xs[2]) * 0.8, j_size=(ys[-2] - ys[1]) * 0.95, i_resolution=2, j_resolution=15)
    bg_lines = m.streamlines_from_source(tiles, vectors="U", max_length=9.0, integration_direction="forward",
                                         initial_step_length=0.05, max_steps=3000)
    if bg_lines.n_points:
        pl.add_mesh(bg_lines, opacity=0.35, line_width=1.5, show_scalar_bar=False, **args)

    # bold streamlines through the focus rack, traced upstream and downstream
    seed = pv.Plane(center=((focus["x0"] + focus["x1"]) / 2, (focus["y0"] + focus["y1"]) / 2, focus["z1"] / 2),
                    direction=(1, 0, 0), i_size=focus["z1"] * 0.9, j_size=(focus["y1"] - focus["y0"]) * 0.8,
                    i_resolution=11, j_resolution=3)
    lines = m.streamlines_from_source(seed, vectors="U", max_length=7.0, integration_direction="both",
                                      initial_step_length=0.05, max_steps=3000)
    if lines.n_points:
        pl.add_mesh(lines.tube(radius=0.014), scalar_bar_args=dict(
            title="air temperature (°C)", color=INK, vertical=True, position_x=0.90, position_y=0.25,
            height=0.5, width=0.03, title_font_size=26, label_font_size=24, fmt="%.0f", n_labels=4), **args)

    for kind, (x0, y0, z0, x1, y1, z1) in L.get("baffles", []):
        if kind == "containment":
            pl.add_mesh(pv.Box((x0, x1, y0, y1, z0, z1)), color="#7dd3fc", opacity=0.18, show_edges=True,
                        edge_color="#7dd3fc", line_width=2)
    pl.add_mesh(pv.Box((0, sx, 0, sy, 0, sz)).extract_all_edges(), color="#8b949e", line_width=1)
    if title:
        pl.add_text(title, position=(60, 1255), font_size=20, color=INK)
    which = f"rack {focus['row']}{focus['pos']}" + (" (highlighted)" if focus["special"] else "")
    pl.add_text(f"Model result, not a measurement.\nFloor colour: air 5 cm above the floor. Bold lines: air through "
                f"{which}.", position=(60, 36), font_size=13, color=MUTED)
    pl.camera_position = [(-sx * 1.25, -sy * 0.95, sz * 2.7), (sx * 0.45, sy * 0.47, sz * 0.25), (0, 0, 1)]
    pl.camera.zoom(1.2)
    pl.screenshot(str(path))
    pl.close()


# --------------------------------------------------------------------------
def make_figures(P, case):
    case = Path(case)
    out = case / "figures"
    out.mkdir(exist_ok=True)
    L = foamcase.layout(P)
    rec, allow, cls = limits(P)
    mesh, ret, meta = load(case, L, P)
    mesh_pt = mesh.cell_data_to_point_data()

    rows = rack_metrics(mesh, L, P)
    stats = snapshot_stats(meta, len(rows))
    for r, sh, sm in zip(rows, stats["inlet_hot"], stats["inlet_mean"]):
        r["inlet_hot_spread"], r["inlet_hot_se"], r["inlet_mean_se"] = sh["range"], sh["se"], sm["se"]
    paths = meta.get("airpaths") or {}
    for i, r in enumerate(rows):                              # air-path analysis (airpaths.py), if it ran
        if paths.get("fresh_at_intake"):
            r["fresh_fraction"] = float(paths["fresh_at_intake"][i])
            r["inlet_mean_recomputed"] = float(paths["T_check"][i])
    chk = energy_check(ret, L, meta, mesh)
    room = room_metrics(rows, L, P, chk)
    room.update(limit_counts(rows, rec, allow))
    chk["residuals"] = final_residuals(meta)
    chk["sampling"] = {k: v for k, v in stats.items() if not isinstance(v, list)}
    chk["settling"] = settling(meta)
    if paths.get("bypass") is not None:
        room["bypass_fraction"] = float(paths["bypass"])
    with open(out / "racks.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows({k: (round(v, 3) if isinstance(v, float) else " ".join(f"{x:g}" for x in v) if isinstance(v, list) else v)
                      for k, v in r.items()} for r in rows)
    json.dump(dict(name=P.get("name"), racks=rows, room=room, checks=chk, cells=meta["cells"],
                   averaged_iterations=meta["averaged_iterations"], bypass=paths.get("bypass"),
                   air_origin=paths.get("origin")),
              open(case / "result.json", "w"), indent=1)

    print(f"\n  result = average of snapshots at iterations {meta['averaged_iterations']}")
    print("  rack   kW  to air   inlet: mean / hot band ±2 s.e. / top third (C)   exhaust (C)   flow / design (m3/s)")
    for r in rows:
        flag = f"  <-- above {cls} allowable" if r["inlet_hot"] > allow else \
               "  <-- above recommended" if r["inlet_hot"] > rec else ""
        near = min(abs(r["inlet_hot"] - allow), abs(r["inlet_hot"] - rec)) < 2 * r["inlet_hot_se"]
        flag += ("  <-- " if not flag else ", ") + "within sampling error of a limit" if near else ""
        print(f"  {r['rack']:<4} {r['power_kw']:4.0f}  {r['air_kw']:5.1f}      {r['inlet_mean']:5.1f} / {r['inlet_hot']:5.1f} ±{2 * r['inlet_hot_se']:.1f} / {r['inlet_top']:5.1f}"
              f"           {r['exhaust_mean']:5.1f}        {r['flow_m3s']:.2f} / {r['flow_design_m3s']:.2f}{flag}")
    print(f"  checks ({'solver face fluxes' if chk['exact'] else 'cell values'}): mass in {chk['m_in']:.3f} kg/s, out {chk['m_out']:.3f} kg/s; "
          f"heat leaving via return {chk['heat_out_kw']:.2f} kW vs {chk['expected_kw']:.2f} kW expected "
          f"({chk['power_kw']:.1f} kW put into the air, minus {chk['lift_kw']:.2f} kW spent lifting it to the ceiling, "
          f"minus {chk['supply_mixing_kw']:.2f} kW mixed back into the supply opening)")
    rr, lo_hi = room["racks_above_recommended_range"], room["racks_above_allowable_range"]
    print(f"  racks above recommended: {room['racks_above_recommended']} (range {rr[0]} to {rr[1]} within two standard errors); "
          f"above allowable: {room['racks_above_allowable']} (range {lo_hi[0]} to {lo_hi[1]}); "
          f"{stats['snapshots']} snapshots over {stats.get('window_iterations', 0):.0f} iterations, worth about "
          f"{stats.get('inlet_hot_n_eff', 0):.1f} independent samples (correlation time {stats.get('inlet_hot_tau', 0):.0f} iterations"
          f"{', measured on this run' if stats.get('inlet_hot_tau_measured') else ''})")
    if stats.get("inlet_hot_tau_lower_bound"):
        print("  NOTE: the averaged part is short compared with this room's memory (under thirty correlation times), so it "
              "covers only a few independent states. The ± values "
              "are rough: about right for the room as a whole, too large at racks that swing fast and too small at racks "
              "that drift slowly, where the true sampling error may be clearly larger.")
    st = chk.get("settling")
    if st:
        unit = st.get("unit", max(st["level"], 0.05))
        print(f"  start-up test: distance of the earlier snapshots from the averaged ones, in units of {unit:.2f} K "
              + ("(the scatter of the averaged snapshots)" if unit <= st["level"] + 1e-9 else f"(a floor; the averaged snapshots scatter by {st['level']:.2f} K)")
              + ": " + ", ".join(f"{b['first']}-{b['last']}: {b['ratio']:.2f}" for b in st["blocks"][-6:])
              + f"; averaging began at {st['averaging_from']}; passed when the last value is at most {st['limit']:g}")
        if not st["settled"]:
            print("  WARNING: the snapshots saved just before the averaging began lie outside the scatter of the averaged ones. "
                  "Either the rack inlet temperatures were still settling (run more iterations: solver.iterations), or this room "
                  "wanders more slowly than the averaging window (more iterations will not cure that: average over a longer "
                  "window, for example solver.iterations=10000 solver.snapshot_every=100 solver.snapshots=61; see README, "
                  "'Sampling error'). These numbers are not final. Look at convergence.png.")
        else:
            print("  (passed: no start-up drift is visible within this run. That does not rule out a later shift; see README, 'Start-up test'.)")
    else:
        av, hist = meta.get("averaged_iterations") or [], meta.get("history") or []
        n_pre = sum(1 for h in hist if av and h["iteration"] < av[0])
        why = ("fewer than six snapshots are averaged" if len(av) < 6 else
               f"only {n_pre} snapshot{'s' if n_pre != 1 else ''} saved before the averaged part, three are needed")
        print(f"  start-up test: NOT DONE for this run ({why}); nothing checks that the start-up was over. See convergence.png")
    res = chk["residuals"]
    if res:
        print("  residuals at the end (fall from the first to the last quarter of the averaged part, decades; negative = higher at the end): "
              + ", ".join(f"{k} {v['final']:.1e} ({v['decades_over_window']:+.2f})" for k, v in sorted(res.items())))
    print(f"  room: RCI_HI {room['rci_hi']:.0f} %{'*' if room['rci_hi_over_allowable'] else ''} ({cls}, over {room['rci_intakes']} intakes"
          f"{'; * = an intake is above allowable' if room['rci_hi_over_allowable'] else ''}), SHI {room['shi']:.2f}, RTI {room['rti']:.0f} %, "
          f"return air {room['return_temp_c']:.1f} C, racks pull {room['rack_flow_m3s']:.2f} of {room['rack_flow_design_m3s']:.2f} m3/s design")
    if paths.get("fresh_at_intake"):
        worst_i = int(np.argmin(paths["fresh_at_intake"]))
        dT = np.array(paths["T_check"]) - np.array([r["inlet_mean"] for r in rows])
        print(f"  air paths: {100 * paths['bypass']:.0f} % of the supply air returns unused; least fresh intake is rack "
              f"{rows[worst_i]['rack']} ({100 * paths['fresh_at_intake'][worst_i]:.0f} % supply air); the energy "
              f"equation re-solved on the same flow field gives inlet means within {np.abs(dT).max():.2f} K")

    special = [r for r in L["racks"] if r["special"]]
    worst = max(rows, key=lambda r: r["inlet_hot"])
    focus = special[0] if special else next(r for r in L["racks"] if f"{r['row']}{r['pos']}" == worst["rack"])
    title, sub = _headline(P, L, rows)
    credit = (P.get("plots") or {}).get("credit") or ""
    footer = (f"OpenFOAM v1912 buoyantSimpleFoam, k-ε RANS, {mesh.n_cells:,} cells. Racks: heat source + fan + impedance in a closed cabinet. "
              f"Limits: ASHRAE TC 9.9 class {cls}. Model result, not a measurement." + (f"   {credit}" if credit else ""))

    # ---- summary card ----------------------------------------------------
    fig = plt.figure(figsize=(16, 9), dpi=200)
    fig.text(0.035, 0.945, title, fontsize=21, fontweight="bold", va="center")
    fig.text(0.035, 0.900, sub, fontsize=11, color=MUTED, va="center")
    fig.text(0.035, 0.022, footer, fontsize=8.5, color=MUTED, va="center")
    ax1 = fig.add_axes([0.035, 0.125, 0.46, 0.715])
    im = draw_plan(ax1, mesh_pt, L, P)
    ax2 = fig.add_axes([0.545, 0.50, 0.385, 0.34])
    draw_section(ax2, mesh_pt, L, P, focus)
    _colorbar(fig, im, fig.add_axes([0.945, 0.50, 0.008, 0.34]), "vertical")
    ax3 = fig.add_axes([0.545, 0.105, 0.385, 0.29])
    draw_bars(ax3, rows, P)
    fig.savefig(out / "summary.png")
    plt.close(fig)

    # ---- single panels ---------------------------------------------------
    for name, size, draw in (
        ("plan", (10, 8.6), lambda ax: draw_plan(ax, mesh_pt, L, P)),
        ("section", (10, 5.6), lambda ax: draw_section(ax, mesh_pt, L, P, focus)),
    ):
        fig, ax = plt.subplots(figsize=size, dpi=200)
        im = draw(ax)
        cb = fig.colorbar(im, ax=ax, orientation="vertical", fraction=0.03, pad=0.02)
        cb.outline.set_visible(False); cb.ax.tick_params(length=2, labelsize=9, colors=MUTED)
        cb.set_label("air temperature (°C)", color=MUTED, fontsize=9)
        mark_model(fig)
        fig.savefig(out / f"{name}.png", bbox_inches="tight", pad_inches=0.25)
        plt.close(fig)
    fig, ax = plt.subplots(figsize=(10, 4.6), dpi=200)
    draw_bars(ax, rows, P)
    mark_model(fig)
    fig.savefig(out / "rack_inlets.png", bbox_inches="tight", pad_inches=0.25)
    plt.close(fig)
    draw_convergence(out / "convergence.png", meta, rows, P)

    try:
        draw_hero3d(mesh_pt, L, P, out / "hero3d.png", title.split(":")[0] + ": where its air comes from and where it goes")
    except Exception as e:                                   # no GPU / display: 2D figures still made
        print(f"  (3D view skipped: {type(e).__name__}: {str(e)[:80]})")

    print(f"\n  figures: {out}")
    return rows
