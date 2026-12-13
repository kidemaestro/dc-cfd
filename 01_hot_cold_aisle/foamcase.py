"""Turn params.yaml into an OpenFOAM (v1912) case directory.

Model in one paragraph
----------------------
The room is a box meshed with uniform hexahedra (blockMesh only, no CAD).
Cold air enters through perforated floor tiles in the cold aisle and leaves
through ceiling return openings above the two hot aisles. Each rack is a block
of cells (a cellZone) enclosed by thin walls on its top and sides (the cabinet)
and open at front and rear. Inside, three source terms act:
  * a heat source equal to the part of the rack power that goes to air,
  * a body force along the rack depth (the server fans),
  * a Darcy resistance (the server impedance).
Force and resistance balance at the rack's design airflow, which gives a linear
fan curve: the rack pulls its design flow when front and rear pressures are
equal and less when it has to work against a pressure difference.
A perforated tile is represented by its full area at the mean velocity plus a
body force in the first cells above it, sized to the extra momentum of the real
jets (the tile is only partly open, so the air leaves it faster than the mean).
Because the tile flow is fixed, almost all of that force becomes a pressure step
across the layer (about force x height, the pressure recovery of merging jets);
the air above the layer moves only a few per cent faster. The low pressure at
the floor draws room air in where the layer meets an opening (the row ends).
A liquid-cooled rack only gives liquid_fraction of its power to water; the rest
goes to the room air. A rear-door heat exchanger removes rear_door_fraction of
the rack's air-side heat before the air re-enters the room.
Solver: buoyantSimpleFoam (steady, compressible, buoyant), k-epsilon.
"""
import math
from pathlib import Path

CP = 1005.0        # J/kg/K
R_AIR = 287.0      # J/kg/K
MU = 1.8e-5        # Pa s
P_ATM = 1.0e5      # Pa


# --------------------------------------------------------------------------
# Geometry and rack sizing, shared by the case writer and the plotting code
# --------------------------------------------------------------------------
def number(v, name, lo, hi, unit=""):
    """A finite number between lo and hi, or a plain message."""
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or not lo <= v <= hi:
        raise SystemExit(f"{name} must be a number between {lo:g} and {hi:g}{' (' + unit + ')' if unit else ''}; got {v!r}")
    return float(v)


def layout(p):
    room, rk, cool = p["room"], p["racks"], p["cooling"]
    tiles = p.get("tiles") or {}
    sol = p.get("solver") or {}
    n = rk.get("per_row")
    if isinstance(n, bool) or not isinstance(n, (int, float)) or not math.isfinite(n) or n != int(n) or not 1 <= n <= 50:
        raise SystemExit(f"racks.per_row must be a whole number between 1 and 50; got {n!r}")
    n = int(n)
    hot = number(room["hot_aisle_width"], "room.hot_aisle_width", 0.3, 20.0, "m")
    cold = number(room["cold_aisle_width"], "room.cold_aisle_width", 0.3, 20.0, "m")
    end = number(room["end_clearance"], "room.end_clearance", 0.3, 20.0, "m")
    d = number(rk["depth"], "racks.depth", 0.3, 3.0, "m")
    w = number(rk["width"], "racks.width", 0.2, 3.0, "m")
    h = number(rk["height"], "racks.height", 0.5, 5.0, "m")
    ceil = number(room["ceiling_height"], "room.ceiling_height", 1.0, 20.0, "m")
    if not ceil > h:
        raise SystemExit("room.ceiling_height must be larger than racks.height")
    if not isinstance(rk.get("cabinet_walls", True), bool):
        raise SystemExit(f"racks.cabinet_walls must be true or false; got {rk.get('cabinet_walls')!r}")

    open_fraction = number(tiles.get("open_fraction", 1.0), "tiles.open_fraction", 0.05, 1.0)
    jet_h = number(tiles.get("jet_height", 0.2), "tiles.jet_height", 0.01, h - 0.01, "metres, less than the rack height")
    jet_c = number(tiles.get("momentum_factor", 1.0), "tiles.momentum_factor", 0.5, 3.0)   # 1 = uniform jets; ~1.6 reported for distorted outflow
    number(cool["supply_airflow_m3s"], "cooling.supply_airflow_m3s", 0.01, 1000.0, "m3/s")
    number(cool["supply_temp_c"], "cooling.supply_temp_c", 5.0, 45.0, "C")

    xs = [0.0, hot, hot + d, hot + d + cold, hot + 2 * d + cold, 2 * hot + 2 * d + cold]
    ys = [0.0] + [end + i * w for i in range(n + 1)] + [2 * end + n * w]
    zs = [0.0, jet_h, h, ceil]            # jet layer | rest of rack height | above the racks
    k_rack = 2                            # racks occupy z-blocks 0 .. k_rack-1

    t_supply = cool["supply_temp_c"] + 273.15
    rho_supply = P_ATM / (R_AIR * t_supply)
    dp = number(sol.get("rack_pressure_drop_pa", 300), "solver.rack_pressure_drop_pa", 10.0, 5000.0, "Pa")

    special = {}
    sr = p.get("special_racks") or []
    if not isinstance(sr, list) or not all(isinstance(s, dict) and "row" in s and "position" in s for s in sr):
        raise SystemExit("special_racks must be a list of racks, each with at least row and position")
    for s in sr:
        pos = s["position"]
        if isinstance(pos, bool) or not isinstance(pos, (int, float)) or not math.isfinite(pos) or pos != int(pos):
            raise SystemExit(f"special_racks: position must be a whole number; got {pos!r}")
        key = (str(s["row"]).upper(), int(pos))
        if key in special:
            raise SystemExit(f"special_racks: rack {key[0]}{key[1]} is listed twice")
        if key[0] not in ("A", "B") or not 1 <= key[1] <= n:
            raise SystemExit(f"special_racks: row {s['row']!r} position {s['position']!r} does not exist "
                             f"(rows A and B, positions 1..{n})")
        lab = s.get("label")
        if isinstance(lab, bool) or not isinstance(lab, (str, int, float, type(None))):
            raise SystemExit(f"special_racks: the label of rack {key[0]}{key[1]} must be text; got {lab!r}")
        special[key] = dict(s, label="" if lab is None else str(lab).strip())

    racks = []
    for row, ix, direction in (("A", 1, -1.0), ("B", 3, +1.0)):
        for pos in range(1, n + 1):
            s = special.get((row, pos), {})
            power = 1000.0 * number(s.get("power_kw", rk["power_kw"]), "power_kw", 0.0, 1000.0, "kW")
            liquid = number(s.get("liquid_fraction", rk.get("liquid_fraction", 0.0)), "liquid_fraction", 0.0, 1.0)
            air_power = power * (1.0 - liquid)            # heat picked up by the air inside the rack
            door = number(s.get("rear_door_fraction", rk.get("rear_door_fraction", 0.0)), "rear_door_fraction", 0.0, 1.0)
            room_heat = air_power * (1.0 - door)          # heat that reaches the room air
            dT = number(s.get("delta_t", rk["delta_t"]), "delta_t", 1.0, 40.0, "K")
            mdot = air_power / (CP * dT) if air_power > 0 else 0.0
            q = mdot / rho_supply                         # m3/s at supply density
            # The fan / resistance pair fixes the air speed inside the cabinet, where the air is warmer and
            # lighter than at the intake. Sizing that speed with the mean in-rack density makes a rack that is
            # fed with supply air deliver exactly power / (cp * delta_t).
            t_rack = t_supply + (0.5 * room_heat / (mdot * CP) if mdot > 0 else 0.0)
            u = mdot / (P_ATM / (R_AIR * t_rack) * w * h)  # mean air speed inside the cabinet
            racks.append(dict(
                name=f"rack{row}{pos}", row=row, pos=pos, ix=ix, iy=pos,
                x0=xs[ix], x1=xs[ix + 1], y0=ys[pos], y1=ys[pos + 1], z0=0.0, z1=h,
                direction=direction,                      # sign of flow along x
                intake_x=xs[ix + 1] if direction < 0 else xs[ix],
                exhaust_x=xs[ix] if direction < 0 else xs[ix + 1],
                power=power, air_power=air_power, liquid_fraction=liquid,
                rear_door_fraction=door, room_heat=room_heat,
                delta_t=dT, mdot=mdot, q=q, u=u,
                # an unpowered slot is a blanked cabinet: no fan, very high resistance
                darcy=(dp / (MU * u * d)) if u > 0 else 1e10,
                force=(dp / d) if u > 0 else 0.0,
                label=s.get("label", ""), special=bool(s),
            ))

    if not any(r["q"] > 0 for r in racks):
        raise SystemExit("No rack takes in room air: every rack has power_kw 0 or gives all its heat to liquid "
                         "(liquid_fraction 1). The room model needs at least one rack that draws air.")

    tile_area = cold * n * w
    w_supply = float(cool["supply_airflow_m3s"]) / tile_area
    # pressure needed under the floor to push this flow through the tiles (thin perforated
    # plate, Idelchik): a sanity check on whether tile type and airflow fit together
    sg = open_fraction
    k_tile = (1 + 0.5 * (1 - sg) ** 0.75 + 1.414 * (1 - sg) ** 0.375) / sg ** 2 if sg < 1 else 0.0
    plenum_pa = k_tile * 0.5 * rho_supply * w_supply ** 2

    # ---- thin internal walls (baffles): cabinets and optional containment ----
    e = 1e-3
    baffles = []                                           # (kind, (x0, y0, z0, x1, y1, z1))
    if rk.get("cabinet_walls", True):
        for ix in (1, 3):
            baffles.append(("cabinet", (xs[ix], ys[1], h - e, xs[ix + 1], ys[n + 1], h + e)))           # tops
            for j in range(1, n + 2):
                baffles.append(("cabinet", (xs[ix], ys[j] - e, 0.0, xs[ix + 1], ys[j] + e, h)))        # sides
    containment = str(p.get("containment", "none")).lower()
    if containment not in ("none", "cold_aisle", "hot_aisle"):
        raise SystemExit("containment must be none, cold_aisle or hot_aisle")
    if containment == "cold_aisle":
        baffles.append(("containment", (xs[2], ys[1], h - e, xs[3], ys[n + 1], h + e)))                 # roof
        for y in (ys[1], ys[n + 1]):
            baffles.append(("containment", (xs[2], y - e, 0.0, xs[3], y + e, h)))                       # end doors
    if containment == "hot_aisle":
        for xa, xb, xr in ((xs[0], xs[1], xs[1]), (xs[4], xs[5], xs[4])):
            baffles.append(("containment", (xr - e, ys[1], h, xr + e, ys[n + 1], ceil)))                # rack top to ceiling
            for y in (ys[1], ys[n + 1]):
                baffles.append(("containment", (xa, y - e, 0.0, xb, y + e, ceil)))                      # end panels

    return dict(
        xs=xs, ys=ys, zs=zs, k_rack=k_rack, racks=racks, n=n,
        t_supply=t_supply, rho_supply=rho_supply,
        q_supply=float(cool["supply_airflow_m3s"]), w_supply=w_supply,
        open_fraction=open_fraction, jet_height=jet_h,
        # upward force per unit volume in the jet layer [N/m3], sized to the jets' extra momentum;
        # with the tile flow fixed it acts mainly as a pressure step across the layer
        jet_force=jet_c * rho_supply * w_supply ** 2 * (1.0 / open_fraction - 1.0) / jet_h,
        momentum_factor=jet_c, plenum_pa=plenum_pa,
        q_racks=sum(r["q"] for r in racks),
        power=sum(r["power"] for r in racks), air_power=sum(r["air_power"] for r in racks),
        room_heat=sum(r["room_heat"] for r in racks),
        size=(xs[-1], ys[-1], zs[-1]),
        supply_rects=[[xs[2], ys[1], xs[3], ys[n + 1]]],
        return_rects=[[xs[0], ys[1], xs[1], ys[n + 1]], [xs[4], ys[1], xs[5], ys[n + 1]]],
        baffles=baffles, containment=containment,
    )


# --------------------------------------------------------------------------
# OpenFOAM dictionary helpers
# --------------------------------------------------------------------------
def _header(cls, obj, location=None):
    loc = f'    location    "{location}";\n' if location else ""
    return (
        "FoamFile\n{\n    version     2.0;\n    format      ascii;\n"
        f"    class       {cls};\n{loc}    object      {obj};\n}}\n\n"
    )


def _write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def _block_mesh(L, dx):
    xs, ys, zs = L["xs"], L["ys"], L["zs"]
    nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1

    def vid(i, j, k):
        return i + (nx + 1) * (j + (ny + 1) * k)

    def cells(a, b):
        return max(1, math.ceil((b - a) / dx - 1e-6))      # no cell larger than cell_size

    verts = [f"    ({xs[i]:.6g} {ys[j]:.6g} {zs[k]:.6g})"
             for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)]

    zone = {(r["ix"], r["iy"], k): r["name"] for r in L["racks"] for k in range(L["k_rack"])}
    for j in range(1, L["n"] + 1):
        zone[(2, j, 0)] = "tileJet"                    # first layer above the supply tiles
    blocks, n_cells = [], 0
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                v = [vid(i, j, k), vid(i + 1, j, k), vid(i + 1, j + 1, k), vid(i, j + 1, k),
                     vid(i, j, k + 1), vid(i + 1, j, k + 1), vid(i + 1, j + 1, k + 1), vid(i, j + 1, k + 1)]
                c = (cells(xs[i], xs[i + 1]), cells(ys[j], ys[j + 1]), cells(zs[k], zs[k + 1]))
                n_cells += c[0] * c[1] * c[2]
                z = zone.get((i, j, k), "")
                blocks.append(f"    hex ({' '.join(map(str, v))}) {z} ({c[0]} {c[1]} {c[2]}) simpleGrading (1 1 1)")

    n = L["n"]
    supply = [f"            ({vid(2, j, 0)} {vid(2, j + 1, 0)} {vid(3, j + 1, 0)} {vid(3, j, 0)})"
              for j in range(1, n + 1)]
    ret = [f"            ({vid(i, j, nz)} {vid(i + 1, j, nz)} {vid(i + 1, j + 1, nz)} {vid(i, j + 1, nz)})"
           for i in (0, 4) for j in range(1, n + 1)]

    text = _header("dictionary", "blockMeshDict") + "scale 1;\n\nvertices\n(\n" + "\n".join(verts) + "\n);\n\n"
    text += "blocks\n(\n" + "\n".join(blocks) + "\n);\n\nedges ();\n\n"
    text += "defaultPatch { name walls; type wall; }\n\nboundary\n(\n"
    text += "    supply\n    {\n        type patch;\n        faces\n        (\n" + "\n".join(supply) + "\n        );\n    }\n"
    text += "    return\n    {\n        type patch;\n        faces\n        (\n" + "\n".join(ret) + "\n        );\n    }\n"
    text += ");\n\nmergePatchPairs ();\n"
    return text, n_cells


def _baffle_dicts(L):
    """topoSet + createBaffles dictionaries for the thin internal walls."""
    actions = []
    for n, (_, b) in enumerate(L["baffles"]):
        actions.append(
            "    {\n        name    baffleFaces;\n        type    faceSet;\n"
            f"        action  {'new' if n == 0 else 'add'};\n        source  boxToFace;\n"
            f"        sourceInfo {{ box ({b[0]:.6g} {b[1]:.6g} {b[2]:.6g}) ({b[3]:.6g} {b[4]:.6g} {b[5]:.6g}); }}\n    }}")
    actions.append("    {\n        name    baffleZone;\n        type    faceZoneSet;\n        action  new;\n"
                   "        source  setToFaceZone;\n        sourceInfo { faceSet baffleFaces; }\n    }")
    topo = _header("dictionary", "topoSetDict", "system") + "actions\n(\n" + "\n".join(actions) + "\n);\n"
    create = _header("dictionary", "createBafflesDict", "system") + """internalFacesOnly true;

baffles
{
    baffles
    {
        type        faceZone;
        zoneName    baffleZone;
        patchPairs
        {
            type    wall;
        }
    }
}
"""
    return topo, create


def _field(name, cls, dims, internal, supply, ret, walls):
    # the quoted key also covers the baffle patches made by createBaffles
    return (
        _header(cls, name, "0")
        + f"dimensions      {dims};\n\ninternalField   {internal};\n\nboundaryField\n{{\n"
        + f"    supply\n    {{\n{supply}    }}\n    return\n    {{\n{ret}    }}\n"
        + f"    \"(walls|baffles_.*)\"\n    {{\n{walls}    }}\n}}\n"
    )


def _fv_options(L):
    out = [_header("dictionary", "fvOptions", "constant")]
    if L["jet_force"] > 0:
        out.append(f"""tileJets
{{
    // force sized to the extra momentum of jets leaving a {100 * L['open_fraction']:.0f} % open tile (acts mainly as a pressure step)
    type            vectorSemiImplicitSource;
    active          true;
    vectorSemiImplicitSourceCoeffs
    {{
        selectionMode   cellZone;
        cellZone        tileJet;
        volumeMode      specific;      // N/m3
        injectionRateSuSp
        {{
            U           ((0 0 {L['jet_force']:.6g}) 0);
        }}
    }}
}}
""")
    for r in L["racks"]:
        fx = r["direction"] * r["force"]
        out.append(f"""{r['name']}_impedance
{{
    type            explicitPorositySource;
    active          true;
    explicitPorositySourceCoeffs
    {{
        selectionMode   cellZone;
        cellZone        {r['name']};
        type            DarcyForchheimer;
        d               ({r['darcy']:.6g} {r['darcy']:.6g} {r['darcy']:.6g});
        f               (0 0 0);
        coordinateSystem
        {{
            origin      (0 0 0);
            rotation
            {{
                type    axesRotation;
                e1      (1 0 0);
                e2      (0 1 0);
            }}
        }}
    }}
}}
""")
        if r["force"] > 0:
            out.append(f"""{r['name']}_fans
{{
    type            vectorSemiImplicitSource;
    active          true;
    vectorSemiImplicitSourceCoeffs
    {{
        selectionMode   cellZone;
        cellZone        {r['name']};
        volumeMode      specific;      // N/m3
        injectionRateSuSp
        {{
            U           (({fx:.6g} 0 0) 0);
        }}
    }}
}}
""")
        if r["room_heat"] > 0:
            out.append(f"""{r['name']}_heat
{{
    type            scalarSemiImplicitSource;
    active          true;
    scalarSemiImplicitSourceCoeffs
    {{
        selectionMode   cellZone;
        cellZone        {r['name']};
        volumeMode      absolute;      // W for the whole rack
        injectionRateSuSp
        {{
            h           ({r['room_heat']:.6g} 0);
        }}
    }}
}}
""")
    return "\n".join(out)


# --------------------------------------------------------------------------
# under-relaxation: pressure field, then the velocity, energy and turbulence equations (solver.relaxation)
RELAXATION = (0.7, 0.3, 0.5, 0.5)


def check_solver(p, quiet=False):
    """Check the solver settings before anything is written or deleted. Returns iterations, the number of
    snapshots averaged, the snapshot spacing and the relaxation factors; stops with a plain message otherwise."""
    sol = p.get("solver") or {}

    def whole(key, default, least):
        v = sol.get(key, default)
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or v != int(v) or v < least:
            raise SystemExit(f"solver.{key} must be a whole number of at least {least}; got {v!r}")
        return int(v)

    iters = whole("iterations", None, 10)
    whole("cores", 1, 1)
    cs = (p.get("mesh") or {}).get("cell_size")
    if isinstance(cs, bool) or not isinstance(cs, (int, float)) or not math.isfinite(cs) or not 0.02 <= cs <= 0.5:
        raise SystemExit(f"mesh.cell_size must be a number between 0.02 and 0.5 (metres); got {cs!r}")
    n_avg = whole("snapshots", 12, 3)
    write_every = whole("snapshot_every", 0, 0) or max(1, iters // 30)
    if n_avg * write_every >= iters:
        raise SystemExit(f"solver.snapshots x solver.snapshot_every ({n_avg} x {write_every}) must be shorter than "
                         f"solver.iterations ({iters})")
    rx = sol.get("relaxation", RELAXATION)
    if (not isinstance(rx, (list, tuple)) or len(rx) != 4
            or not all(isinstance(x, (int, float)) and not isinstance(x, bool) and 0 < x <= 1 for x in rx)):
        raise SystemExit(f"solver.relaxation must be four numbers above 0 and at most 1, in the order pressure, velocity, "
                         f"energy, turbulence (default {list(RELAXATION)}); got {rx!r}")
    models = ("kEpsilon", "RNGkEpsilon", "realizableKE")
    tm = sol.get("turbulence_model", "kEpsilon")
    if tm not in models:
        close = [m for m in models if m.lower() == str(tm).lower()]
        raise SystemExit(f"solver.turbulence_model must be one of {', '.join(models)}"
                         + (f" (did you mean {close[0]}?)" if close else "") + f"; got {tm!r}")
    number(sol.get("turbulent_prandtl", 0.85), "solver.turbulent_prandtl", 0.5, 1.5)
    if sol.get("pressure_datum", "ceiling") not in ("ceiling", "floor"):
        raise SystemExit(f"solver.pressure_datum must be ceiling or floor; got {sol.get('pressure_datum')!r}")
    if not quiet:
        if tm == "realizableKE":
            print("  note: realizableKE has not been tried with this room model; kEpsilon and RNGkEpsilon have.")
        n_before = iters // write_every - n_avg                   # snapshots saved before the averaged part
        if n_avg < 6 or n_before < 3:
            print(f"  note: with {n_avg} snapshots averaged and {n_before} saved before them the start-up test cannot be done "
                  "(it needs 6 and 3). Nothing will check that the start-up was over.")
        if n_avg * write_every < 1500:
            print(f"  note: the averaged part is {n_avg * write_every} iterations long. The baseline room's wandering repeats "
                  "about every 1,500 iterations, so a shorter average depends on where in that cycle it falls.")
        if tuple(float(x) for x in rx) != tuple(RELAXATION):
            print("  note: solver.relaxation is not the default. With the standard 12 snapshots the sampling error printed "
                  "after the run assumes the solver memory measured with the default factors (about 160 iterations).")
    return iters, n_avg, write_every, [float(x) for x in rx]


def disk_estimate(p, L):
    """Peak disk space of a run in bytes: every saved state is kept until the figures are made, and a parallel run
    holds each one twice (split and reassembled) for a while. About 160 bytes per cell per state (measured: 21 MB
    for one state of the default 133,920-cell mesh)."""
    iters, n_avg, write_every, _ = check_solver(p, quiet=True)
    cs = float(p["mesh"]["cell_size"])
    cells = (L["xs"][-1] / cs) * (L["ys"][-1] / cs) * (L["zs"][-1] / cs)
    states = iters // write_every + 1
    copies = 2 if int((p.get("solver") or {}).get("cores", 1)) > 1 else 1
    return states * cells * 160 * copies


def write_case(p, case_dir):
    """Write a complete OpenFOAM case. Returns (layout, number_of_cells).

    The initial fields go to 0.orig/; the runner copies them to 0/ after the
    mesh (including the baffles) has been built.
    """
    case = Path(case_dir)
    L = layout(p)
    iters, n_avg, write_every, rx = check_solver(p)
    sol = p["solver"]
    cores = int(sol.get("cores", 1))
    Ts = L["t_supply"]
    w = L["w_supply"]
    T_ret = Ts + L["room_heat"] / (L["rho_supply"] * L["q_supply"] * CP)   # well-mixed return estimate

    mesh_text, n_cells = _block_mesh(L, float(p["mesh"]["cell_size"]))
    _write(case / "system/blockMeshDict", mesh_text)
    if L["baffles"]:
        topo, create = _baffle_dicts(L)
        _write(case / "system/topoSetDict", topo)
        _write(case / "system/createBafflesDict", create)

    # ---- system ----------------------------------------------------------
    # Room airflow never sits perfectly still, so the result is an average of saved snapshots.
    # A snapshot is saved every iterations/30 and the last 12 are averaged (the last 40 % of the run).
    # solver.snapshots and solver.snapshot_every change that. All snapshots are kept until the run is
    # post-processed: the earlier ones show how the rack inlets settled (post.settling).
    _write(case / "system/controlDict", _header("dictionary", "controlDict", "system") + f"""application     buoyantSimpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {iters};
deltaT          1;
writeControl    timeStep;
writeInterval   {write_every};
purgeWrite      0;
writeFormat     ascii;
writePrecision  7;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;

""")

    _write(case / "system/fvSchemes", _header("dictionary", "fvSchemes", "system") + """ddtSchemes      { default steadyState; }
gradSchemes     { default Gauss linear; }
divSchemes
{
    default             none;
    div(phi,U)          bounded Gauss linearUpwind grad(U);
    div(phi,h)          bounded Gauss limitedLinear 1;
    div(phi,K)          bounded Gauss upwind;
    div(phi,k)          bounded Gauss upwind;
    div(phi,epsilon)    bounded Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes   { default corrected; }
""")

    _write(case / "system/fvSolution", _header("dictionary", "fvSolution", "system") + """solvers
{{
    p_rgh
    {{
        solver          GAMG;
        smoother        GaussSeidel;
        tolerance       1e-8;
        relTol          0.01;
    }}
    "(U|h|k|epsilon)"
    {{
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-8;
        relTol          0.1;
    }}
}}

SIMPLE
{{
    momentumPredictor yes;
    nNonOrthogonalCorrectors 0;
    pRefCell        0;
    pRefValue       1e5;
}}

relaxationFactors
{{
    fields      {{ rho 1.0; p_rgh {rx[0]:g}; }}
    equations   {{ U {rx[1]:g}; h {rx[2]:g}; "(k|epsilon)" {rx[3]:g}; }}
}}
""".format(rx=rx))

    ncut = max(1, cores)
    _write(case / "system/decomposeParDict", _header("dictionary", "decomposeParDict", "system") + f"""numberOfSubdomains {ncut};
method          simple;
simpleCoeffs    {{ n (1 {ncut} 1); delta 0.001; }}
coeffs          {{ n (1 {ncut} 1); delta 0.001; }}
""")

    # ---- constant --------------------------------------------------------
    _write(case / "constant/thermophysicalProperties", _header("dictionary", "thermophysicalProperties", "constant") + f"""thermoType
{{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState perfectGas;
    specie          specie;
    energy          sensibleEnthalpy;
}}

mixture
{{
    specie          {{ molWeight 28.97; }}
    thermodynamics  {{ Cp {CP}; Hf 0; }}
    transport       {{ mu {MU}; Pr 0.71; }}
}}
""")
    _write(case / "constant/turbulenceProperties", _header("dictionary", "turbulenceProperties", "constant") +
           "simulationType  RAS;\n\nRAS\n{\n    RASModel        %s;\n    turbulence      on;\n    printCoeffs     off;\n"
           "    Prt             %g;\n}\n"                            # turbulent Prandtl number (OpenFOAM default is 1)
           % (p["solver"].get("turbulence_model", "kEpsilon"),       # kEpsilon | RNGkEpsilon | realizableKE
              float(p["solver"].get("turbulent_prandtl", 0.85))))
    _write(case / "constant/radiationProperties", _header("dictionary", "radiationProperties", "constant") +
           "radiation       off;\nradiationModel  none;\n")
    _write(case / "constant/g", _header("uniformDimensionedVectorField", "g", "constant") +
           "dimensions      [0 1 -2 0 0 0 0];\nvalue           (0 0 -9.81);\n")
    # Reference height for p_rgh = p - rho*g*(z - hRef). With hRef at the ceiling the fixed p_rgh on the return
    # grilles is a uniform static pressure, as in a return plenum. With the default (floor) the static pressure
    # on a grille would rise with the temperature of the air leaving through it and hold hot air back.
    _write(case / "constant/hRef", _header("uniformDimensionedScalarField", "hRef", "constant") +
           "dimensions      [0 1 0 0 0 0 0];\nvalue           %.6g;\n"
           % (0.0 if p["solver"].get("pressure_datum", "ceiling") == "floor" else L["zs"][-1]))   # "floor": old behaviour, for comparison
    _write(case / "constant/fvOptions", _fv_options(L))

    # ---- initial and boundary conditions --------------------------------------
    f0 = case / "0.orig"
    w_jet = w / L["open_fraction"]                 # the turbulence at the tile scales with the real jet speed
    k_in = 1.5 * (0.1 * max(w_jet, 0.05)) ** 2
    eps_in = 0.09 ** 0.75 * k_in ** 1.5 / 0.05
    _write(f0 / "U", _field(
        "U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
        f"        type            fixedValue;\n        value           uniform (0 0 {w:.6g});\n",
        "        type            pressureInletOutletVelocity;\n        value           uniform (0 0 0);\n",
        "        type            noSlip;\n"))
    _write(f0 / "T", _field(
        "T", "volScalarField", "[0 0 0 1 0 0 0]", f"uniform {Ts:.6g}",
        f"        type            fixedValue;\n        value           uniform {Ts:.6g};\n",
        f"        type            inletOutlet;\n        inletValue      uniform {T_ret:.6g};\n        value           uniform {T_ret:.6g};\n",
        "        type            zeroGradient;\n"))
    calc = f"        type            calculated;\n        value           uniform {P_ATM:.6g};\n"
    _write(f0 / "p", _field("p", "volScalarField", "[1 -1 -2 0 0 0 0]", f"uniform {P_ATM:.6g}", calc, calc, calc))
    ffp = f"        type            fixedFluxPressure;\n        value           uniform {P_ATM:.6g};\n"
    _write(f0 / "p_rgh", _field(
        "p_rgh", "volScalarField", "[1 -1 -2 0 0 0 0]", f"uniform {P_ATM:.6g}", ffp,
        f"        type            fixedValue;\n        value           uniform {P_ATM:.6g};\n", ffp))
    _write(f0 / "k", _field(
        "k", "volScalarField", "[0 2 -2 0 0 0 0]", f"uniform {k_in:.6g}",
        f"        type            fixedValue;\n        value           uniform {k_in:.6g};\n",
        f"        type            inletOutlet;\n        inletValue      uniform {k_in:.6g};\n        value           uniform {k_in:.6g};\n",
        f"        type            kqRWallFunction;\n        value           uniform {k_in:.6g};\n"))
    _write(f0 / "epsilon", _field(
        "epsilon", "volScalarField", "[0 2 -3 0 0 0 0]", f"uniform {eps_in:.6g}",
        f"        type            fixedValue;\n        value           uniform {eps_in:.6g};\n",
        f"        type            inletOutlet;\n        inletValue      uniform {eps_in:.6g};\n        value           uniform {eps_in:.6g};\n",
        f"        type            epsilonWallFunction;\n        value           uniform {eps_in:.6g};\n"))
    c0 = "        type            calculated;\n        value           uniform 0;\n"
    _write(f0 / "nut", _field("nut", "volScalarField", "[0 2 -1 0 0 0 0]", "uniform 0", c0, c0,
                              "        type            nutkWallFunction;\n        value           uniform 0;\n"))
    _write(f0 / "alphat", _field("alphat", "volScalarField", "[1 -1 -1 0 0 0 0]", "uniform 0", c0, c0,
                                 "        type            compressible::alphatWallFunction;\n        Prt             0.85;\n        value           uniform 0;\n"))
    (case / "case.foam").write_text("")
    return L, n_cells
