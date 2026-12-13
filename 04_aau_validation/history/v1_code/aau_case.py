"""Turn aau_params.yaml into an OpenFOAM (v1912) case of the Aalborg University (AAU) server room.

Model in one paragraph
----------------------
The room is built from boxes on a tensor grid of hexahedral blocks (blockMesh only). Blocks inside solids
(lockers, the low box under the window, the two fan-coil casings) and outside the L-shaped room are left out,
so their faces become walls. Every server position listed in Table 1 of Sarikaya et al. (2025) is a block of
cells inside its cabinet with the same three sources as the step-1 rack model: its heat, a body force along
the server depth (the fans) and a Darcy resistance (the server impedance), balanced at the server's measured
airflow. Empty slots are open air. Cabinet sides and tops are thin walls (baffles); fronts and rears are open.
Each ceiling fan coil draws room air in through its west face and blows it out of its east face at a fixed
mass flow and a fixed supply temperature, both taken from the measurements. A layer of cells in front of the
discharge adds the jet momentum that the measured discharge speed implies. A small door gap fixes the
pressure level. Walls are adiabatic. Solver: buoyantSimpleFoam (steady, compressible, buoyant), k-epsilon.
"""
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "01_hot_cold_aisle"))
import foamcase                                     # noqa: E402  (step-1 helpers: constants and file writers)
from foamcase import CP, R_AIR, MU, P_ATM, _header, _write   # noqa: E402

EPS = 1e-9


def rho(t_c):
    return P_ATM / (R_AIR * (t_c + 273.15))


def _inside(p, b):
    return all(b[i] + EPS < p[i] < b[i + 3] - EPS for i in range(3))


def _check_box(name, b, flat=False):
    if not (isinstance(b, (list, tuple)) and len(b) == 6 and all(isinstance(v, (int, float)) for v in b)):
        raise SystemExit(f"{name}: a box is six numbers [x0, y0, z0, x1, y1, z1]; got {b!r}")
    if flat:
        if sorted(b[i + 3] > b[i] for i in range(3)) != [False, True, True] or any(b[i + 3] < b[i] for i in range(3)):
            raise SystemExit(f"{name}: {b} must be a flat rectangle on a wall (one zero size)")
    elif not all(b[i + 3] > b[i] for i in range(3)):
        raise SystemExit(f"{name}: box {b} has zero or negative size")
    return [float(v) for v in b]


def measured(p):
    path = HERE / "data" / f"measured_{p['period']}.json"
    if not path.exists():
        raise SystemExit(f"{path} not found: run make_inputs.py first")
    return json.loads(path.read_text())


# --------------------------------------------------------------------------
# Geometry, sources and boundary values
# --------------------------------------------------------------------------
def layout(p):
    g = p["geometry"]
    m = measured(p)
    fluid = [_check_box("geometry.fluid", b) for b in g["fluid"]]
    solids = {k: _check_box(f"geometry.solids.{k}", b) for k, b in g["solids"].items()}
    cabinets = {k: _check_box(f"cabinets.{k}", b) for k, b in p["cabinets"].items()}
    fc = p["fan_coils"]
    units = {k: _check_box(f"fan_coils.units.{k}", u["box"]) for k, u in fc["units"].items()}
    jet_layer = float(fc.get("jet_layer", 0.05))
    opening = _check_box("opening", p["opening"]["box"], flat=True)

    # ---- servers: zones, airflow, power -------------------------------------------------------------
    srv = p["servers"]
    depth = float(srv["depth"])
    slots = {int(k): [float(v[0]), float(v[1])] for k, v in srv["slots_z"].items()}
    t_in = float(srv.get("intake_temp_for_sizing_c", 23.0))
    dp = float(srv.get("pressure_drop_pa", 300.0))
    # power of each cabinet from the measured channels, split as in params (Table 1 rack totals)
    cab_power = {}
    for ch, split in p["power_split"].items():
        watts = m["power_W"][str(ch)] if str(ch) in m["power_W"] else m["power_W"][ch]
        tot = sum(split.values())
        for cab, share in split.items():
            cab_power[cab] = cab_power.get(cab, 0.0) + watts * share / tot
    per = srv.get("power_per", "entry")          # entry: every Table 1 entry of a rack gets the same power (paper)
    if per not in ("entry", "tower"):            # tower: in proportion to the towers it holds
        raise SystemExit("servers.power_per must be entry or tower")
    weight = {id(e): (int(e["towers"]) if per == "tower" else 1) for e in srv["list"]}
    towers = {}
    for e in srv["list"]:
        towers[e["cabinet"]] = towers.get(e["cabinet"], 0) + weight[id(e)]
    servers = []
    for e in srv["list"]:
        cab = cabinets[e["cabinet"]]
        z0, z1 = slots[int(e["slot"])]
        x1 = cab[3]
        box = [x1 - depth, cab[1], z0, x1, cab[4], z1]
        power = cab_power.get(e["cabinet"], 0.0) * weight[id(e)] / towers[e["cabinet"]]
        q = float(e["flow_m3s"])
        mdot = rho(t_in) * q
        dT = power / (mdot * CP)
        area = (box[4] - box[1]) * (box[5] - box[2])
        u = mdot / (rho(t_in + 0.5 * dT) * area)            # mean speed inside the server block
        servers.append(dict(
            name=f"{e['cabinet']}_u{int(e['slot']):02d}", cabinet=e["cabinet"], slot=int(e["slot"]),
            box=box, power=power, q=q, mdot=mdot, delta_t=dT, u=u,
            darcy=dp / (MU * u * depth), force=dp / depth, direction=-1.0,   # fronts face +x: air flows -x
        ))
    unknown = set(cab_power) - set(towers)
    if unknown:
        raise SystemExit(f"power_split gives power to cabinets without servers: {sorted(unknown)}")

    # ---- fan coils -----------------------------------------------------------------------------------
    mode = fc.get("airflow", "speed_weighted")
    t_mode = fc.get("supply_temperature", "speed_weighted")
    t_key = {"speed_weighted": "supply_T_speed_weighted", "time_mean": "supply_T_time_mean"}[t_mode]
    scale = float(fc.get("airflow_scale", 1.0))
    fcus = []
    for k, b in units.items():
        ts = m["fan_coils"][k][t_key]
        area = (b[4] - b[1]) * (b[5] - b[2])                 # east (discharge) face
        if mode == "full_face":
            # upper bound: the whole east face discharges at the measured time-mean jet speed
            mdot = rho(ts) * area * m["fan_coils"][k]["jet_speed_mean"]
        elif mode in ("speed_weighted", "time_mean"):
            # energy-balance closure: the flow that carries the IT heat at the measured return-minus-supply rise
            mdot = m["fan_coil_airflow_estimate"][mode]["per_unit_kg_s"][k]
        else:
            raise SystemExit("fan_coils.airflow must be speed_weighted, time_mean or full_face")
        mdot *= scale
        q = mdot / rho(ts)
        w = q / area                                         # mean face speed
        u_jet = m["fan_coils"][k]["jet_speed_momentum"] if fc.get("jet_momentum", True) else w
        u_jet = max(u_jet, w)
        hyd = 2 * area / ((b[4] - b[1]) + (b[5] - b[2]))
        fcus.append(dict(
            name=k, box=b, q=q, t_supply=ts, mdot=mdot, w_face=w, u_jet=u_jet,
            jet_box=[b[3], b[1], b[2], b[3] + jet_layer, b[4], b[5]],
            # extra momentum per volume in the layer: rho*w*(u_jet - w)/layer, so that the momentum flux leaving
            # the layer is rho*q*u_jet, the flux of a jet at the measured discharge speed
            jet_force=rho(ts) * w * (u_jet - w) / jet_layer,
            k_in=1.5 * (float(fc.get("turbulence_intensity", 0.1)) * u_jet) ** 2, l_in=0.07 * hyd,
            t_return_guess=m["fan_coils"][k]["return_T_time_mean"],
        ))

    # ---- grid ----------------------------------------------------------------------------------------
    boxes = fluid + list(solids.values()) + list(cabinets.values()) + list(units.values()) + [opening]
    boxes += [s["box"] for s in servers] + [f["jet_box"] for f in fcus]
    lines = [sorted({round(b[i], 6) for b in boxes} | {round(b[i + 3], 6) for b in boxes}) for i in range(3)]
    gmin = min(min(b - a for a, b in zip(l, l[1:])) for l in lines)
    if gmin < 0.02 - EPS:
        raise SystemExit(f"two geometry lines are only {gmin:.3f} m apart: snap the boxes in the params file")

    # ---- thin walls: cabinet sides and tops ----------------------------------------------------------
    e = 1e-3
    baffles = []
    for name, c in cabinets.items():
        x0, y0, z0, x1, y1, z1 = c
        baffles.append(("cabinet", (x0, y0, z1 - e, x1, y1, z1 + e)))                     # top
        for y in (y0, y1):
            baffles.append(("cabinet", (x0, y - e, z0, x1, y + e, z1)))                  # sides
    return dict(
        fluid=fluid, solids=solids, cabinets=cabinets, units=units, opening=opening, servers=servers,
        fcus=fcus, lines=lines, baffles=baffles, measured=m,
        power=sum(s["power"] for s in servers), q_servers=sum(s["q"] for s in servers),
        q_fcu=sum(f["q"] for f in fcus), cab_power=cab_power,
    )


# --------------------------------------------------------------------------
# blockMesh
# --------------------------------------------------------------------------
# outward faces of a hex block in OpenFOAM's vertex order, per direction
HEX_FACES = {(-1, 0): (0, 4, 7, 3), (1, 0): (1, 2, 6, 5), (-1, 1): (0, 1, 5, 4), (1, 1): (3, 7, 6, 2),
             (-1, 2): (0, 3, 2, 1), (1, 2): (4, 5, 6, 7)}


def block_mesh(L, dx):
    xs, ys, zs = L["lines"]
    nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1

    def vid(i, j, k):
        return i + (nx + 1) * (j + (ny + 1) * k)

    def ncell(a, b):
        return max(1, math.ceil((b - a) / dx - 1e-6))

    def centre(i, j, k):
        return (0.5 * (xs[i] + xs[i + 1]), 0.5 * (ys[j] + ys[j + 1]), 0.5 * (zs[k] + zs[k + 1]))

    solid_boxes = list(L["solids"].values()) + list(L["units"].values())
    fluid = {}
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                c = centre(i, j, k)
                fluid[i, j, k] = any(_inside(c, b) for b in L["fluid"]) and not any(_inside(c, b) for b in solid_boxes)

    zones = {}
    for s in L["servers"]:
        zones[s["name"]] = s["box"]
    for f in L["fcus"]:
        zones[f"jet_{f['name']}"] = f["jet_box"]
    zone_of = {}
    for (i, j, k), ok in fluid.items():
        if not ok:
            continue
        c = centre(i, j, k)
        hits = [n for n, b in zones.items() if _inside(c, b)]
        if len(hits) > 1:
            raise SystemExit(f"zones overlap at {c}: {hits}")
        if hits:
            zone_of[i, j, k] = hits[0]
    zone_cells = {n: 0 for n in zones}

    verts = [f"    ({xs[i]:.6g} {ys[j]:.6g} {zs[k]:.6g})"
             for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)]
    blocks, n_cells = [], 0
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                if not fluid[i, j, k]:
                    continue
                v = [vid(i, j, k), vid(i + 1, j, k), vid(i + 1, j + 1, k), vid(i, j + 1, k),
                     vid(i, j, k + 1), vid(i + 1, j, k + 1), vid(i + 1, j + 1, k + 1), vid(i, j + 1, k + 1)]
                c = (ncell(xs[i], xs[i + 1]), ncell(ys[j], ys[j + 1]), ncell(zs[k], zs[k + 1]))
                n_cells += c[0] * c[1] * c[2]
                z = zone_of.get((i, j, k), "")
                if z:
                    zone_cells[z] += c[0] * c[1] * c[2]
                blocks.append(f"    hex ({' '.join(map(str, v))}) {z} ({c[0]} {c[1]} {c[2]}) simpleGrading (1 1 1)")

    # named boundary faces: fan-coil supply and return, the door gap. Everything else falls to 'walls'.
    patches = {f"{f['name']}_{part}": [] for f in L["fcus"] for part in ("supply", "return")}
    patches["opening"] = []
    area = {n: 0.0 for n in patches}
    op = L["opening"]
    for (i, j, k), ok in fluid.items():
        if not ok:
            continue
        v = [vid(i, j, k), vid(i + 1, j, k), vid(i + 1, j + 1, k), vid(i, j + 1, k),
             vid(i, j, k + 1), vid(i + 1, j, k + 1), vid(i + 1, j + 1, k + 1), vid(i, j + 1, k + 1)]
        lo = (xs[i], ys[j], zs[k])
        hi = (xs[i + 1], ys[j + 1], zs[k + 1])
        c = centre(i, j, k)
        for side in (-1, 1):
            for ax in range(3):
                n = [i, j, k]
                n[ax] += side
                inside = all(0 <= n[a] < (nx, ny, nz)[a] for a in range(3))
                if inside and fluid[tuple(n)]:
                    continue
                plane = lo[ax] if side < 0 else hi[ax]
                fc = list(c)
                fc[ax] = plane
                fa = 1.0
                for a in range(3):
                    if a != ax:
                        fa *= hi[a] - lo[a]
                name = None
                for f in L["fcus"]:
                    b = f["box"]
                    within = all(b[a] - EPS <= fc[a] <= b[a + 3] + EPS for a in range(3))
                    if ax == 0 and within and side < 0 and abs(plane - b[3]) < EPS:
                        name = f"{f['name']}_supply"          # fluid block east of the unit
                    elif ax == 0 and within and side > 0 and abs(plane - b[0]) < EPS:
                        name = f"{f['name']}_return"          # fluid block west of the unit
                if name is None and ax == 1 and side < 0 and abs(plane - op[1]) < EPS \
                        and op[0] - EPS <= fc[0] <= op[3] + EPS and op[2] - EPS <= fc[2] <= op[5] + EPS:
                    name = "opening"
                if name:
                    patches[name].append("            (" + " ".join(str(v[q]) for q in HEX_FACES[side, ax]) + ")")
                    area[name] += fa

    text = _header("dictionary", "blockMeshDict") + "scale 1;\n\nvertices\n(\n" + "\n".join(verts) + "\n);\n\n"
    text += "blocks\n(\n" + "\n".join(blocks) + "\n);\n\nedges ();\n\n"
    text += "defaultPatch { name walls; type wall; }\n\nboundary\n(\n"
    for name, faces in patches.items():
        if not faces:
            raise SystemExit(f"patch {name} has no faces: check the fan-coil and opening boxes")
        text += f"    {name}\n    {{\n        type patch;\n        faces\n        (\n" + "\n".join(faces) + "\n        );\n    }\n"
    text += ");\n\nmergePatchPairs ();\n"
    return text, dict(cells=n_cells, blocks=len(blocks), zone_cells=zone_cells, patch_area=area,
                      grid=[len(xs), len(ys), len(zs)])


# --------------------------------------------------------------------------
# Case files
# --------------------------------------------------------------------------
def _fv_options(L):
    out = [_header("dictionary", "fvOptions", "constant")]
    for s in L["servers"]:
        out.append(f"""{s['name']}_impedance
{{
    type            explicitPorositySource;
    active          true;
    explicitPorositySourceCoeffs
    {{
        selectionMode   cellZone;
        cellZone        {s['name']};
        type            DarcyForchheimer;
        d               ({s['darcy']:.6g} {s['darcy']:.6g} {s['darcy']:.6g});
        f               (0 0 0);
        coordinateSystem
        {{
            origin      (0 0 0);
            rotation    {{ type axesRotation; e1 (1 0 0); e2 (0 1 0); }}
        }}
    }}
}}

{s['name']}_fans
{{
    type            vectorSemiImplicitSource;
    active          true;
    vectorSemiImplicitSourceCoeffs
    {{
        selectionMode   cellZone;
        cellZone        {s['name']};
        volumeMode      specific;      // N/m3
        injectionRateSuSp {{ U (({s['direction'] * s['force']:.6g} 0 0) 0); }}
    }}
}}

{s['name']}_heat
{{
    type            scalarSemiImplicitSource;
    active          true;
    scalarSemiImplicitSourceCoeffs
    {{
        selectionMode   cellZone;
        cellZone        {s['name']};
        volumeMode      absolute;      // W for the whole server block
        injectionRateSuSp {{ h ({s['power']:.6g} 0); }}
    }}
}}
""")
    for f in L["fcus"]:
        if f["jet_force"] > 0:
            out.append(f"""jet_{f['name']}
{{
    // momentum of the discharge jet at the measured speed ({f['u_jet']:.2f} m/s; mean face speed {f['w_face']:.2f} m/s)
    type            vectorSemiImplicitSource;
    active          true;
    vectorSemiImplicitSourceCoeffs
    {{
        selectionMode   cellZone;
        cellZone        jet_{f['name']};
        volumeMode      specific;      // N/m3
        injectionRateSuSp {{ U (({f['jet_force']:.6g} 0 0) 0); }}
    }}
}}
""")
    return "\n".join(out)


def _bc(name, cls, dims, internal, entries):
    text = _header(cls, name, "0") + f"dimensions      {dims};\n\ninternalField   {internal};\n\nboundaryField\n{{\n"
    for patch, body in entries:
        text += f"    {patch}\n    {{\n{body}    }}\n"
    return text + "}\n"


def write_case(p, case_dir):
    case = Path(case_dir)
    L = layout(p)
    iters, n_avg, write_every, rx = foamcase.check_solver(p, quiet=True)
    sol = p["solver"]
    cores = int(sol.get("cores", 1))
    mesh_text, info = block_mesh(L, float(p["mesh"]["cell_size"]))
    _write(case / "system/blockMeshDict", mesh_text)
    topo, create = foamcase._baffle_dicts(L)
    _write(case / "system/topoSetDict", topo)
    _write(case / "system/createBafflesDict", create)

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
    _write(case / "system/decomposeParDict", _header("dictionary", "decomposeParDict", "system")
           + f"numberOfSubdomains {max(1, cores)};\nmethod          simple;\n"
           f"simpleCoeffs    {{ n (1 {max(1, cores)} 1); delta 0.001; }}\n"
           f"coeffs          {{ n (1 {max(1, cores)} 1); delta 0.001; }}\n")   # scotch is a stub in this build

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
           "    Prt             %g;\n}\n" % (sol.get("turbulence_model", "kEpsilon"), float(sol.get("turbulent_prandtl", 0.85))))
    _write(case / "constant/radiationProperties", _header("dictionary", "radiationProperties", "constant") +
           "radiation       off;\nradiationModel  none;\n")
    _write(case / "constant/g", _header("uniformDimensionedVectorField", "g", "constant") +
           "dimensions      [0 1 -2 0 0 0 0];\nvalue           (0 0 -9.81);\n")
    op = L["opening"]
    _write(case / "constant/hRef", _header("uniformDimensionedScalarField", "hRef", "constant") +
           "dimensions      [0 1 0 0 0 0 0];\nvalue           %.6g;\n" % (0.5 * (op[2] + op[5])))
    _write(case / "constant/fvOptions", _fv_options(L))

    # ---- boundary and initial conditions ----------------------------------------------------------------
    t_open = float(p["opening"].get("temp_c", 22.0)) + 273.15
    t0 = 273.15 + sum(f["t_return_guess"] for f in L["fcus"]) / len(L["fcus"]) - 1.0
    k0, eps0 = 1e-3, 1e-4
    wall_like = '"(walls|baffles_.*)"'
    f0 = case / "0.orig"

    def per_unit(fun):
        return [(f"{f['name']}_{part}", fun(f, part)) for f in L["fcus"] for part in ("supply", "return")]

    def u_bc(f, part):
        if part == "supply":
            return (f"        type            flowRateInletVelocity;\n        massFlowRate    constant {f['mdot']:.6g};\n"
                    f"        rho             rho;\n        rhoInlet        {rho(f['t_supply']):.6g};\n        value           uniform (0 0 0);\n")
        return (f"        type            flowRateOutletVelocity;\n        massFlowRate    constant {f['mdot']:.6g};\n"
                f"        rho             rho;\n        rhoOutlet       {rho(f['t_return_guess']):.6g};\n        value           uniform (0 0 0);\n")

    _write(f0 / "U", _bc("U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)", per_unit(u_bc) + [
        ("opening", "        type            pressureInletOutletVelocity;\n        value           uniform (0 0 0);\n"),
        (wall_like, "        type            noSlip;\n")]))

    def t_bc(f, part):
        if part == "supply":
            return f"        type            fixedValue;\n        value           uniform {f['t_supply'] + 273.15:.6g};\n"
        tr = f["t_return_guess"] + 273.15
        return f"        type            inletOutlet;\n        inletValue      uniform {tr:.6g};\n        value           uniform {tr:.6g};\n"

    _write(f0 / "T", _bc("T", "volScalarField", "[0 0 0 1 0 0 0]", f"uniform {t0:.6g}", per_unit(t_bc) + [
        ("opening", f"        type            inletOutlet;\n        inletValue      uniform {t_open:.6g};\n        value           uniform {t_open:.6g};\n"),
        (wall_like, "        type            zeroGradient;\n")]))
    calc = f"        type            calculated;\n        value           uniform {P_ATM:.6g};\n"
    _write(f0 / "p", _bc("p", "volScalarField", "[1 -1 -2 0 0 0 0]", f"uniform {P_ATM:.6g}",
                         per_unit(lambda f, part: calc) + [("opening", calc), (wall_like, calc)]))
    ffp = f"        type            fixedFluxPressure;\n        value           uniform {P_ATM:.6g};\n"
    _write(f0 / "p_rgh", _bc("p_rgh", "volScalarField", "[1 -1 -2 0 0 0 0]", f"uniform {P_ATM:.6g}",
                             per_unit(lambda f, part: ffp) + [
        ("opening", f"        type            fixedValue;\n        value           uniform {P_ATM:.6g};\n"), (wall_like, ffp)]))

    def turb(field, wallfn, val_of):
        def bc(f, part):
            v = val_of(f)
            if part == "supply":
                return f"        type            fixedValue;\n        value           uniform {v:.6g};\n"
            return f"        type            inletOutlet;\n        inletValue      uniform {v:.6g};\n        value           uniform {v:.6g};\n"
        v0 = k0 if field == "k" else eps0
        return per_unit(bc) + [
            ("opening", f"        type            inletOutlet;\n        inletValue      uniform {v0:.6g};\n        value           uniform {v0:.6g};\n"),
            (wall_like, f"        type            {wallfn};\n        value           uniform {v0:.6g};\n")]

    _write(f0 / "k", _bc("k", "volScalarField", "[0 2 -2 0 0 0 0]", f"uniform {k0:.6g}",
                         turb("k", "kqRWallFunction", lambda f: f["k_in"])))
    _write(f0 / "epsilon", _bc("epsilon", "volScalarField", "[0 2 -3 0 0 0 0]", f"uniform {eps0:.6g}",
                               turb("epsilon", "epsilonWallFunction", lambda f: 0.09 ** 0.75 * f["k_in"] ** 1.5 / f["l_in"])))
    c0 = "        type            calculated;\n        value           uniform 0;\n"
    openings = per_unit(lambda f, part: c0) + [("opening", c0)]
    _write(f0 / "nut", _bc("nut", "volScalarField", "[0 2 -1 0 0 0 0]", "uniform 0",
                           openings + [(wall_like, "        type            nutkWallFunction;\n        value           uniform 0;\n")]))
    _write(f0 / "alphat", _bc("alphat", "volScalarField", "[1 -1 -1 0 0 0 0]", "uniform 0", openings + [
        (wall_like, "        type            compressible::alphatWallFunction;\n        Prt             0.85;\n        value           uniform 0;\n")]))
    (case / "case.foam").write_text("")

    summary = dict(
        cells=info["cells"], blocks=info["blocks"], grid_lines=info["grid"], zone_cells=info["zone_cells"],
        patch_area_m2={k: round(v, 4) for k, v in info["patch_area"].items()},
        power_W=round(L["power"], 1), cabinet_power_W={k: round(v, 1) for k, v in L["cab_power"].items()},
        servers=[{k: (round(v, 6) if isinstance(v, float) else v) for k, v in s.items()} for s in L["servers"]],
        fan_coils=[{k: (round(v, 5) if isinstance(v, float) else v) for k, v in f.items()} for f in L["fcus"]],
        q_servers_m3s=round(L["q_servers"], 4), q_fan_coils_m3s=round(L["q_fcu"], 4),
        lines={a: L["lines"][i] for i, a in enumerate("xyz")},
    )
    (case / "case_info.json").write_text(json.dumps(summary, indent=1))
    return L, summary
