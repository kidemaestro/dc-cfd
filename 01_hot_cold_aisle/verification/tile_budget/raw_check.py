"""Face fluxes and pressure in the cold aisle from raw OpenFOAM output (read only).
    python3 -B raw_check.py baseline_long 4000 10000 400
    python3 -B raw_check.py m15_transient 40 120 8
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
STEP1 = Path(os.environ.get("DC_CFD_STEP1", Path(__file__).resolve().parents[2]))
sys.path.insert(1, str(STEP1))
sys.dont_write_bytecode = True
import foamcase  # noqa: E402
import foamread as fr  # noqa: E402

G, HREF = 9.81, 3.0

run, t0, t1, dt = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
case = STEP1 / "runs" / run
pfile = case / "params_used.yaml"
if not pfile.exists():                     # m15_transient continues m15
    pfile = STEP1 / "runs" / "m15" / "params_used.yaml"
P = yaml.safe_load(open(pfile))
L = foamcase.layout(P)
xs, ys, n, h = L["xs"], L["ys"], L["n"], L["jet_height"]
pm = case / "constant" / "polyMesh"
pts = fr.read_points(pm / "points")
faces = fr.read_faces(pm / "faces")
own = fr.read_labels(pm / "owner")
nei = fr.read_labels(pm / "neighbour")
bnd = fr.read_boundary(pm / "boundary")
nI = len(nei)
nC = own.max() + 1
fc = pts[faces].mean(1)
Sf = 0.5 * np.cross(pts[faces[:, 2]] - pts[faces[:, 0]], pts[faces[:, 3]] - pts[faces[:, 1]])
cc = np.zeros((nC, 3)); cnt = np.zeros(nC)
np.add.at(cc, own, fc); np.add.at(cnt, own, 1)
np.add.at(cc, nei, fc[:nI]); np.add.at(cnt, nei, 1)
cc /= cnt[:, None]
print(run, "cells", nC, "faces", len(faces), "internal", nI, "patches", bnd)

eps = 1e-4
inx = (fc[:, 0] > xs[2] + eps) & (fc[:, 0] < xs[3] - eps)
iny = (fc[:, 1] > ys[1] + eps) & (fc[:, 1] < ys[n + 1] - eps)
fi = np.arange(len(faces))
horiz = (np.abs(Sf[:, 2]) > 0.9 * np.linalg.norm(Sf, axis=1)) & inx & iny & (fi < nI)
zlev = np.unique(np.round(fc[horiz, 2], 4))
xface = (np.abs(Sf[:, 0]) > 0.9 * np.linalg.norm(Sf, axis=1)) & iny & (fi < nI)
yface = (np.abs(Sf[:, 1]) > 0.9 * np.linalg.norm(Sf, axis=1)) & inx & (fi < nI)
sideA = xface & (np.abs(fc[:, 0] - xs[2]) < eps)
sideB = xface & (np.abs(fc[:, 0] - xs[3]) < eps)
endS = yface & (np.abs(fc[:, 1] - ys[1]) < eps)
endN = yface & (np.abs(fc[:, 1] - ys[n + 1]) < eps)
# outward unit sign for each side (out of the aisle column)
outA = -np.sign(Sf[:, 0]); outB = np.sign(Sf[:, 0]); outS = -np.sign(Sf[:, 1]); outN = np.sign(Sf[:, 1])
cin = (cc[:, 0] > xs[2]) & (cc[:, 0] < xs[3]) & (cc[:, 1] > ys[1]) & (cc[:, 1] < ys[n + 1])
czl = np.unique(np.round(cc[cin, 2], 4))
# cell areas in plan for the footprint cells (uniform in x and y)
A_tot = (xs[3] - xs[2]) * (ys[n + 1] - ys[1])
s0, ns = bnd["supply"]
sup = np.arange(s0, s0 + ns)
zc_edges = np.unique(np.round(np.concatenate([fc[horiz, 2], [0.0]]), 4))

times = [t for t in sorted((float(d.name) for d in case.iterdir() if d.name.replace(".", "").isdigit()))
         if t0 - 1e-9 <= t <= t1 + 1e-9 and (round((t - t0) / dt, 6)).is_integer() and t > 0]
print("snapshots", times)
acc = {}


def add(key, val):
    acc.setdefault(key, []).append(np.asarray(val, dtype=float))


for t in times:
    td = case / (f"{t:g}")
    phi = fr.read_field(td / "phi", ["supply"])
    prgh = fr.read_field(td / "p_rgh", ["supply"])
    p = fr.read_field(td / "p", ["supply"])
    U = fr.read_field(td / "U", ["supply"])["internal"]
    T = fr.read_field(td / "T")["internal"]
    ph = phi["internal"]
    rho = 1.0e5 / (287.0 * T)                   # as the task specifies (1e5 Pa); OpenFOAM's own rho differs by < 0.1 %
    m_in = -phi["supply"].sum()
    # face-level planes over the aisle footprint
    md, Mc, Mu = [], [], []
    for z in zlev:
        f = np.where(horiz & (np.abs(fc[:, 2] - z) < eps))[0]
        sgn = np.sign(Sf[f, 2])
        flux = ph[f] * sgn                      # upward mass flux, kg/s
        Uz_c = 0.5 * (U[own[f], 2] + U[nei[f], 2])
        Uz_up = np.where(flux > 0, np.where(sgn > 0, U[own[f], 2], U[nei[f], 2]),
                         np.where(sgn > 0, U[nei[f], 2], U[own[f], 2]))
        md.append(flux.sum()); Mc.append((flux * Uz_c).sum()); Mu.append((flux * Uz_up).sum())
    add("md_face", md); add("M_face_central", Mc); add("M_face_upwind", Mu)
    # cell-centre planes (as in tile_planes.py)
    mdc, Mcc, pr, pp, rhoz = [], [], [], [], []
    for z in czl:
        c = np.where(cin & (np.abs(cc[:, 2] - z) < eps))[0]
        a = A_tot / len(c)
        mdc.append((rho[c] * U[c, 2]).sum() * a); Mcc.append((rho[c] * U[c, 2] ** 2).sum() * a)
        pr.append(prgh["internal"][c].mean()); pp.append(p["internal"][c].mean()); rhoz.append(rho[c].mean())
    add("md_cell", mdc); add("M_cell", Mcc); add("prgh", pr); add("p", pp); add("rho", rhoz)
    # side outflow per cell level (kg/s, positive leaves the aisle column)
    for nm, msk, sg in (("A", sideA, outA), ("B", sideB, outB), ("S", endS, outS), ("N", endN, outN)):
        row = []
        for z in czl:
            f = np.where(msk & (np.abs(fc[:, 2] - z) < eps))[0]
            row.append((ph[f] * sg[f]).sum())
        add("out_" + nm, row)
    add("m_in", [m_in])
    add("prgh_supply", [prgh["supply"].mean()]); add("p_supply", [p["supply"].mean()])
    add("prgh_supply_centre", [prgh["supply"][np.abs(fc[sup, 0] - 3.0) < 0.31].mean()])
    print(f"  t={t:g} m_in {m_in:.4f}  p_rgh supply {prgh['supply'].mean():.3f}", flush=True)

avg = {k: np.mean(v, axis=0) for k, v in acc.items()}
sd = {k: np.std(v, axis=0) for k, v in acc.items()}
F_layer = L["jet_force"] * h * A_tot
no_layer = L["rho_supply"] * L["q_supply"] * L["w_supply"]
out = dict(run=run, times=times, zface=zlev.tolist(), zcell=czl.tolist(), jet_force=L["jet_force"], jet_height=h,
           f_times_h=L["jet_force"] * h, F_layer=F_layer, no_layer=no_layer, target=no_layer + F_layer,
           **{k: v.tolist() for k, v in avg.items()}, sd={k: v.tolist() for k, v in sd.items()})
json.dump(out, open(HERE / f"raw_{run}.json", "w"), indent=1)

print(f"\nf*h = {L['jet_force'] * h:.3f} Pa, F_layer {F_layer:.2f} N, no-layer rho q w {no_layer:.2f} N, "
      f"target {no_layer + F_layer:.2f} N, m_in {avg['m_in'][0]:.4f}")
print("face planes: z, mdot, M central, M upwind")
for z, a, b, c in zip(zlev, avg["md_face"], avg["M_face_central"], avg["M_face_upwind"]):
    if z <= 1.2:
        print(f"  {z:.4f} {a:7.3f} {b:7.2f} {c:7.2f}")
print("cell levels: z, p_rgh-1e5 (sd over snapshots), p-1e5, mdot_cell, M_cell, out racks A+B, out ends S+N")
for i, z in enumerate(czl):
    if z <= 1.2:
        print(f"  {z:.4f} {avg['prgh'][i] - 1e5:8.3f} ({sd['prgh'][i]:.3f}) {avg['p'][i] - 1e5:8.3f} "
              f"{avg['md_cell'][i]:7.3f} {avg['M_cell'][i]:6.2f} {avg['out_A'][i] + avg['out_B'][i]:7.4f} "
              f"{avg['out_S'][i] + avg['out_N'][i]:7.4f}")
print(f"supply patch p_rgh mean {avg['prgh_supply'][0] - 1e5:.3f} (centre strip {avg['prgh_supply_centre'][0] - 1e5:.3f}),"
      f" p {avg['p_supply'][0] - 1e5:.3f}")
