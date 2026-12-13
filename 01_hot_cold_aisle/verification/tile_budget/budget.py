"""Momentum budget of the jet layer from raw output: face-interpolated p_rgh at face levels, z-momentum through
the sides, and k in the aisle (read only). Usage: budget.py <run> <t...>"""
import json, os, sys
from pathlib import Path
import numpy as np, yaml
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); STEP1 = Path(os.environ.get("DC_CFD_STEP1", Path(__file__).resolve().parents[2])); sys.path.insert(1, str(STEP1))
sys.dont_write_bytecode = True
import foamcase, foamread as fr
run = sys.argv[1]; times = sys.argv[2:]
case = STEP1 / "runs" / run
pf = case / "params_used.yaml"
if not pf.exists(): pf = STEP1 / "runs" / "m15" / "params_used.yaml"
L = foamcase.layout(yaml.safe_load(open(pf)))
xs, ys, n, h = L["xs"], L["ys"], L["n"], L["jet_height"]
pm = case / "constant" / "polyMesh"
pts = fr.read_points(pm / "points"); faces = fr.read_faces(pm / "faces")
own = fr.read_labels(pm / "owner"); nei = fr.read_labels(pm / "neighbour"); bnd = fr.read_boundary(pm / "boundary")
nI = len(nei); nC = own.max() + 1
fc = pts[faces].mean(1)
Sf = 0.5 * np.cross(pts[faces[:, 2]] - pts[faces[:, 0]], pts[faces[:, 3]] - pts[faces[:, 1]])
cc = np.zeros((nC, 3)); cnt = np.zeros(nC)
np.add.at(cc, own, fc); np.add.at(cnt, own, 1); np.add.at(cc, nei, fc[:nI]); np.add.at(cnt, nei, 1); cc /= cnt[:, None]
eps = 1e-4; fi = np.arange(len(faces)); nrm = np.linalg.norm(Sf, axis=1)
inx = (fc[:, 0] > xs[2] + eps) & (fc[:, 0] < xs[3] - eps); iny = (fc[:, 1] > ys[1] + eps) & (fc[:, 1] < ys[n + 1] - eps)
horiz = (np.abs(Sf[:, 2]) > 0.9 * nrm) & inx & iny & (fi < nI)
side_x = (np.abs(Sf[:, 0]) > 0.9 * nrm) & iny & (fi < nI) & ((np.abs(fc[:, 0] - xs[2]) < eps) | (np.abs(fc[:, 0] - xs[3]) < eps))
side_y = (np.abs(Sf[:, 1]) > 0.9 * nrm) & inx & (fi < nI) & ((np.abs(fc[:, 1] - ys[1]) < eps) | (np.abs(fc[:, 1] - ys[n + 1]) < eps))
# outward sign: aisle cell is owner or neighbour?
cin = (cc[:, 0] > xs[2]) & (cc[:, 0] < xs[3]) & (cc[:, 1] > ys[1]) & (cc[:, 1] < ys[n + 1])
s0, ns = bnd["supply"]; sup = np.arange(s0, s0 + ns)
zl = np.unique(np.round(fc[horiz, 2], 4)); zl = zl[zl < 0.7]
A = (xs[3] - xs[2]) * (ys[n + 1] - ys[1])
res = []
for t in times:
    td = case / t
    phi = fr.read_field(td / "phi", ["supply"]); prgh = fr.read_field(td / "p_rgh", ["supply"])
    U = fr.read_field(td / "U", ["supply"])["internal"]; k = fr.read_field(td / "k")["internal"]
    ph = phi["internal"]
    row = dict(t=t, prgh_floor=float(prgh["supply"].mean() - 1e5),
               M_in=float((-phi["supply"] * 1.0).sum() * L["w_supply"]))
    lev = []
    for z in [0.0] + list(zl):
        if z == 0.0:
            continue
        f = np.where(horiz & (np.abs(fc[:, 2] - z) < eps))[0]
        o, nb = own[f], nei[f]
        do = np.abs(cc[o, 2] - z); dn = np.abs(cc[nb, 2] - z); wo = dn / (do + dn)
        pf_ = wo * prgh["internal"][o] + (1 - wo) * prgh["internal"][nb]
        sg = np.sign(Sf[f, 2]); fl = ph[f] * sg
        Uzf = wo * U[o, 2] + (1 - wo) * U[nb, 2]
        lev.append(dict(z=float(z), prgh=float(pf_.mean() - 1e5), mdot=float(fl.sum()), M_lin=float((fl * Uzf).sum())))
    row["levels"] = lev
    # side z-momentum leaving the layer column (0..h)
    out = 0.0; mout = 0.0
    for msk in (side_x, side_y):
        f = np.where(msk & (fc[:, 2] < h))[0]
        o, nb = own[f], nei[f]
        sgn = np.where(cin[o], 1.0, -1.0)          # phi>0 owner->neighbour; leaving the aisle if owner is the aisle cell
        fl = ph[f] * sgn
        Uzf = 0.5 * (U[o, 2] + U[nb, 2])
        out += (fl * Uzf).sum(); mout += fl.sum()
    row["side_zmom_out_layer"] = float(out); row["side_mass_out_layer"] = float(mout)
    # k in the aisle by cell level
    kz = []
    for z in np.unique(np.round(cc[cin, 2], 4)):
        if z > 1.2: break
        c = np.where(cin & (np.abs(cc[:, 2] - z) < eps))[0]
        kz.append((float(z), float(k[c].mean()), float(U[c, 2].mean())))
    row["k_profile"] = kz
    res.append(row)
    print("t", t, "p_rgh floor", round(row["prgh_floor"], 3), "M_in", round(row["M_in"], 3),
          "side out (layer): mass", round(mout, 3), "z-mom", round(out, 3))
    for l in lev:
        print("   face z=%.4f p_rgh %.3f mdot %.3f M_lin %.3f" % (l["z"], l["prgh"], l["mdot"], l["M_lin"]))
    print("   k profile (z, k, mean Uz):", [(round(a, 3), round(b, 4), round(c, 3)) for a, b, c in kz[:8]])
# budget with the last time given
r = res[-1]
top = [l for l in r["levels"] if abs(l["z"] - h) < 1e-3][0]
F = L["jet_force"] * h * A
dp = top["prgh"] - r["prgh_floor"]
print(f"\nlayer budget ({run}, t={r['t']}): body force {F:.2f} N; pressure step across layer {dp:.3f} Pa "
      f"(f*h = {L['jet_force'] * h:.3f}) -> {dp * A:.2f} N = {100 * dp * A / F:.1f} % of the force")
print(f"  momentum out top {top['M_lin']:.2f} - in {r['M_in']:.2f} + side {r['side_zmom_out_layer']:.2f} = "
      f"{top['M_lin'] - r['M_in'] + r['side_zmom_out_layer']:.2f} N ; force - pressure = {F - dp * A:.2f} N")
json.dump(res, open(HERE / f"budget_{run}.json", "w"), indent=1)
