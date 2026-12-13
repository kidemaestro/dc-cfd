"""Vertical momentum flux and mass flux over the cold-aisle floor area, from the time-averaged fields
(result.vtu) of each run. Read only. Run:
    python3 -B tile_planes.py [RUN ...]
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import pyvista as pv
import yaml

STEP1 = Path(os.environ.get("DC_CFD_STEP1", Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(STEP1))
sys.dont_write_bytecode = True
import foamcase  # noqa: E402

OUT = Path(__file__).resolve().parent
RUNS = ["leg100", "leg56", "legacy", "leg25", "leg25_h10", "leg25_h30", "leg25_c16", "leg25_m15",
        "leg25_m075", "baseline", "base_t56", "base_t25", "m15", "m075"]
P_ATM, R_AIR = 1.0e5, 287.0


def grid(run):
    """Cell fields of a run on a structured (i, j, k) array, plus layout."""
    P = yaml.safe_load(open(STEP1 / "runs" / run / "params_used.yaml"))
    L = foamcase.layout(P)
    m = pv.read(STEP1 / "runs" / run / "result.vtu")
    c = np.asarray(m.cell_centers().points, dtype=float)
    T = np.asarray(m.cell_data["T"], dtype=float)
    U = np.asarray(m.cell_data["U"], dtype=float)
    axes = [np.unique(np.round(c[:, a], 4)) for a in range(3)]
    idx = [np.searchsorted(axes[a], np.round(c[:, a], 4)) for a in range(3)]
    shape = tuple(len(a) for a in axes)
    assert np.prod(shape) == len(c), (run, shape, len(c))
    Tg = np.full(shape, np.nan); Ug = np.full(shape + (3,), np.nan)
    Tg[idx[0], idx[1], idx[2]] = T
    Ug[idx[0], idx[1], idx[2]] = U
    # cell edges along each axis from the centres (uniform within blocks; the mesh nodes are known)
    return P, L, axes, Tg, Ug


def edges_from_centres(cen, nodes):
    """Cell edges: walk from 0, each cell is twice the distance from its lower edge to its centre."""
    e = [0.0]
    for x in cen:
        e.append(e[-1] + 2 * (x - e[-1]))
    e = np.array(e)
    return e


def analyse(run):
    P, L, (xc, yc, zc), Tg, Ug = grid(run)
    xs, ys, zs = L["xs"], L["ys"], L["zs"]
    n = L["n"]
    xe, ye, ze = (edges_from_centres(a, None) for a in (xc, yc, zc))
    dx, dy, dz = np.diff(xe), np.diff(ye), np.diff(ze)
    ia = np.where((xc > xs[2]) & (xc < xs[3]))[0]
    ja = np.where((yc > ys[1]) & (yc < ys[n + 1]))[0]
    A_cells = np.outer(dx[ia], dy[ja])
    A = A_cells.sum()
    tile_area = L["supply_rects"][0][2] - L["supply_rects"][0][0]
    tile_area *= L["supply_rects"][0][3] - L["supply_rects"][0][1]
    rho_s, q, w = L["rho_supply"], L["q_supply"], L["w_supply"]
    phi, c, h = L["open_fraction"], L["momentum_factor"], L["jet_height"]
    m_in = rho_s * q
    no_layer = rho_s * q * w
    F_layer = L["jet_force"] * h * tile_area                 # impulse the body force applies, N
    target = no_layer + F_layer                               # = rho q w (1 + c (1/phi - 1))
    target_task = rho_s * q * w / phi * c                     # rho q w / phi * c (equal to target when c = 1)

    sub_T = Tg[np.ix_(ia, ja)]                                # (ni, nj, nz)
    sub_U = Ug[np.ix_(ia, ja)]
    rho = P_ATM / (R_AIR * sub_T)
    Uz = sub_U[..., 2]
    M_z = np.einsum("ij,ijk->k", A_cells, rho * Uz ** 2)      # momentum flux at each cell-centre level
    Mup_z = np.einsum("ij,ijk->k", A_cells, rho * Uz * np.abs(Uz))
    md_z = np.einsum("ij,ijk->k", A_cells, rho * Uz)
    mdup_z = np.einsum("ij,ijk->k", A_cells, rho * np.clip(Uz, 0, None))
    Adown_z = np.einsum("ij,ijk->k", A_cells, (Uz < 0).astype(float)) / A
    Tmean_z = np.einsum("ij,ijk->k", A_cells, sub_T) / A - 273.15

    # side faces of the aisle column: rack fronts (x = xs[2], xs[3]) and the two open ends (y = ys[1], ys[n+1])
    i0, i1 = ia[0], ia[-1]
    j0, j1 = ja[0], ja[-1]

    def face_rhoU(i_in, i_out, j_sel, comp, axis):
        # linear interpolation between the aisle cell and the neighbour outside (uniform spacing)
        if axis == 0:
            U1, U2 = Ug[i_in][j_sel], Ug[i_out][j_sel]
            T1, T2 = Tg[i_in][j_sel], Tg[i_out][j_sel]
        else:
            U1, U2 = Ug[:, i_in][ia], Ug[:, i_out][ia]
            T1, T2 = Tg[:, i_in][ia], Tg[:, i_out][ia]
        Uf = 0.5 * (U1 + U2)
        rf = P_ATM / (R_AIR * 0.5 * (T1 + T2))
        return rf * Uf[..., comp], Uf, 0.5 * (T1 + T2)

    # outflow per z cell (kg/s), positive = leaves the aisle column
    rA, _, TA = face_rhoU(i0, i0 - 1, ja, 0, 0)               # x = xs[2] face, rack A front; outflow if Ux < 0
    rB, _, TB = face_rhoU(i1, i1 + 1, ja, 0, 0)               # x = xs[3], rack B front; outflow if Ux > 0
    rS, US, TS = face_rhoU(j0, j0 - 1, None, 1, 1)            # y = ys[1] end; outflow if Uy < 0
    rN, UN, TN = face_rhoU(j1, j1 + 1, None, 1, 1)            # y = ys[n+1] end; outflow if Uy > 0
    out_A = -(rA * dy[ja][:, None]).sum(0) * dz
    out_B = (rB * dy[ja][:, None]).sum(0) * dz
    out_S = -(rS * dx[ia][:, None]).sum(0) * dz
    out_N = (rN * dx[ia][:, None]).sum(0) * dz
    # end inflow and outflow split, and the temperature of what comes in at the ends
    in_S = (np.clip(rS, 0, None) * dx[ia][:, None]).sum(0) * dz
    in_N = (np.clip(-rN, 0, None) * dx[ia][:, None]).sum(0) * dz
    inT_S = (np.clip(rS, 0, None) * dx[ia][:, None] * (TS - 273.15)).sum(0) * dz
    inT_N = (np.clip(-rN, 0, None) * dx[ia][:, None] * (TN - 273.15)).sum(0) * dz

    def level(zt):
        k = int(np.argmin(np.abs(zc - zt) - 1e-9 * zc))       # nearest; on a tie the upper one
        return k

    k_top = int(np.searchsorted(zc, h))                       # first cell centre above the layer
    planes = [("layer top + half cell", k_top)] + [(f"{zt:.1f} m", level(zt)) for zt in (0.3, 0.5, 1.0)]
    res = dict(run=run, open_fraction=phi, momentum_factor=c, jet_height=h, cell_size=P["mesh"]["cell_size"],
               special_racks=len(P.get("special_racks") or []), tile_area=tile_area, A_plane=A, rho_supply=rho_s,
               q=q, w=w, m_in=m_in, no_layer=no_layer, F_layer=F_layer, target=target, target_task=target_task,
               jet_force=L["jet_force"], hottest=None, planes=[])
    rj = json.load(open(STEP1 / "runs" / run / "result.json"))
    res["hottest"] = (rj["room"]["hottest_rack"], rj["room"]["hottest_inlet_c"])
    res["racks_inlet_hot"] = {r["rack"]: round(r["inlet_hot"], 2) for r in rj["racks"]}
    res["racks_bands"] = {r["rack"]: r["inlet_bands"] for r in rj["racks"]}
    res["racks_flow"] = {r["rack"]: round(r["flow_m3s"], 4) for r in rj["racks"]}
    res["bypass_fraction"] = rj["room"].get("bypass_fraction")
    for name, k in planes:
        side_below = (out_A + out_B + out_S + out_N)[:k].sum() + (out_A + out_B + out_S + out_N)[k] * 0.5
        res["planes"].append(dict(
            name=name, k=k, z=float(zc[k]), inside_layer=bool(zc[k] < h), M=float(M_z[k]), M_signed=float(Mup_z[k]),
            mdot=float(md_z[k]), mdot_up=float(mdup_z[k]), frac_area_down=float(Adown_z[k]),
            side_out_below=float(side_below), mass_check=float(m_in - side_below - md_z[k]),
            U_mom=float(M_z[k] / md_z[k]), beta=float(M_z[k] * A * (rho[..., k].mean()) / md_z[k] ** 2),
            extra_fraction=float((M_z[k] - no_layer) / (target - no_layer)) if target > no_layer else None,
            T_mean=float(Tmean_z[k])))
    res["profile"] = dict(z=zc.tolist(), dz=dz.tolist(), M=M_z.tolist(), mdot=md_z.tolist(), mdot_up=mdup_z.tolist(),
                          frac_down=Adown_z.tolist(), T=Tmean_z.tolist(), out_A=out_A.tolist(), out_B=out_B.tolist(),
                          out_S=out_S.tolist(), out_N=out_N.tolist(), in_S=in_S.tolist(), in_N=in_N.tolist(),
                          inT_S=inT_S.tolist(), inT_N=inT_N.tolist())
    return res


if __name__ == "__main__":
    runs = sys.argv[1:] or RUNS
    allres = {}
    for r in runs:
        if not (STEP1 / "runs" / r / "result.vtu").exists():
            print("missing", r); continue
        allres[r] = analyse(r)
        a = allres[r]
        print(f"\n== {r}: phi {a['open_fraction']} c {a['momentum_factor']} h {a['jet_height']} mesh {a['cell_size']} "
              f"A {a['tile_area']:.3f}/{a['A_plane']:.3f} rho {a['rho_supply']:.4f} q {a['q']} w {a['w']:.4f} "
              f"m_in {a['m_in']:.3f}  no_layer {a['no_layer']:.2f} N  target {a['target']:.2f} N (task formula "
              f"{a['target_task']:.2f})  F_layer {a['F_layer']:.2f} N  hottest {a['hottest']}")
        for p in a["planes"]:
            print(f"   {p['name']:>22s} z={p['z']:.3f}{' (in layer)' if p['inside_layer'] else ''}: M {p['M']:.2f} N "
                  f"(signed {p['M_signed']:.2f})  mdot {p['mdot']:.3f} (up {p['mdot_up']:.3f}) side-out below "
                  f"{p['side_out_below']:.3f} check {p['mass_check']:+.3f}  U_mom {p['U_mom']:.3f}  beta {p['beta']:.2f} "
                  f" down-area {100 * p['frac_area_down']:.0f}%  extra {p['extra_fraction']}")
    json.dump(allres, open(OUT / "planes.json", "w"), indent=1)
