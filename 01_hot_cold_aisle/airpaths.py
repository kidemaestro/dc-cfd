"""Where does each rack's intake air come from?

The solver gives a temperature field, but temperature alone cannot say whose
exhaust a hot rack is breathing. This module answers that by following the
air: it takes the averaged mass fluxes through every cell face (the solver's
own `phi` field) and the turbulent mixing coefficient, and solves a few
"dye" transport problems on the same mesh with plain linear algebra.

  fresh      share of the air in a cell that came from the floor tiles and has
             not yet been through any rack (1 = pure supply air, 0 = all used)
  origin     for every rack: what share of its intake air last left rack j
             (a 16 x 16 table for the default room)
  bypass     share of the supply air that reaches the return without ever
             passing through a rack (wasted cooling)
  T_check    the temperature field re-solved here from the same fluxes and the
             same mixing coefficient, with a first-order scheme where the solver
             uses a second-order one. It checks that the solver's temperature
             field is consistent with its own flow field (energy equation, heat
             sources, averaging). It shares the flow field, the boundary
             conditions and the mixing coefficient with the solver, so it cannot
             detect an error in any of those. Agreement within about half a
             kelvin on inlet averages is what it can resolve.

Needs the raw OpenFOAM output, so it runs once, right after the solver; the
results are cached with the other numbers.
"""
import re
from pathlib import Path

import numpy as np

import foamcase


def _numbers(text, dtype=float):
    return np.array(text.split(), dtype=dtype)


def _list_file(path, dtype):
    """owner / neighbour style file: N ( v v v ... )"""
    txt = Path(path).read_text()
    m = re.search(r"\n(\d+)\s*\n\(\s*\n", txt)
    body = txt[m.end():txt.rindex(")")]
    return _numbers(body, dtype)


def _points(path):
    txt = Path(path).read_text()
    m = re.search(r"\n(\d+)\s*\n\(\s*\n", txt)
    body = txt[m.end():txt.rindex(")")].replace("(", " ").replace(")", " ")
    return _numbers(body).reshape(-1, 3)


def _faces(path):
    txt = Path(path).read_text()
    m = re.search(r"\n(\d+)\s*\n\(\s*\n", txt)
    body = txt[m.end():txt.rindex(")")]
    body = body.replace("4(", " ").replace(")", " ")
    return _numbers(body, int).reshape(-1, 4)                 # hexahedral mesh: every face is a quad


def _boundary(path):
    txt = Path(path).read_text()
    out = {}
    for name, blk in re.findall(r"\n\s*([A-Za-z_]\w*)\s*\{([^}]*)\}", txt):
        n, s = re.search(r"nFaces\s+(\d+)", blk), re.search(r"startFace\s+(\d+)", blk)
        if n and s:
            out[name] = (int(s.group(1)), int(n.group(1)))
    return out


def _internal(path):
    txt = Path(path).read_text()
    head = txt[:txt.index("boundaryField")]
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", head)
    if m:
        return _numbers(head[m.end():head.rindex(")")])
    return float(re.search(r"internalField\s+uniform\s+([-+\d.eE]+)", head).group(1))


def _patch(path, patch):
    txt = Path(path).read_text()
    txt = txt[txt.index("boundaryField"):]
    m = re.search(r"\b%s\s*\{" % re.escape(patch), txt)
    blk = txt[m.end():]
    blk = blk[:blk.index("}")]
    m = re.search(r"\bvalue\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(([^)]*)\)", blk)
    if m:
        return _numbers(m.group(2))
    m = re.search(r"\bvalue\s+uniform\s+([-+\d.eE]+)", blk)
    return float(m.group(1)) if m else 0.0


def compute(case, times, L, vtk_centres, max_cells=400_000):
    """Return a dict of air-path results, or None if they cannot be computed."""
    try:
        from scipy.sparse import coo_matrix, csr_matrix
        from scipy.sparse.linalg import LinearOperator, bicgstab, gmres, spilu, splu
    except ImportError:
        print("  (air-path analysis skipped: scipy is not installed)")
        return None
    case = Path(case)
    pm = case / "constant" / "polyMesh"
    n = len(vtk_centres)
    if n > max_cells or not (pm / "owner").exists():
        return None
    owner, neigh = _list_file(pm / "owner", int), _list_file(pm / "neighbour", int)
    pts, faces, bnd = _points(pm / "points"), _faces(pm / "faces"), _boundary(pm / "boundary")
    ni = len(neigh)
    p = pts[faces]
    fc = p.mean(axis=1)                                            # face centres
    Sf = 0.5 * np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 1])      # face area vectors (owner -> neighbour)
    area = np.linalg.norm(Sf[:ni], axis=1)
    # cell centres and volumes straight from the mesh (box cells)
    centres = np.zeros((n, 3)); count = np.zeros(n); volumes = np.zeros(n)
    flux = np.einsum("ij,ij->i", Sf, fc) / 3.0
    np.add.at(centres, owner, fc); np.add.at(count, owner, 1); np.add.at(volumes, owner, flux)
    np.add.at(centres, neigh, fc[:ni]); np.add.at(count, neigh, 1); np.add.at(volumes, neigh, -flux[:ni])
    centres /= count[:, None]
    if np.abs(centres - vtk_centres).max() > 1e-3:
        print("  (air-path analysis skipped: cell order of the reader differs from the mesh files)")
        return None
    dist = np.linalg.norm(centres[neigh] - centres[owner[:ni]], axis=1)

    # mass fluxes and mixing coefficient, averaged over the same snapshots as the result
    phi = np.zeros(ni); phi_s = 0; phi_r = 0; alphat = np.zeros(n)
    for t in times:
        d = case / f"{t:g}"
        phi += _internal(d / "phi") / len(times)
        phi_s = phi_s + np.asarray(_patch(d / "phi", "supply")) / len(times)
        phi_r = phi_r + np.asarray(_patch(d / "phi", "return")) / len(times)
        alphat += _internal(d / "alphat") / len(times)
    s0, sn = bnd["supply"]; r0, rn = bnd["return"]
    phi_s = np.broadcast_to(phi_s, (sn,)); phi_r = np.broadcast_to(phi_r, (rn,))
    own_s, own_r = owner[s0:s0 + sn], owner[r0:r0 + rn]

    # rack membership
    zone = np.full(n, -1)
    for i, r in enumerate(L["racks"]):
        inside = ((centres[:, 0] > r["x0"]) & (centres[:, 0] < r["x1"]) & (centres[:, 1] > r["y0"])
                  & (centres[:, 1] < r["y1"]) & (centres[:, 2] < r["z1"]))
        zone[inside] = i

    P, N = owner[:ni], neigh
    gamma = 0.5 * (alphat[P] + alphat[N]) + foamcase.MU / 0.71
    D_all = gamma * area / dist
    # Dye tracers: no mixing across the open front and rear faces of a rack. Air is carried through them,
    # so "has been through rack j" is decided by the flow alone and cannot leak upstream.
    D = D_all.copy()
    D[zone[P] != zone[N]] = 0.0
    out_P, out_N = np.maximum(phi, 0), np.maximum(-phi, 0)        # mass leaving P towards N, and N towards P
    rows = np.concatenate([P, P, N, N])
    cols = np.concatenate([P, N, N, P])
    diag = np.zeros(n)
    np.add.at(diag, own_r, np.maximum(phi_r, 0))                   # air leaving through the return
    np.add.at(diag, own_s, np.maximum(phi_s, 0))                   # (none in practice)
    inflow = np.zeros(n)                                           # mass entering through the supply tiles
    np.add.at(inflow, own_s, np.maximum(-phi_s, 0))
    back = np.zeros(n)                                             # any backflow through the return
    np.add.at(back, own_r, np.maximum(-phi_r, 0))

    def assemble(Dv, extra_diag=0.0):
        # row P:  (sum out + D) c_P - (in + D) c_N ...   (first-order upwind, conservative form)
        vals = np.concatenate([out_P + Dv, -(out_N + Dv), out_N + Dv, -(out_P + Dv)])
        M = coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsr()
        return M + csr_matrix((diag + extra_diag, (np.arange(n), np.arange(n))), shape=(n, n))

    A = assemble(D)

    free = zone < 0
    fidx, didx = np.flatnonzero(free), np.flatnonzero(~free)
    A_ff, A_fd = A[fidx][:, fidx].tocsc(), A[fidx][:, didx].tocsr()

    def solver(M):
        """Iterative solve (BiCGStab with an incomplete-LU preconditioner): fast and light on memory.
        Sealed aisles can stall it, so there are two fall-backs: GMRES from where BiCGStab stopped,
        then a direct factorisation (slow, a few GB of memory, always works)."""
        ilu = spilu(M, drop_tol=1e-5, fill_factor=12)
        pre = LinearOperator(M.shape, ilu.solve)
        direct = []

        def run(b):
            scale = np.linalg.norm(b) or 1.0
            x, info = bicgstab(M, b, M=pre, rtol=1e-10, atol=0.0, maxiter=500)
            if info == 0 or np.linalg.norm(b - M @ x) < 1e-8 * scale:
                return x
            if not np.all(np.isfinite(x)):
                x = None
            x, info = gmres(M, b, x0=x, M=pre, rtol=1e-10, atol=0.0, restart=60, maxiter=30)
            if info == 0 or np.linalg.norm(b - M @ x) < 1e-8 * scale:
                return x
            if not direct:
                direct.append(splu(M))
            return direct[0].solve(b)
        return run

    solve_free = solver(A_ff)

    def solve(dirichlet_values, source_free):
        c = np.zeros(n)
        c[didx] = dirichlet_values
        c[fidx] = solve_free(source_free - A_fd @ dirichlet_values)
        return c

    def intake_mean(field, r):
        in_yz = (centres[:, 1] > r["y0"]) & (centres[:, 1] < r["y1"]) & (centres[:, 2] < r["z1"])
        d_in = (centres[:, 0] - r["intake_x"]) * -r["direction"]
        front = in_yz & (d_in > 0)
        sel = front & (d_in < 1.5 * d_in[front].min())
        return float(np.average(field[sel], weights=volumes[sel]))      # layers differ in height

    # 1) fresh supply air: tiles = 1, anything that has been through a rack = 0
    fresh = solve(np.zeros(len(didx)), inflow[fidx])
    m_supply = float(np.maximum(-phi_s, 0).sum())
    bypass = float(np.sum(np.maximum(phi_r, 0) * fresh[own_r]) / m_supply)

    # 2) origin table: air that last left rack j
    racks = L["racks"]
    origin = np.zeros((len(racks), len(racks)))
    for j in range(len(racks)):
        if racks[j]["q"] <= 0:
            continue
        cj = solve((zone[didx] == j).astype(float), np.zeros(len(fidx)))
        origin[:, j] = [intake_mean(cj, r) for r in racks]
    fresh_in = [intake_mean(fresh, r) for r in racks]

    # 3) temperature re-solved on all cells: same fluxes, heat sources in the racks.
    # This one is the solver's energy equation, so heat does mix across the open rack faces, and into the
    # fixed-temperature supply opening (alphat on the patch, distance from the cell centre to the face).
    heat = np.zeros(n)
    for i, r in enumerate(racks):
        cells = zone == i
        heat[cells] = r["room_heat"] / foamcase.CP * volumes[cells] / volumes[cells].sum()
    a_s = 0.0
    for t in times:
        f = case / f"{t:g}" / "alphat"
        a_s = a_s + np.asarray(_patch(f, "supply")) / len(times)
    a_s = np.broadcast_to(a_s, (sn,))
    to_supply = np.zeros(n)
    np.add.at(to_supply, own_s, (a_s + foamcase.MU / 0.71) * np.linalg.norm(Sf[s0:s0 + sn], axis=1)
              / np.linalg.norm(centres[own_s] - fc[s0:s0 + sn], axis=1))
    theta = solver(assemble(D_all, to_supply).tocsc())(heat)   # temperature rise above supply; supply air enters at 0
    T_check = [intake_mean(theta, r) + L["t_supply"] - 273.15 for r in racks]

    return dict(fresh_cells=fresh.astype(np.float32), fresh_at_intake=[round(x, 4) for x in fresh_in],
                origin=np.round(origin, 4).tolist(), bypass=round(bypass, 4),
                T_check=[round(x, 3) for x in T_check], backflow_kg_s=float(back.sum()),
                supply_mixing_kw=round(float(foamcase.CP * np.sum(to_supply * theta) / 1000), 4))
