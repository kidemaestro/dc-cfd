#!/usr/bin/env python3
"""Export finished runs to compact files for the interactive 3D / 2D viewer.

    python3 export_view.py baseline legacy            # -> ../viewer/data/<name>.json
    python3 export_view.py "baseline=Title shown in the viewer|One line of explanation"

Each file holds the temperature and velocity fields resampled onto a regular
10 cm grid (8-bit), the room layout, the rack table and the run's checks.
"""
import argparse
import base64
import json
from pathlib import Path

import numpy as np
import pyvista as pv
import yaml

import foamcase
import post

HERE = Path(__file__).resolve().parent
T0, T1 = 15.0, 55.0      # deg C range mapped to 0..255
UMAX = 6.0               # m/s mapped to 127


def export(name, out_dir, h=0.1, title=None, blurb=None):
    case = HERE / "runs" / name
    P = yaml.safe_load(open(case / "params_used.yaml"))
    L = foamcase.layout(P)
    mesh, ret, meta = post.load(case, L, P)

    sx, sy, sz = L["size"]
    n = [int(round(s / h)) for s in (sx, sy, sz)]
    d = [s / k for s, k in zip((sx, sy, sz), n)]
    ax = [(np.arange(k) + 0.5) * dd for k, dd in zip(n, d)]
    zz, yy, xx = np.meshgrid(ax[2], ax[1], ax[0], indexing="ij")          # x fastest
    probe = pv.PolyData(np.column_stack([xx.ravel(), yy.ravel(), zz.ravel()])).sample(mesh)   # value of the containing cell
    T = np.asarray(probe.point_data["T"]) - 273.15
    U = np.asarray(probe.point_data["U"])
    Tq = np.clip(np.round((T - T0) / (T1 - T0) * 255), 0, 255).astype(np.uint8)
    Uq = np.clip(np.round(U / UMAX * 127), -127, 127).astype(np.int8)
    fresh = None
    if "fresh" in probe.point_data:
        fresh = np.clip(np.round(np.asarray(probe.point_data["fresh"]) * 255), 0, 255).astype(np.uint8)

    rows = post.rack_metrics(mesh, L, P)
    stats = post.snapshot_stats(meta, len(rows))
    for r, sh in zip(rows, stats["inlet_hot"]):
        r["inlet_hot_spread"], r["inlet_hot_se"] = sh["range"], sh["se"]
    chk = post.energy_check(ret, L, meta, mesh)
    room = post.room_metrics(rows, L, P, chk)
    room.update(post.limit_counts(rows, *post.limits(P)[:2]))
    paths = meta.get("airpaths") or {}
    racks = []
    for i, (r, m) in enumerate(zip(L["racks"], rows)):
        racks.append(dict(
            id=m["rack"], row=r["row"], pos=r["pos"], label=r["label"], special=r["special"],
            x0=r["x0"], x1=r["x1"], y0=r["y0"], y1=r["y1"], z1=r["z1"], dir=r["direction"],
            power_kw=r["power"] / 1000, liquid_fraction=r["liquid_fraction"], rear_door_fraction=r["rear_door_fraction"],
            fresh=(paths.get("fresh_at_intake") or [None] * len(rows))[i],
            t_check=(paths.get("T_check") or [None] * len(rows))[i],
            **{k: round(float(v), 3) for k, v in m.items()
               if isinstance(v, (float, np.floating)) and k != "power_kw"},
        ))
    rec, allow, cls = post.limits(P)
    doc = dict(
        name=name, title=title or name, blurb=blurb or "",
        size=[sx, sy, sz], n=n, d=d, t_range=[T0, T1], umax=UMAX,
        racks=racks,
        supply=dict(temp_c=P["cooling"]["supply_temp_c"], flow=L["q_supply"], rects=L["supply_rects"],
                    open_fraction=L["open_fraction"], plenum_pa=round(L["plenum_pa"], 1)),
        returns=L["return_rects"],
        panels=[list(b) for kind, b in L["baffles"] if kind == "containment"], containment=L["containment"],
        demand=L["q_racks"], it_kw=L["power"] / 1000, air_kw=L["room_heat"] / 1000, cells=int(mesh.n_cells),
        cell_size=float(P["mesh"]["cell_size"]),
        limits=dict(rec=rec, allow=allow, cls=cls),
        checks={k: (v if isinstance(v, bool) else [round(float(x), 3) for x in v] if isinstance(v, list)
                    else round(float(v), 3)) for k, v in chk.items()},
        band_m=float((P.get("plots") or {}).get("inlet_band_m", 0.4)),
        room={k: (round(float(v), 3) if isinstance(v, (float, np.floating)) else v) for k, v in room.items()},
        origin=paths.get("origin"), bypass=paths.get("bypass"),
        iterations=meta.get("averaged_iterations"), startup=post.settling(meta),
        T=base64.b64encode(Tq.tobytes()).decode(), U=base64.b64encode(Uq.tobytes()).decode(),
        F=base64.b64encode(fresh.tobytes()).decode() if fresh is not None else None,
    )
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{name}.json"
    path.write_text(json.dumps(doc))
    print(f"  {name}: grid {n}, {path.stat().st_size / 1e6:.2f} MB")
    return dict(name=name, title=doc["title"], blurb=doc["blurb"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", help="run names, optionally name=Title text")
    ap.add_argument("--out", default=str(HERE.parent / "viewer" / "data"))
    args = ap.parse_args()
    out = Path(args.out)
    index = []
    for item in args.runs:
        name, _, rest = item.partition("=")
        title, _, blurb = rest.partition("|")
        index.append(export(name, out, title=title or None, blurb=blurb or None))
    (out / "index.json").write_text(json.dumps(index, indent=1))


if __name__ == "__main__":
    main()
