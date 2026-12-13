"""Build the delivered-momentum table from planes.json (cell-centre planes) and the raw face-flux results."""
import json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
a = json.load(open(HERE / "planes.json"))
ref = a["leg100"]["profile"]
zr, Mr, mr = np.array(ref["z"]), np.array(ref["M"]), np.array(ref["mdot"])
ok = zr > 0.25                         # leg100 has no layer, but keep the same clean range for interpolation
ok = zr > 0.0
def leg100_at(z):
    return float(np.interp(z, zr[ok], Mr[ok])), float(np.interp(z, zr[ok], mr[ok]))
rows = []
# baseline-room reference: zero-force intercept of a straight line through base_t56, baseline, base_t25 (same mesh/z)
def base_ref(k):
    F = np.array([a[r]["F_layer"] for r in ("base_t56", "baseline", "base_t25")])
    M = np.array([a[r]["planes"][k]["M"] for r in ("base_t56", "baseline", "base_t25")])
    md = np.array([a[r]["planes"][k]["mdot"] for r in ("base_t56", "baseline", "base_t25")])
    s, i = np.polyfit(F, M, 1); s2, i2 = np.polyfit(F, md, 1)
    return float(i), float(s), float(i2)
for run in ["leg56", "legacy", "leg25", "leg25_h10", "leg25_h30", "leg25_c16", "leg25_m15", "leg25_m075",
            "baseline", "base_t56", "base_t25"]:
    r = a[run]
    for k, p in enumerate(r["planes"]):
        if run.startswith("leg"):
            Mref, mref = leg100_at(p["z"]); refname = "leg100 at the same height"
        else:
            Mref, slope, mref = base_ref(k); refname = "zero-force intercept of base_t56/baseline/base_t25"
        frac_emp = (p["M"] - Mref) / r["F_layer"]
        frac_formula = (p["M"] - r["no_layer"]) / (r["target_task"] - r["no_layer"])
        Ur = Mref / mref
        rows.append(dict(run=run, plane=p["name"], z=round(p["z"], 3), inside_layer=p["inside_layer"],
                         M=round(p["M"], 2), M_ref=round(Mref, 2), mdot=round(p["mdot"], 3), mdot_ref=round(mref, 3),
                         U_mom=round(p["U_mom"], 3), U_mom_ref=round(Ur, 3), mass_check=round(p["mass_check"], 3),
                         side_out_below=round(p["side_out_below"], 3), no_layer=round(r["no_layer"], 2),
                         target_task=round(r["target_task"], 2), F_layer=round(r["F_layer"], 2),
                         frac_emp=round(frac_emp, 4), frac_formula=round(frac_formula, 4),
                         dM_from_mass=round((p["mdot"] - mref) * Ur, 2), dM_from_speed=round(p["mdot"] * (p["U_mom"] - Ur), 2),
                         phi=r["open_fraction"], c=r["momentum_factor"], h=r["jet_height"], mesh=r["cell_size"], ref=refname))
for x in rows:
    print(f"{x['run']:>10s} {x['plane']:>22s} z={x['z']:.3f}{'*' if x['inside_layer'] else ' '} M {x['M']:5.2f} ref {x['M_ref']:5.2f} "
          f"F {x['F_layer']:5.2f} emp {100*x['frac_emp']:5.1f}%  formula {100*x['frac_formula']:6.1f}%  mdot {x['mdot']:.2f}/{x['mdot_ref']:.2f}"
          f" Umom {x['U_mom']:.3f}/{x['U_mom_ref']:.3f} dM mass {x['dM_from_mass']:+.2f} speed {x['dM_from_speed']:+.2f} check {x['mass_check']:+.2f}")
json.dump(rows, open(HERE / "table.json", "w"), indent=1)
