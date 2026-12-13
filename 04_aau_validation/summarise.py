"""Collect runs/<name>/result.json into one table (markdown to stdout, or JSON with --json).

    python3 summarise.py                       # every run with a result
    python3 summarise.py aau_idle aau_p100     # these runs

The load response (protocol 5.2) pairs each loaded run with the idle run of the same settings (same physics hash
apart from the period) and compares the measured and model changes from idle at the rack-5 front top sensor, the
rack-5 rear grid and the other rack fronts.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def _g(s, k, f):
    return (s.get(k) or {}).get(f)


def row(res):
    s = res["scores"]
    alt = s.get("alternative_sensor_order", {})
    hb = res["heat_balance"]
    return dict(
        name=res["name"], period=res["period"], cells=res["cells"], inputs={k: v for k, v in res["inputs"].items()
                                                                            if k not in ("file_sha256",)},
        fcu_q_m3s=round(sum(f.get("q", 0.0) for f in res["fan_coils"]), 3), it_W=res["it_power_W"],
        heat_residual=hb.get("residual_fraction"),
        rack=dict(mae=_g(s, "rack_inlet_means_R2_R6", "mae"), bias=_g(s, "rack_inlet_means_R2_R6", "bias"),
                  rmse=_g(s, "rack_inlet_means_R2_R6", "rmse"), max=_g(s, "rack_inlet_means_R2_R6", "max_abs")),
        face=dict(mae=_g(s, "rack_inlet_face_means_R2_R6", "mae"), bias=_g(s, "rack_inlet_face_means_R2_R6", "bias")),
        fronts=dict(mae=_g(s, "rack_front_inlet", "mae"), bias=_g(s, "rack_front_inlet", "bias")),
        rears=dict(mae=_g(s, "rack_rear_outlet", "mae"), bias=_g(s, "rack_rear_outlet", "bias")),
        pole_T=dict(mae=_g(s, "room_vertical_profile_behind_racks", "mae"), bias=_g(s, "room_vertical_profile_behind_racks", "bias"),
                    mae_paper_order=(alt.get("room_vertical_profile_behind_racks") or {}).get("mae")),
        all_T=dict(mae=_g(s, "all_temperatures", "mae"), bias=_g(s, "all_temperatures", "bias"), n=_g(s, "all_temperatures", "n")),
        all_U=dict(mae=_g(s, "all_speeds", "mae"), bias=_g(s, "all_speeds", "bias"), n=_g(s, "all_speeds", "n"),
                   bias_with_k=_g(s, "all_speeds_with_k", "bias")),
        pole_U=dict(mae=_g(s, "room_vertical_profile_in_front_of_racks", "mae"),
                    bias=_g(s, "room_vertical_profile_in_front_of_racks", "bias"),
                    mae_paper_order=(alt.get("room_vertical_profile_in_front_of_racks") or {}).get("mae")),
        mount_U=dict(mae=_g(s, "rear_zone_below_fancoil_intake", "mae"), bias=_g(s, "rear_zone_below_fancoil_intake", "bias")),
        settled=(res["convergence"].get("settling") or {}).get("settled"),
        half_window_dT=res["convergence"]["max_half_window_change_T"],
        racks={k: dict(meas=v["measured"], model=v["model"], diff=v["diff"], face=v.get("model_face_mean"))
               for k, v in res["racks"].items()},
        sensors={r["name"]: dict(measured=r["measured"], model=r["model"], kind=r.get("kind")) for r in res["sensors"]},
    )


def response(loaded, idle):
    """Change from idle, measured and model."""
    def pick(r, test):
        names = [n for n in r["sensors"] if test(n) and r["sensors"][n]["kind"] == "validation"]
        return (float(np.mean([r["sensors"][n]["measured"] for n in names])),
                float(np.mean([r["sensors"][n]["model"] for n in names])))
    out = {}
    for label, test in (("rack-5 front top", lambda n: n == "Rack5 front 4"),
                        ("rack-5 rear grid", lambda n: n.startswith("Rack5 back")),
                        ("other rack fronts", lambda n: n.endswith(" front") and not n.startswith("Rack1"))):
        ml, cl = pick(loaded, test)
        mi, ci = pick(idle, test)
        out[label] = dict(measured=round(ml - mi, 3), model=round(cl - ci, 3), diff=round((cl - ci) - (ml - mi), 3))
    return out


def main(argv):
    as_json = "--json" in argv
    names = [a for a in argv if not a.startswith("--")]
    files = [HERE / "runs" / n / "result.json" for n in names] if names else sorted((HERE / "runs").glob("*/result.json"))
    rows = [row(json.loads(f.read_text())) for f in files if f.exists()]
    idle = {r["inputs"]["physics_sha256_without_period"]: r for r in rows
            if r["period"] == "idle" and r["inputs"].get("physics_sha256_without_period")}
    for r in rows:
        mate = idle.get(r["inputs"].get("physics_sha256_without_period"))
        r["load_response"] = response(r, mate) if (mate and r["period"] != "idle") else None
        r["load_response_vs"] = mate["name"] if (mate and r["period"] != "idle") else None
    if as_json:
        print(json.dumps(rows, indent=1))
        return
    f = lambda v: "" if v is None else (f"{v:+.2f}" if isinstance(v, float) and v < 0 else f"{v:.2f}" if isinstance(v, float) else str(v))
    head = ["run", "period", "mesh", "Q m3/s", "heat resid", "rack MAE", "rack bias", "rack RMSE", "rack max",
            "server-face MAE", "rears MAE", "pole-T MAE (paper order)", "all-T MAE", "all-T bias",
            "U bias", "pole-U MAE (paper order)", "mount-U bias", "settled"]
    print("| " + " | ".join(head) + " |")
    print("|" + "---|" * len(head))
    for r in rows:
        vals = [r["name"], r["period"], f(r["inputs"]["cell_size"]), f"{r['fcu_q_m3s']:.3f}",
                "" if r["heat_residual"] is None else f"{100 * r['heat_residual']:+.1f} %",
                f(r["rack"]["mae"]), f(r["rack"]["bias"]), f(r["rack"]["rmse"]), f(r["rack"]["max"]), f(r["face"]["mae"]),
                f(r["rears"]["mae"]), f"{f(r['pole_T']['mae'])} ({f(r['pole_T']['mae_paper_order'])})",
                f(r["all_T"]["mae"]), f(r["all_T"]["bias"]), f(r["all_U"]["bias"]),
                f"{f(r['pole_U']['mae'])} ({f(r['pole_U']['mae_paper_order'])})", f(r["mount_U"]["bias"]), str(r["settled"])]
        print("| " + " | ".join(vals) + " |")
    print()
    for r in rows:
        print(r["name"] + ": " + "  ".join(f"{k} {v['meas']:.2f}->{v['model']:.2f} ({v['diff']:+.2f})" for k, v in r["racks"].items()))
        if r["load_response"]:
            print("   change from idle (" + r["load_response_vs"] + "): " + "; ".join(
                f"{k}: measured {v['measured']:+.2f}, model {v['model']:+.2f}" for k, v in r["load_response"].items()))


if __name__ == "__main__":
    main(sys.argv[1:])
