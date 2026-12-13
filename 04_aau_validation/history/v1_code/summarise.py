"""Collect runs/<name>/result.json into one table (markdown to stdout, JSON with --json).

    python3 summarise.py x01_idle x01_idle_tm ...     # or no names for every run with a result
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def row(res):
    s = res["scores"]
    q = sum(f.get("q", 0.0) for f in res["fan_coils"])
    g = lambda k: s.get(k, {})
    alt = s.get("alternative_sensor_order", {})
    return dict(
        name=res["name"], period=res["period"], cells=res["cells"], airflow=res["inputs"]["fan_coils"],
        supply_T=res["inputs"]["supply_temperature"], scale=res["inputs"]["airflow_scale"],
        fcu_q_m3s=round(q, 3), it_W=res["it_power_W"], heat_out_W=round(res["heat_balance"]["total_heat_W"], 0),
        rack_mae=g("rack_inlet_means_R2_R6").get("mae"), rack_bias=g("rack_inlet_means_R2_R6").get("bias"),
        rack_max=g("rack_inlet_means_R2_R6").get("max_abs"),
        face_mae=g("rack_inlet_face_means_R2_R6").get("mae"), face_bias=g("rack_inlet_face_means_R2_R6").get("bias"),
        front_mae=g("rack_front_inlet").get("mae"), front_bias=g("rack_front_inlet").get("bias"),
        rear_mae=g("rack_rear_outlet").get("mae"), rear_bias=g("rack_rear_outlet").get("bias"),
        pole_mae=g("room_vertical_profile_behind_racks").get("mae"),
        pole_bias=g("room_vertical_profile_behind_racks").get("bias"),
        allT_mae=g("all_temperatures").get("mae"), allT_bias=g("all_temperatures").get("bias"),
        allT_n=g("all_temperatures").get("n"),
        U_mae=g("all_speeds").get("mae"), U_bias=g("all_speeds").get("bias"), U_n=g("all_speeds").get("n"),
        Upole_mae=g("room_vertical_profile_in_front_of_racks").get("mae"),
        Upole_bias=g("room_vertical_profile_in_front_of_racks").get("bias"),
        Umount_mae=g("rear_zone_below_fancoil_intake").get("mae"),
        Umount_bias=g("rear_zone_below_fancoil_intake").get("bias"),
        alt_order={k: dict(mae=v.get("mae"), bias=v.get("bias")) for k, v in alt.items()},
        settled=(res["convergence"].get("settling") or {}).get("settled"),
        half_window_dT=res["convergence"]["max_half_window_change_T"],
        racks={k: dict(meas=v["measured"], model=v["model"], diff=v["diff"], face=v.get("model_face_mean"))
               for k, v in res["racks"].items()},
    )


def main(argv):
    as_json = "--json" in argv
    names = [a for a in argv if not a.startswith("--")]
    files = [HERE / "runs" / n / "result.json" for n in names] if names else sorted((HERE / "runs").glob("*/result.json"))
    rows = [row(json.loads(f.read_text())) for f in files if f.exists()]
    if as_json:
        print(json.dumps(rows, indent=1))
        return
    f2 = lambda v: "" if v is None else f"{v:+.2f}" if isinstance(v, float) and v < 0 else f"{v:.2f}" if isinstance(v, float) else str(v)
    head = ["run", "Q m3/s", "heat out W", "rack MAE", "rack bias", "face MAE", "rear MAE", "rear bias", "pole MAE",
            "all-T MAE", "all-T bias", "U MAE", "U bias", "settled", "half-win K"]
    print("| " + " | ".join(head) + " |")
    print("|" + "---|" * len(head))
    for r in rows:
        vals = [r["name"], f"{r['fcu_q_m3s']:.3f}", f"{r['heat_out_W']:.0f} / {r['it_W']:.0f}", f2(r["rack_mae"]),
                f2(r["rack_bias"]), f2(r["face_mae"]), f2(r["rear_mae"]), f2(r["rear_bias"]), f2(r["pole_mae"]),
                f2(r["allT_mae"]), f2(r["allT_bias"]), f2(r["U_mae"]), f2(r["U_bias"]), str(r["settled"]),
                f2(r["half_window_dT"])]
        print("| " + " | ".join(vals) + " |")
    print()
    for r in rows:
        print(r["name"], " ".join(f"{k}: {v['meas']:.2f}->{v['model']:.2f} ({v['diff']:+.2f})" for k, v in r["racks"].items()))


if __name__ == "__main__":
    main(sys.argv[1:])
