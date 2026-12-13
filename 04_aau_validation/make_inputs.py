#!/usr/bin/env python3
"""Measured steady-window means and boundary values for the Aalborg (AAU) server-room validation.

    python3 -I make_inputs.py /path/to/zenodo_21262042_files

Reads the per-period CSV files of the Zenodo record "A Danish high-resolution dataset for a server room:
airflow, air temperature and power measurements" (doi 10.5281/zenodo.21262042, v5, CC BY 4.0, Melgaard,
Juul, Nielsen, Jensen) and writes data/measured_<period>.json: the mean, standard deviation and the standard
deviation of 10-minute means of every channel over a 6-hour steady window, plus the fan-coil values the model
takes as inputs (supply temperature, jet speed, the airflow implied by the energy balance).

Only the data files are read; nothing in the data folder is executed. Uses the standard library and numpy.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

# 6-hour steady windows: the latest window that passes the drift tests (power, rack-5 rear, fan-coil supply and
# return, rack fronts, gradient pole), with no damper opening and no air-speed gap. See README.
WINDOWS = {
    "idle": ("idle_period_1", "2024-09-17 02:10:00", "2024-09-17 08:10:00"),
    "p25": ("25_percent_load_period", "2024-09-18 04:40:00", "2024-09-18 10:40:00"),
    "p50": ("50_percent_load_period", "2024-09-19 02:40:00", "2024-09-19 08:40:00"),
    "p75": ("75_percent_load_period", "2024-09-20 03:40:00", "2024-09-20 09:40:00"),
    "p100": ("100_percent_load_period", "2024-09-23 02:20:00", "2024-09-23 08:20:00"),
}
FCU = {   # unit: (jet anemometer column, supply-face PT100 columns, return-face PT100 column)
    "wall": ("velocity 1", ("Temperature mod 8 ch 2", "Temperature mod 8 ch 1"), "Temperature mod 3 ch 2"),
    "window": ("velocity 12", ("Temperature mod 8 ch 4", "Temperature mod 8 ch 3"), "Temperature mod 3 ch 1"),
}
CP = 1005.0                # J/(kg K), as in the solver


def rho(t_c):
    return 1.0e5 / (287.0 * (t_c + 273.15))   # ideal gas at the solver's reference pressure


def read_window(path, t0, t1):
    """Rows with t0 <= time < t1 (ISO strings compare in time order); duplicate time stamps keep the first row."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        r = csv.reader(f)
        head = [h.strip() for h in next(r)]
        times, rows, seen = [], [], set()
        for row in r:
            t = row[0].strip()
            if not (t0 <= t < t1) or t in seen:
                continue
            seen.add(t)
            try:
                vals = [float(v) if v.strip() not in ("", "nan", "NaN") else np.nan for v in row[1:]]
            except ValueError:
                continue
            times.append(t)
            rows.append(vals)
    a = np.array(rows, dtype=float)
    return head[1:], times, a


def seconds(times):
    import datetime as dt
    t0 = dt.datetime.fromisoformat(times[0])
    return np.array([(dt.datetime.fromisoformat(t) - t0).total_seconds() for t in times])


def stats(sec, v):
    ok = np.isfinite(v)
    sec, v = sec[ok], v[ok]
    bins = (sec // 600).astype(int)
    m10 = np.array([v[bins == b].mean() for b in np.unique(bins)])
    return dict(mean=round(float(v.mean()), 4), std=round(float(v.std()), 4),
                std_10min_means=round(float(m10.std(ddof=1)), 4), n=int(v.size))


def on_grid(sec, v, grid):
    """Mean of the samples in each 10-s bin of grid (NaN where empty)."""
    idx = np.searchsorted(grid, sec, side="right") - 1
    out = np.full(grid.size, np.nan)
    s = np.bincount(idx[idx >= 0], weights=v[idx >= 0], minlength=grid.size)
    c = np.bincount(idx[idx >= 0], minlength=grid.size)
    out[c > 0] = s[c > 0] / c[c > 0]
    return out


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    src = Path(sys.argv[1])
    out_dir = HERE / "data"
    out_dir.mkdir(exist_ok=True)
    for key, (stem, t0, t1) in WINDOWS.items():
        th, tt, ta = read_window(src / f"AAU_temperature_and_power_use_{stem}.csv", t0, t1)
        vh, vt, va = read_window(src / f"AAU_air_speed_{stem}.csv", t0, t1)
        import datetime as dt
        base = dt.datetime.fromisoformat(t0)
        ts = np.array([(dt.datetime.fromisoformat(t) - base).total_seconds() for t in tt])
        vs = np.array([(dt.datetime.fromisoformat(t) - base).total_seconds() for t in vt])
        channels = {}
        for i, h in enumerate(th):
            channels[h] = stats(ts, ta[:, i])
        for i, h in enumerate(vh):
            channels[h] = stats(vs, va[:, i])

        grid = np.arange(0.0, 6 * 3600.0, 10.0)
        fcu = {}
        q_terms = []
        for unit, (vcol, fcols, bcol) in FCU.items():
            u = on_grid(vs, va[:, vh.index(vcol)], grid)
            tf = np.nanmean([on_grid(ts, ta[:, th.index(c)], grid) for c in fcols], axis=0)
            tb = on_grid(ts, ta[:, th.index(bcol)], grid)
            ok = np.isfinite(u) & np.isfinite(tf) & np.isfinite(tb)
            u, tf, tb = u[ok], tf[ok], tb[ok]
            fcu[unit] = dict(
                jet_speed_mean=round(float(u.mean()), 4),
                # momentum-weighted speed: mean(u^2)/mean(u). If the unit's flow is proportional to the jet speed,
                # this is the discharge speed that carries the time-mean momentum flux with the time-mean flow.
                jet_speed_momentum=round(float((u * u).mean() / u.mean()), 4),
                supply_T_time_mean=round(float(tf.mean()), 4),
                supply_T_speed_weighted=round(float((u * tf).sum() / u.sum()), 4),
                return_T_time_mean=round(float(tb.mean()), 4),
                return_T_speed_weighted=round(float((u * tb).sum() / u.sum()), 4),
                n_10s_bins=int(ok.sum()),
            )
        p = {c: channels[f"Power Ch {c} (W)"]["mean"] for c in (1, 2, 3)}
        p_total = sum(p.values())
        # total fan-coil airflow from the energy balance, flows split in proportion to the mean jet speeds
        s = {k: v["jet_speed_mean"] for k, v in fcu.items()}
        share = {k: s[k] / sum(s.values()) for k in s}
        flows = {}
        for mode, ts_key, tr_key in (("speed_weighted", "supply_T_speed_weighted", "return_T_speed_weighted"),
                                     ("time_mean", "supply_T_time_mean", "return_T_time_mean")):
            dT = sum(share[k] * (fcu[k][tr_key] - fcu[k][ts_key]) for k in fcu)
            m_tot = p_total / (CP * dT)                 # kg/s that carries the IT heat at this temperature rise
            flows[mode] = dict(delta_T_flow_weighted=round(dT, 4), total_kg_s=round(m_tot, 5),
                               per_unit_kg_s={k: round(m_tot * share[k], 5) for k in fcu},
                               per_unit_m3s={k: round(m_tot * share[k] / rho(fcu[k][ts_key]), 5) for k in fcu},
                               supply_T={k: fcu[k][ts_key] for k in fcu})
            flows[mode]["total_m3s"] = round(sum(flows[mode]["per_unit_m3s"].values()), 5)
        out = dict(
            source="Zenodo doi 10.5281/zenodo.21262042 v5 (CC BY 4.0), Melgaard, Juul, Nielsen, Jensen",
            period=stem, window=[t0, t1], power_W=p, power_total_W=round(p_total, 2),
            fan_coils=fcu, jet_speed_share=share, fan_coil_airflow_estimate=flows, channels=channels,
        )
        (out_dir / f"measured_{key}.json").write_text(json.dumps(out, indent=1))
        print(f"{key}: P {p_total:.0f} W; supply (speed-weighted) wall {fcu['wall']['supply_T_speed_weighted']:.2f} "
              f"window {fcu['window']['supply_T_speed_weighted']:.2f} C; return {fcu['wall']['return_T_time_mean']:.2f} / "
              f"{fcu['window']['return_T_time_mean']:.2f} C; jet u_mean {s['wall']:.2f}/{s['window']:.2f}, "
              f"u_mom {fcu['wall']['jet_speed_momentum']:.2f}/{fcu['window']['jet_speed_momentum']:.2f} m/s; "
              f"Q {flows['speed_weighted']['total_m3s']:.3f} (sw) / {flows['time_mean']['total_m3s']:.3f} (tm) m3/s")


if __name__ == "__main__":
    main()
