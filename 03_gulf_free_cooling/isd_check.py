#!/usr/bin/env python3
"""Check four typical-year weather files against the airports' own hourly records.

    python3 isd_check.py [--isd DIR] [--download]

Compares the Dubai, Abu Dhabi, Riyadh and Dammam typical years in weather/ (from
get_weather.py) with NOAA ISD-Lite hourly records for 2011 to 2024. For each
recorded year it counts humid hours and hot, humid hours. It also gives the
adiabatic cooler's margin at 45 C coolant and the tower's chiller need at 40 C.

The ISD-Lite files are not included. Put them in isd/ (or pass --isd DIR), named
<station>-<year>.gz, e.g. 411940-2020.gz; or run with --download to fetch them.
NOAA stopped updating ISD in August 2025, so the archive may move.

Wet bulb is taken at 101.325 kPa, as ISD-Lite gives no station pressure. Dubai,
Abu Dhabi and Dammam airports lie within 27 m of sea level. Riyadh's lies at
624 m, where this reads the wet bulb up to 0.6 K high. At the most humid hour
the error is about 0.05 K (judged with the typical-year file's own pressure).
"""
import argparse
import gzip
import importlib.util
import sys
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np

G = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location("gh", G / "gulf_hours.py")
gh = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gh)

STATIONS = {"411940": "Dubai", "412170": "Abu Dhabi", "404370": "Riyadh", "404150": "Dammam"}
YEARS = range(2011, 2025)
URL = "https://www.ncei.noaa.gov/pub/data/noaa/isd-lite/{y}/{s}-99999-{y}.gz"   # WBAN 99999 for these stations
ADIABATIC_STEP = gh.DRY_APPROACH + gh.CDU_APPROACH     # pad-cooled air to rack coolant, K (10)
TOWER_STEP = gh.TOWER_APPROACH + gh.CDU_APPROACH       # wet bulb to rack coolant, K (9)
DRY_STEP = gh.DRY_APPROACH + gh.CDU_APPROACH           # dry bulb to rack coolant, K (10)


def adiabatic_coolant(tdb, twb):
    return tdb - gh.PAD_EFFICIENCY * (tdb - twb) + ADIABATIC_STEP


def read_isd(path, month=None):
    """Dry bulb, dew point (capped at the dry bulb) and wet bulb of every hour with both readings."""
    a = np.array([[int(v) for v in ln.split()[:6]] for ln in gzip.open(path, "rt")])
    a = a[(a[:, 4] > -9999) & (a[:, 5] > -9999)]
    if month is not None:
        a = a[a[:, 1] == month]
    tdb = a[:, 4] / 10.0
    tdp = np.minimum(a[:, 5] / 10.0, tdb)
    return tdb, tdp, gh.wet_bulb(tdb, tdp, np.full_like(tdb, 101325.0))


def fetch(isd, missing):
    isd.mkdir(parents=True, exist_ok=True)
    failed = []
    for f in missing:
        s, y = f.stem.split("-")
        try:
            with urllib.request.urlopen(URL.format(s=s, y=y), timeout=120) as r:
                (isd / f.name).write_bytes(r.read())
            print("got", f.name)
        except (urllib.error.URLError, TimeoutError) as e:
            failed.append(f"{f.name} ({e})")
    if failed:
        raise SystemExit("Could not download: " + "; ".join(failed))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--isd", type=Path, default=G / "isd", help="folder with the ISD-Lite files (default: isd/)")
    ap.add_argument("--download", action="store_true", help="fetch missing ISD-Lite files from NOAA first")
    args = ap.parse_args()
    isd = args.isd
    missing = [isd / f"{s}-{y}.gz" for s in STATIONS for y in YEARS if not (isd / f"{s}-{y}.gz").exists()]
    if missing and args.download:
        fetch(isd, missing)
    elif missing:
        raise SystemExit(
            f"{len(missing)} ISD-Lite files missing in {isd}, e.g. {', '.join(f.name for f in missing[:4])}.\n"
            "Needed: NOAA ISD-Lite hourly files for 2011-2024 for stations 411940 Dubai, 412170 Abu Dhabi,\n"
            "404370 Riyadh and 404150 Dammam, named <station>-<year>.gz. Source: " + URL.format(s="<station>", y="<year>")
            + "\nRun again with --download to fetch them, or pass --isd DIR.")

    tmy = {}
    for f in (G / "weather").glob("*.epw"):
        m = gh.TMYX.match(f.stem)
        if m and m["wmo"] in STATIONS:
            tmy[STATIONS[m["wmo"]]] = gh.read_epw(f)
    for wmo, name in STATIONS.items():
        if name not in tmy or not tmy[name]["design"]:
            raise SystemExit(f"No typical-year file with design conditions for {name} in weather/. Run: python3 get_weather.py")
        d = tmy[name]["design"]
        wb04, mcwb, wbn20 = d["wb_04"], d["mcwb_04"], d["wb_n20"]
        print(f"== {name} ({wmo}) header: wb04 {wb04} mcwb@db04 {mcwb} wb_n20 {wbn20}")
        rows = []
        for y in YEARS:
            tdb, tdp, twb = read_isd(isd / f"{wmo}-{y}.gz")
            n = len(tdb)
            sc = 8760 / n                                   # counts marked * are scaled to a full year
            k = max(1, int(round(0.004 * n)))
            near = tdb >= np.sort(tdb)[-k]
            rows.append(dict(
                y=y, n=n, wb28=sc * np.sum(twb > 28), wb04=sc * np.sum(twb > wb04), wbn20=int(np.sum(twb > wbn20)),
                mcwb=twb[near].mean(), n_near=int(near.sum()), hot_humid=sc * np.sum((tdb >= 42) & (twb >= 27)),
                adi45=45 - adiabatic_coolant(tdb, twb).max(), wb_max=twb.max(),
                tower40_h=sc * np.sum(twb + TOWER_STEP > 40 + 1e-9),
                tower40_peak=100 * np.clip((twb.max() + TOWER_STEP - 40) / gh.LOOP_DT, 0, 1),
                dry45_h=sc * np.sum(tdb + DRY_STEP > 45 + 1e-9)))
        print(" year  valid_h  h(wb>28)*  h(wb>wb04)*  h(wb>wb_n20)  mcwb_hottest(n)  h(db>=42&wb>=27)*  "
              "adiabatic45_margin_K  wb_max  tower40_chiller_h*  tower40_peak_%  dry45_chiller_h*")
        for r in rows:
            print(f" {r['y']}  {r['n']:6d}  {r['wb28']:7.0f}  {r['wb04']:7.0f}  {r['wbn20']:5d}   {r['mcwb']:5.2f} ({r['n_near']})"
                  f"   {r['hot_humid']:6.0f}   {r['adi45']:5.2f}   {r['wb_max']:5.2f}   {r['tower40_h']:6.0f}   "
                  f"{r['tower40_peak']:4.0f}   {r['dry45_h']:6.0f}")
        col = lambda k: np.array([r[k] for r in rows])
        h28 = col("wb28")
        ratio = f"{h28.max() / h28.min():.2f}" if h28.min() > 0 else "n/a"
        print(f" wb>28 h/yr: min {h28.min():.0f} max {h28.max():.0f} ratio {ratio}; "
              f"mean 2011-17 {h28[:7].mean():.0f} 2018-24 {h28[7:].mean():.0f}")
        hh = col("hot_humid")
        print(f" h(db>=42&wb>=27)/yr: mean {hh.mean():.1f}, min {hh.min():.0f}, max {hh.max():.0f}")
        print(f" mcwb of hottest hours, mean over years {col('mcwb').mean():.2f} (header {mcwb})")
        worst = rows[int(np.argmin(col("adi45")))]
        print(f" min adiabatic-45 margin over years {worst['adi45']:.2f} K ({worst['y']})")
        print(f" tower40 chiller h/yr: mean {col('tower40_h').mean():.0f}, max {col('tower40_h').max():.0f}; "
              f"largest peak share {col('tower40_peak').max():.0f} % ({rows[int(np.argmax(col('tower40_peak')))]['y']}); "
              f"dry45 chiller h/yr mean {col('dry45_h').mean():.0f}")
        w = tmy[name]
        tw = gh.wet_bulb(w["tdb"], w["tdp"], w["p"])        # the typical year with its own pressure
        print(f" TMYx: h(wb>28) {np.sum(tw > 28)}, h(wb>wb04) {np.sum(tw > wb04)}, wb_max {tw.max():.2f}, "
              f"adiabatic-45 margin {45 - adiabatic_coolant(w['tdb'], tw).max():.2f} K, "
              f"tower40 peak share {100 * np.clip((tw.max() + TOWER_STEP - 40) / gh.LOOP_DT, 0, 1):.0f} %")

    # Dubai: typical-year months against the ISD month they were taken from (header COMMENTS 1)
    w = tmy["Dubai"]
    tw = gh.wet_bulb(w["tdb"], w["tdp"], w["p"])
    lo, hi = w["design"]["wb_04"], w["design"]["wb_n20"]
    for mo, y in ((7, 2015), (8, 2019), (9, 2017)):
        t, d, b = read_isd(isd / f"411940-{y}.gz", month=mo)
        sel = w["month"] == mo
        print(f"Dubai month {mo} (TMYx from {y}): ISD n={len(t)} wb_max {b.max():.2f} h(wb>{lo}) {np.sum(b > lo)} "
              f"h(wb>{hi}) {np.sum(b > hi)} dp_max {d.max():.1f} mean dp {d.mean():.1f} | TMYx n={sel.sum()} "
              f"wb_max {tw[sel].max():.2f} h(wb>{lo}) {np.sum(tw[sel] > lo)} h(wb>{hi}) {np.sum(tw[sel] > hi)} "
              f"dp_max {w['tdp'][sel].max():.1f} mean dp {w['tdp'][sel].mean():.1f} mean db ISD {t.mean():.1f} TMYx {w['tdb'][sel].mean():.1f}")


if __name__ == "__main__":
    main()
