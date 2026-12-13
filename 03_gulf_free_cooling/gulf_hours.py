#!/usr/bin/env python3
"""How warm must the coolant be before a Gulf data centre can run without chillers?

For every hour of a typical year, and for each way of rejecting heat outdoors,
this script works out the coldest coolant the plant could deliver to the racks
and compares it with the coolant supply temperature the IT equipment is
designed for (30, 35, 40 or 45 C at the rack).

    python3 gulf_hours.py                # all cities in weather/  -> results/
    python3 gulf_hours.py --city dubai   # one city                -> results/dubai/

Weather: hourly typical-year files (EPW, "TMYx 2011-2025") from
climate.onebuilding.org; get_weather.py downloads them.

The plant model is deliberately simple and every number is at the top of this
file so that it can be challenged:

  outdoor air --(heat rejection unit)--> facility water --(CDU)--> coolant at the rack

  dry cooler        facility water = dry-bulb temperature + DRY_APPROACH
  adiabatic cooler  as dry cooler, but the air is first cooled by wetted pads
                    towards its wet-bulb temperature (only when needed)
  cooling tower     facility water = wet-bulb temperature + TOWER_APPROACH in every hour
                    (a real tower's approach widens at low wet bulb; a second set of
                    numbers from tower theory, for a stated range of water temperature
                    rise and water-to-air ratio, is reported as a sensitivity)
  CDU               coolant supply = facility water + CDU_APPROACH

When the plant cannot reach the supply temperature, a chiller removes the
difference ("trim"): share of heat = shortfall / LOOP_DT, at most 100 %.

Chiller size is given four ways: the largest shortfall in any hour of the typical
year (or at the ASHRAE 0.4 % design point if that is larger), the shortfall
exceeded in 35 hours of that year (not moved by a single odd reading), the
0.4 % design point alone, and the 20-year extreme temperature from the weather
file header. For dry bulb the typical year is always milder than the 20-year
extreme. For wet bulb it is not in every file: where the file's most humid hour
is above the header's 20-year value, the city is marked.

Adiabatic water use is given as a band: the minimum (pads wetted only as much as
needed, which real pads cannot do exactly) and pads fully wet whenever they are on.
Pads are off in hours when even fully wet pads would leave the whole load on the
chiller. Water for the chiller's own heat rejection is not counted.
"""
import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent

# ---- assumptions (K = temperature difference) --------------------------------
DRY_APPROACH = 6.0      # K, dry cooler: leaving water above entering air
TOWER_APPROACH = 5.0    # K, tower + plate heat exchanger: facility water above wet bulb
TOWER_HX = 1.5          # K, the plate heat exchanger's part of TOWER_APPROACH (used only by the tower-theory sensitivity)
TOWER_APPROACH_ALT = 7.0  # K, second fixed tower approach for the sensitivity table
# tower-theory sensitivity: water temperature rise through the tower (K) and water-to-air mass flow ratio, low and high
TOWER_RANGES = (6.0, 10.0)
TOWER_LG = (1.2, 1.6)
MERKEL_MAX = 3.0        # a corner whose design Merkel number (KaV/L) is above this needs more fill than towers are built with
CDU_APPROACH = 4.0      # K, coolant distribution unit: rack coolant above facility water
PAD_EFFICIENCY = 0.8    # adiabatic pads: share of the dry-bulb to wet-bulb gap they close
LOOP_DT = 10.0          # K, coolant temperature rise across the racks
COIL_AIR_DT = 10.0      # K, air temperature rise across a dry-cooler coil
TOWER_CYCLES = 4.0      # cooling tower cycles of concentration: water used = evaporation x cycles / (cycles - 1)
PAD_CYCLES = 4.0        # adiabatic pads: the same basis as the tower
BLEED = PAD_CYCLES / (PAD_CYCLES - 1)   # adiabatic pads: water used / water evaporated
H_FG = 2.43e6           # J/kg, heat of evaporation of water near 30 C
CLASSES = [30, 35, 40, 45]          # coolant supply temperature at the rack, C
AIR_LOOP_WATER = 18.0   # C, chilled water needed by the room air coolers (for the air-cooled share)
# Outside air used directly in the room: the ASHRAE recommended envelope (Thermal Guidelines, 5th edition)
ECONOMISER_DB = 27.0    # C, upper dry-bulb limit
ECONOMISER_DP = 15.0    # C, upper dew-point limit
ECONOMISER_DP_MIN = -9.0  # C, lower dew-point limit (drier air needs humidifying)
ECONOMISER_RH = 70.0    # %, upper relative-humidity limit (50 % where corrosive contamination is not ruled out)
ECONOMISER_MIX_TO = 18.0  # C, colder outside air is mixed with return air up to this temperature before the RH test
APPROACHES = [6.0, 8.0, 10.0, 12.0, 15.0]   # K, total outdoor-air-to-rack-coolant steps tested in the sensitivity table
TECH = {"dry": "Dry cooler", "adiabatic": "Adiabatic cooler", "tower": "Cooling tower"}

# The nine stations get_weather.py downloads, by WMO station number. Any other station keeps the name in its file.
CITY_NAMES = {"411940": "Dubai", "412170": "Abu Dhabi", "404370": "Riyadh", "410240": "Jeddah", "404150": "Dammam",
              "411700": "Doha", "405820": "Kuwait City", "412560": "Muscat", "411500": "Manama"}
TMYX = re.compile(r"^[A-Z]{3}_[A-Z0-9]{2,3}_(?P<station>.+)\.(?P<wmo>\d{6})_TMYx")   # climate.onebuilding.org names
ORDER = ["Riyadh", "Kuwait City", "Dammam", "Abu Dhabi", "Dubai", "Doha", "Manama", "Muscat", "Jeddah"]

BG, INK, MUTED, GRID = "#0d1117", "#e8eaed", "#9aa3ad", "#2a313a"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": INK, "axes.labelcolor": MUTED,
                     "axes.edgecolor": GRID, "xtick.color": MUTED, "ytick.color": MUTED,
                     "figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG})


# ---- psychrometrics ----------------------------------------------------------
def covering_value(x, share):
    """Smallest hourly value with at least `share` of the hours at or below it."""
    xs = np.sort(np.asarray(x, dtype=float))
    return xs[int(np.ceil(share * len(xs))) - 1]

def p_sat(t):
    """Saturation pressure of water vapour over liquid, Pa (Magnus form, t in C)."""
    return 610.94 * np.exp(17.625 * t / (t + 243.04))


def humidity_ratio(p_w, p):
    return 0.622 * p_w / (p - p_w)


def wet_bulb(tdb, tdp, p):
    """Thermodynamic wet-bulb temperature by bisection (ASHRAE Fundamentals psychrometric relation)."""
    w = humidity_ratio(p_sat(tdp), p)
    lo, hi = tdp.copy(), tdb.copy()
    for _ in range(40):
        t = 0.5 * (lo + hi)
        ws = humidity_ratio(p_sat(t), p)
        w_t = ((2501 - 2.326 * t) * ws - 1.006 * (tdb - t)) / (2501 + 1.86 * tdb - 4.186 * t)
        too_high = w_t > w
        hi = np.where(too_high, t, hi)
        lo = np.where(too_high, lo, t)
    return 0.5 * (lo + hi)


def sat_enthalpy(t, p=101325.0):
    """Enthalpy of saturated air, kJ per kg of dry air."""
    return 1.006 * t + humidity_ratio(p_sat(t), p) * (2501 + 1.86 * t)


_GL_X, _GL_W = np.polynomial.legendre.leggauss(8)


def merkel_number(t_cold, rng, twb, lg, p=101325.0):
    """Merkel number KaV/L of a counterflow tower: integral of cw dT / (h_sat(T) - h_air) over the water range.

    t_cold: water leaving the tower (C), rng: water temperature rise (K), twb: entering wet bulb (C),
    lg: water-to-air mass flow ratio. Check: 105 -> 85 F water, 78 F wet bulb, L/G 0.97 gives 1.71."""
    cw = 4.186
    t = t_cold + rng * 0.5 * (_GL_X[:, None] + 1)
    h_air = sat_enthalpy(twb, p) + lg * cw * (t - t_cold)
    drive = np.maximum(sat_enthalpy(t, p) - h_air, 1e-6)
    return cw * rng * 0.5 * np.sum(_GL_W[:, None] / drive, axis=0)


def tower_approach_merkel(twb, twb_design, rng, lg, p=101325.0):
    """Total approach (tower + heat exchanger, K) of a tower sized for TOWER_APPROACH at the design wet bulb,
    at other wet bulbs, with the same water flow, air flow, heat load and fill (constant Merkel number).

    This is tower theory, not a manufacturer's selection curve; it depends on the range and the water-to-air
    ratio, which is why two sets (TOWER_RANGES, TOWER_LG) are reported as a band."""
    own = TOWER_APPROACH - TOWER_HX
    me = float(merkel_number(np.array([twb_design + own]), rng, np.array([twb_design]), lg, p)[0])
    grid = np.arange(-10.0, 40.01, 0.25)
    lo, hi = np.full_like(grid, 0.05), np.full_like(grid, 60.0)
    for _ in range(50):                                   # the Merkel number falls as the approach grows
        mid = 0.5 * (lo + hi)
        too_small = merkel_number(grid + mid, rng, grid, lg, p) > me
        lo, hi = np.where(too_small, mid, lo), np.where(too_small, hi, mid)
    return TOWER_HX + np.interp(twb, grid, 0.5 * (lo + hi))


# ---- weather -----------------------------------------------------------------
def read_epw(path):
    """Hourly dry bulb, dew point and pressure, plus the ASHRAE design conditions from the header (None if absent).

    Hours with a missing dry bulb or pressure are left out (their place in the year is kept through month, day
    and hour). A missing dew point is filled from the relative humidity when that is present."""
    lines = Path(path).read_text(errors="ignore").splitlines()
    loc = lines[0].split(",")
    des = lines[1].split(",")
    edition = des[2].strip() if len(des) > 2 and des[0].strip().upper() == "DESIGN CONDITIONS" else None
    design = None
    try:
        c = des.index("Cooling")
        design = dict(db_04=float(des[c + 3]), mcwb_04=float(des[c + 4]), wb_04=float(des[c + 9]), mcdb_04=float(des[c + 10]))
        e = des.index("Extremes")
        # extreme annual dry bulb and wet bulb with a 20-year return period (n = 20 maxima). The fixed offsets fit
        # the layout of these files: 3 wind speeds, then 12 dry-bulb and 12 wet-bulb values. Any other layout is skipped.
        n_ext = sum(1 for x in des[e + 1:] if x.strip())
        if n_ext == 27:
            design.update(db_n20=float(des[e + 13]), wb_n20=float(des[e + 25]))
        else:
            print(f"  ! {Path(path).name}: {n_ext} values after 'Extremes', not 27 ({edition}); 20-year extremes are skipped")
    except (ValueError, IndexError):
        if design is None:
            print(f"  ! {Path(path).name}: no ASHRAE design conditions in the header; design-point outputs are skipped")
    rows = [ln.split(",") for ln in lines[8:] if ln.count(",") > 20]
    a = np.array([[float(r[1]), float(r[2]), float(r[3]), float(r[6]), float(r[7]), float(r[9]), float(r[8])] for r in rows])
    # EPW marks missing values with 99.9 (temperatures), 999 (relative humidity) and 999999 (pressure)
    no_dp = (a[:, 4] >= 99) & (a[:, 6] <= 110) & (a[:, 3] < 99)
    if no_dp.any():
        pw = np.clip(a[no_dp, 6], 1, 100) / 100 * p_sat(a[no_dp, 3])
        x = np.log(pw / 610.94)
        a[no_dp, 4] = 243.04 * x / (17.625 - x)
        print(f"  ! {Path(path).name}: {int(no_dp.sum())} hours without a dew point were filled from the relative humidity")
    ok = (a[:, 3] < 99) & (a[:, 4] < 99) & (a[:, 5] < 999999)
    if not ok.all():
        print(f"  ! {Path(path).name}: {int((~ok).sum())} hours with missing temperature, humidity or pressure were left out")
        a = a[ok]
    if len(a) < 24:
        raise SystemExit(f"{Path(path).name}: no usable hours (dry bulb, humidity and pressure are all needed)")
    source = dict(file=Path(path).name, sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(), design_edition=edition)
    return dict(station=loc[1], lat=float(loc[6]), lon=float(loc[7]), design=design, source=source,
                month=a[:, 0].astype(int), day=a[:, 1].astype(int), hour=a[:, 2].astype(int),
                tdb=a[:, 3], tdp=np.minimum(a[:, 4], a[:, 3]), p=a[:, 5])


# ---- plant model ---------------------------------------------------------------
def coolant_supply(tech, tdb, twb, setpoint=None, pads="modulated"):
    """Coldest coolant (C) the plant can deliver to the racks, and water use (L per kWh of heat).

    Water includes what is evaporated plus bleed-off (pads) or blowdown (tower), both for the same cycles of
    concentration. The tower figure assumes all heat leaves by evaporation: over a year that is somewhat high on
    the humid coast (part of the heat warms the air instead) and low in hot dry hours (the tower then also cools
    the air); the pad figure is an air-side balance."""
    if tech == "dry":
        return tdb + DRY_APPROACH + CDU_APPROACH, np.zeros_like(tdb)
    if tech == "tower":
        water = 3.6e6 / H_FG * (1 + 1 / (TOWER_CYCLES - 1))
        return twb + TOWER_APPROACH + CDU_APPROACH, np.full_like(tdb, water)
    # adiabatic
    full = PAD_EFFICIENCY * (tdb - twb)
    need = tdb + DRY_APPROACH + CDU_APPROACH - (setpoint if setpoint is not None else -1e9)
    if setpoint is None:
        precool = full
    elif pads == "on_off":
        # pads fully wet whenever dry operation cannot hold the setpoint (upper end of the water band)
        precool = np.where(need > 1e-9, full, 0.0)
    else:
        # pads wetted only as much as needed to hold the setpoint (lower end: real pads cannot be throttled like this)
        precool = np.clip(need, 0, full)
    if setpoint is not None:
        # hours when even fully wet pads would leave the whole load on the chiller: the cooler is idle, pads off
        precool = np.where(tdb - full + DRY_APPROACH + CDU_APPROACH - setpoint >= LOOP_DT, 0.0, precool)
    water = 3.6e6 * 1006 * precool / (1006 * COIL_AIR_DT * H_FG) * BLEED
    return tdb - precool + DRY_APPROACH + CDU_APPROACH, water


def analyse(w):
    twb = wet_bulb(w["tdb"], w["tdp"], w["p"])
    d = w["design"]
    out = dict(station=w["station"], hours=len(w["tdb"]), design=d,
               tdb_max=float(w["tdb"].max()), twb_max=float(twb.max()),
               tdb_mean=float(w["tdb"].mean()), twb_mean=float(twb.mean()), tech={})
    # ASHRAE 0.4 % design points (hot-and-dry, humid), each exceeded about 35 hours in an average year
    des_pts = [(d["db_04"], d["mcwb_04"]), (d["mcdb_04"], d["wb_04"])] if d else []
    # 20-year extreme dry bulb and wet bulb. They do not occur together, so each technology is tested at the one
    # that drives it; the adiabatic cooler needs both at once and is left out.
    extreme = {"dry": (d["db_n20"], d["db_n20"]), "tower": (d["wb_n20"], d["wb_n20"])} if d and "db_n20" in d else {}

    def share(t_ach, cls):
        return np.clip((t_ach - cls) / LOOP_DT, 0, 1)

    for tech in TECH:
        res = {}
        for cls in CLASSES:
            t_ach, water = coolant_supply(tech, w["tdb"], twb, cls)
            short = share(t_ach, cls)
            des = max([float(share(coolant_supply(tech, np.array([a]), np.array([b]))[0][0], cls)) for a, b in des_pts],
                      default=float("nan"))
            res[cls] = dict(free_hours_pct=float(100 * np.mean(t_ach <= cls + 1e-9)),
                            chiller_hours=int(np.sum(t_ach > cls + 1e-9)),
                            chiller_heat_pct=float(100 * short.mean()),
                            # size: the largest shortfall in the typical year, or at the 0.4 % design point if larger
                            chiller_size_pct=float(100 * np.nanmax([short.max(), des])),
                            # the shortfall exceeded in 0.4 % of the hours (35 a year): not moved by one odd reading
                            chiller_size_p996_pct=float(100 * np.sort(short)[-max(1, int(round(0.004 * len(short))))]),
                            chiller_size_design04_pct=float(100 * des),
                            water_l_per_kwh=float(np.mean(water)))
            if tech in extreme:
                a, b = extreme[tech]
                res[cls]["chiller_size_extreme_pct"] = float(100 * share(coolant_supply(tech, np.array([a]), np.array([b]))[0][0], cls))
            if tech == "adiabatic":
                res[cls]["water_on_off_l_per_kwh"] = float(np.mean(coolant_supply(tech, w["tdb"], twb, cls, pads="on_off")[1]))
        res["coolant_hourly"] = coolant_supply(tech, w["tdb"], twb)[0]
        out["tech"][tech] = res
    # cooling tower: how the answer moves if the approach is larger, or follows tower theory (it widens as the wet
    # bulb falls). Theory needs a water range and a water-to-air ratio; the corners of TOWER_RANGES x TOWER_LG give a band.
    wb_design = d["wb_04"] if d else float(np.percentile(twb, 99.6))
    p_mean = float(np.mean(w["p"]))
    corners = [(r, lg) for r in TOWER_RANGES for lg in TOWER_LG]
    own = TOWER_APPROACH - TOWER_HX
    me = {c: float(merkel_number(np.array([wb_design + own]), c[0], np.array([wb_design]), c[1], p_mean)[0]) for c in corners}
    dropped = [c for c in corners if me[c] > MERKEL_MAX]
    corners = [c for c in corners if me[c] <= MERKEL_MAX] or corners
    theory = [tower_approach_merkel(twb, wb_design, r, lg, p_mean) for r, lg in corners]
    at_wb = np.array([tower_approach_merkel(np.array([15.0, 20.0, 25.0, 30.0]), wb_design, r, lg, p_mean) for r, lg in corners])
    free = np.array([[100 * np.mean(twb + a + CDU_APPROACH <= c + 1e-9) for c in CLASSES] for a in theory])
    out["tower_corners_dropped"] = [dict(range_k=r, water_air_ratio=lg, merkel=round(me[(r, lg)], 2)) for r, lg in dropped]
    out["tower_sensitivity"] = {
        "fixed": {str(c): out["tech"]["tower"][c]["free_hours_pct"] for c in CLASSES},
        "fixed_alt": {str(c): float(100 * np.mean(twb + TOWER_APPROACH_ALT + CDU_APPROACH <= c + 1e-9)) for c in CLASSES},
        "theory_low": {str(c): float(free[:, i].min()) for i, c in enumerate(CLASSES)},
        "theory_high": {str(c): float(free[:, i].max()) for i, c in enumerate(CLASSES)},
        "approach_at_wb_low": {str(t): float(at_wb[:, i].min()) for i, t in enumerate((15, 20, 25, 30))},
        "approach_at_wb_high": {str(t): float(at_wb[:, i].max()) for i, t in enumerate((15, 20, 25, 30))}}
    # room air coolers for the air-cooled share of the load: hours a tower could make their chilled water
    out["air_loop_free_pct"] = float(100 * np.mean(twb + TOWER_APPROACH <= AIR_LOOP_WATER))
    air = [float(100 * np.mean(twb + a <= AIR_LOOP_WATER)) for a in theory]
    out["air_loop_free_theory_pct"] = [min(air), max(air)]
    # outside air used directly in the room: hours inside the upper limits of the ASHRAE recommended envelope
    simple = (w["tdb"] <= ECONOMISER_DB) & (w["tdp"] <= ECONOMISER_DP)
    rh_supply = 100 * p_sat(w["tdp"]) / p_sat(np.maximum(w["tdb"], ECONOMISER_MIX_TO))
    out["air_economiser_simple_pct"] = float(100 * np.mean(simple))
    out["air_economiser_pct"] = float(100 * np.mean(simple & (w["tdp"] >= ECONOMISER_DP_MIN) & (rh_supply <= ECONOMISER_RH)))
    out["air_economiser_rh50_pct"] = float(100 * np.mean(simple & (w["tdp"] >= ECONOMISER_DP_MIN) & (rh_supply <= 50.0)))
    # how the dry-cooler answer moves with the total temperature step between outdoor air and rack coolant
    out["approach_sensitivity"] = {f"{a:g}": {str(c): float(100 * np.mean(w["tdb"] + a <= c + 1e-9)) for c in CLASSES}
                                   for a in APPROACHES}
    # airport temperatures are mostly reported in whole degrees, so a count against a whole-degree limit depends on
    # whether hours exactly on the limit are counted; both counts are kept as a rounding band
    tot = DRY_APPROACH + CDU_APPROACH
    out["rounding"] = dict(whole_degree_pct=float(100 * np.mean(np.abs(w["tdb"] - np.round(w["tdb"])) < 1e-6)),
                           dry={str(c): dict(counted=float(100 * np.mean(w["tdb"] + tot <= c + 1e-9)),
                                             not_counted=float(100 * np.mean(w["tdb"] + tot < c - 1e-9))) for c in CLASSES})
    # do the hottest hours and the most humid hours coincide?
    n = max(1, len(twb) // 100)
    hot, humid = np.argsort(-w["tdb"])[:n], np.argsort(-twb)[:n]
    out["coincidence"] = dict(hottest_1pct_db=float(w["tdb"][hot].mean()), hottest_1pct_wb=float(twb[hot].mean()),
                              humid_1pct_db=float(w["tdb"][humid].mean()), humid_1pct_wb=float(twb[humid].mean()),
                              hours_db40_wb30=int(np.sum((w["tdb"] >= 40) & (twb >= 30))),
                              hours_db42_wb27=int(np.sum((w["tdb"] >= 42) & (twb >= 27))))
    # sanity checks of the humidity record against the file's own ASHRAE header.
    #   unreliable:    dew points above 35 C (not reliably recorded anywhere), or more than 3 % of hours above the
    #                  0.4 % design wet bulb
    #   humid tail:    more than 1 % of hours above the 0.4 % design wet bulb (expected: about 0.4 %)
    #   humid peak:    file maximum above the 20-year extreme wet bulb (matters for the largest-hour chiller size only)
    #   coincidence:   mean wet bulb of the hottest 0.4 % of the file's hours (at least 35) differs from the
    #                  header's coincident wet bulb by more than 3 K
    q = dict(max_dew_point=float(w["tdp"].max()))
    out["suspect_humidity"] = bool(q["max_dew_point"] > 35)
    out["humid_tail_inconsistent"] = out["coincidence_inconsistent"] = out["humid_peak_above_extreme"] = False
    if d:
        q["pct_hours_above_design_wb"] = float(100 * np.mean(twb > d["wb_04"]))
        q["hours_above_design_wb"] = int(np.sum(twb > d["wb_04"]))
        q["wb_p996_minus_design"] = float(np.percentile(twb, 99.6) - d["wb_04"])
        near = w["tdb"] >= np.sort(w["tdb"])[-max(1, int(round(0.004 * len(twb))))]
        q["mcwb_hours"] = int(near.sum())
        q["mcwb_file"] = float(twb[near].mean())
        q["mcwb_file_minus_header"] = float(twb[near].mean() - d["mcwb_04"])
        out["coincidence_inconsistent"] = bool(abs(q["mcwb_file_minus_header"]) > 3)
        out["suspect_humidity"] = bool(out["suspect_humidity"] or q["pct_hours_above_design_wb"] > 3)
        out["humid_peak_above_extreme"] = bool("wb_n20" in d and float(twb.max()) > d["wb_n20"])
        out["humid_tail_inconsistent"] = bool(not out["suspect_humidity"] and q["pct_hours_above_design_wb"] > 1)
    out["quality"] = q
    # coolant supply temperature the racks would have to accept for 99.5 % (and all) of the hours to be chiller-free;
    # the outdoor percentiles are given too so other approach temperatures can be applied by hand
    # p995 is the hourly value at rank ceil(0.995 n), so at least 99.5 % of hours are at or below it
    # (np.percentile interpolates between hours and can fall short)
    out["threshold"] = {t: dict(p995=float(covering_value(out["tech"][t]["coolant_hourly"], 0.995)),
                                p100=float(out["tech"][t]["coolant_hourly"].max())) for t in TECH}
    out["outdoor_p995"] = dict(db=float(np.percentile(w["tdb"], 99.5)), wb=float(np.percentile(twb, 99.5)))
    out["twb"] = twb
    if d and "wb_n20" in d:
        q["wb_max_minus_extreme"] = float(twb.max() - d["wb_n20"])
        q["hours_above_extreme_wb"] = int(np.sum(twb > d["wb_n20"]))
    return out


# ---- figures -------------------------------------------------------------------
def pct_label(v):
    """Whole-number percentage that never rounds a value with chiller hours left up to 100 (or a non-zero one down to 0)."""
    if 99.5 <= v < 100 - 1e-9:
        return ">99"
    if 1e-9 < v < 0.5:
        return "<1"
    return f"{v:.0f}"


def city_mark(r, peak=False):
    """Marks for the weather-file checks. peak=True adds § where the file's most humid hour is above the header's
    20-year extreme wet bulb (it matters only where chiller size is shown)."""
    if r["suspect_humidity"]:
        return " *"
    return (" †" if r["humid_tail_inconsistent"] else "") + (" ‡" if r["coincidence_inconsistent"] else "") + \
        (" §" if peak and r["humid_peak_above_extreme"] else "")


def fig_matrix(results, path):
    cities = [c for c in ORDER if c in results] + [c for c in results if c not in ORDER]
    fig, axes = plt.subplots(1, 3, figsize=(16, 6.6), dpi=200, gridspec_kw=dict(wspace=0.06))
    for ax, tech in zip(axes, TECH):
        M = np.array([[results[c]["tech"][tech][cls]["free_hours_pct"] for cls in CLASSES] for c in cities])
        ax.imshow(M, cmap="viridis", vmin=0, vmax=100, aspect="auto")
        for i in range(len(cities)):
            for j in range(len(CLASSES)):
                col, theory = "black" if M[i, j] > 60 else "white", None
                ts = results[cities[i]].get("tower_sensitivity", {}) if tech == "tower" else {}
                if "theory_low" in ts:                    # the same count with an approach from tower theory
                    a, b = (ts[k][str(CLASSES[j])] for k in ("theory_low", "theory_high"))
                    lo, hi = pct_label(a), pct_label(b)
                    if max(abs(a - M[i, j]), abs(b - M[i, j])) >= 1:      # shown only where theory moves the count
                        theory = "theory " + (lo if lo == hi else f"{lo}–{hi}")
                ax.text(j, i - (0.14 if theory else 0), pct_label(M[i, j]), ha="center", va="center", fontsize=12.5,
                        color=col, fontweight="bold")
                if theory:
                    ax.text(j, i + 0.27, theory, ha="center", va="center", fontsize=7.5, color=col)
        ax.set_xticks(range(len(CLASSES))); ax.set_xticklabels([f"{c} °C" for c in CLASSES])
        ax.set_yticks(range(len(cities)))
        ax.set_yticklabels([c + city_mark(results[c]) for c in cities] if ax is axes[0] else [])
        ax.tick_params(length=0, labelsize=11)
        ax.set_title(TECH[tech], loc="left", fontsize=13, color=INK)
        ax.set_xlabel("coolant supply temperature at the rack")
        for sp in ax.spines.values():
            sp.set_visible(False)
    fig.text(0.125, 0.965, "Share of the year the liquid loop of a Gulf data centre needs no chiller (%)",
             fontsize=17, fontweight="bold", va="center")
    fig.text(0.125, 0.918, f"Typical year (TMYx 2011-2025), hourly. Approach: dry cooler {DRY_APPROACH:g} K, tower {TOWER_APPROACH:g} K "
             f"(small print: tower theory), CDU {CDU_APPROACH:g} K. Adiabatic pads {100 * PAD_EFFICIENCY:.0f} % effective. "
             "\">99\": a few chiller hours remain.", fontsize=10.5, color=MUTED, va="center")
    notes = []
    flagged = [c for c in cities if results[c]["suspect_humidity"]]
    if flagged:
        notes.append(f"* {', '.join(flagged)}: the humidity record in this weather file looks unreliable (dew points up to "
                     f"{max(results[c]['quality']['max_dew_point'] for c in flagged):.0f} °C). Treat its adiabatic and tower columns with caution.")
    tail = [c for c in cities if results[c]["humid_tail_inconsistent"]]
    if tail:
        notes.append(f"† {', '.join(tail)}: the most humid hours in this file exceed the file's own ASHRAE design values ("
                     + "; ".join(f"{results[c]['quality']['hours_above_design_wb']} hours above the 0.4 % wet bulb, about 35 expected" for c in tail)
                     + "). Its adiabatic and tower columns may be pessimistic.")
    coin = [c for c in cities if results[c]["coincidence_inconsistent"] and not results[c]["suspect_humidity"]]
    if coin:
        notes.append(f"‡ {', '.join(coin)}: the hottest hours in this file are more than 3 K (wet bulb) more humid than the file's own "
                     "ASHRAE coincident value. The adiabatic column is the one affected and may be pessimistic.")
    if "tower" in TECH:
        notes.append(f"Small print, tower: the same count with an approach that follows cooling-tower theory (Merkel) and widens as the "
                     f"wet bulb falls. The fixed {TOWER_APPROACH:g} K is optimistic for cool coolant.")
    spare = {c: CLASSES[-1] - float(np.max(results[c]["tech"]["adiabatic"]["coolant_hourly"])) for c in cities
             if "adiabatic" in results[c]["tech"] and "coolant_hourly" in results[c]["tech"]["adiabatic"]
             and not results[c]["suspect_humidity"]}
    tight = {c: v for c, v in spare.items() if 0 <= v < 2}
    if tight:
        notes.append(f"Adiabatic at {CLASSES[-1]} °C is not a margin: in the worst hour of the typical year the coolant is within "
                     + ", ".join(f"{v:.1f} K ({c})" for c, v in sorted(tight.items(), key=lambda kv: kv[1]))
                     + " of the limit, and real years can be more humid.")
    notes.append("Model result, not a measurement.")
    for i, note in enumerate(notes):
        fig.text(0.125, 0.012 + 0.024 * (len(notes) - 1 - i), note, fontsize=8.5, color=MUTED, va="center")
    fig.subplots_adjust(top=0.84, bottom=0.105 + 0.024 * max(0, len(notes) - 1) + 0.01, left=0.125, right=0.985)
    fig.savefig(path)
    plt.close(fig)


def fig_carpet(name, w, res, path):
    """Hour-of-day by day-of-year map: the coldest coolant class a dry cooler can make in each hour."""
    from matplotlib.colors import BoundaryNorm, ListedColormap
    t = res["tech"]["dry"]["coolant_hourly"]
    n_days = 365
    first = np.cumsum([0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30])
    day = first[np.clip(w["month"], 1, 12) - 1] + np.clip(w["day"], 1, 31) - 1
    keep = day < n_days                                   # a 29 February, if present, is not drawn
    grid = np.full((24, n_days), np.nan)
    grid[np.clip(w["hour"][keep], 1, 24) - 1, day[keep]] = t[keep]
    grid = np.ma.masked_invalid(grid)
    colours = ["#1f3a5f", "#2f7f9f", "#57b894", "#f1c453", "#e5484d"]
    # a coolant temperature exactly on a class limit meets that class, as in the hour counts and the legend
    cmap, norm = ListedColormap(colours), BoundaryNorm([-100] + [c + 1e-6 for c in CLASSES] + [200], 5)
    cmap.set_bad(BG)
    fig, ax = plt.subplots(figsize=(13, 4.9), dpi=200)
    ax.imshow(grid, origin="lower", aspect="auto", cmap=cmap, norm=norm, extent=(0, n_days, 0, 24), interpolation="nearest")
    starts = [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334]
    ax.set_xticks([x + 15 for x in starts]); ax.set_xticklabels("Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split())
    ax.set_yticks([0, 6, 12, 18, 24]); ax.set_ylabel("hour of day")
    ax.tick_params(length=0)
    share = [100 * np.mean((t > lo + 1e-9) & (t <= hi + 1e-9)) for lo, hi in zip([-100] + CLASSES, CLASSES + [200])]
    names = [f"{c} °C or colder" for c in CLASSES[:1]] + [f"{c} °C" for c in CLASSES[1:]] + [f"warmer than {CLASSES[-1]} °C: chiller needed"]
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in colours]
    ax.legend(handles, [f"{n}  ({p:.0f} % of hours)" for n, p in zip(names, share)], loc="upper center", bbox_to_anchor=(0.5, -0.09),
              ncol=5, frameon=False, fontsize=9, handlelength=1.2, columnspacing=1.6)
    ax.set_title(f"{name}: the coldest coolant a dry cooler can deliver to the racks, hour by hour\n", loc="left",
                 fontsize=14, color=INK, fontweight="bold")
    ax.text(0, 1.025, f"Typical year. Coolant at the rack = outdoor dry-bulb temperature + {DRY_APPROACH + CDU_APPROACH:g} K "
            f"(dry cooler {DRY_APPROACH:g} K, CDU {CDU_APPROACH:g} K). Model result, not a measurement.", transform=ax.transAxes,
            fontsize=10, color=MUTED)
    for sp in ax.spines.values():
        sp.set_visible(False)
    fig.savefig(path, bbox_inches="tight", pad_inches=0.25)
    plt.close(fig)


def fig_tradeoff(results, path):
    """Chiller plant size and water use against supply temperature, for the three key markets."""
    cities = [c for c in ("Dubai", "Abu Dhabi", "Riyadh") if c in results] or list(results)[:3]
    fig, axes = plt.subplots(2, len(cities), figsize=(5.2 * len(cities), 7.6), dpi=200, sharex=True,
                             gridspec_kw=dict(hspace=0.14, wspace=0.10))
    axes = np.atleast_2d(axes).reshape(2, len(cities))
    cols = {"dry": "#f6821f", "adiabatic": "#5aa9e6", "tower": "#9d8df1"}
    for j, c in enumerate(cities):
        for tech in TECH:
            r = results[c]["tech"][tech]
            axes[0, j].plot(CLASSES, [r[k]["chiller_size_pct"] for k in CLASSES], marker="o", lw=2, color=cols[tech], label=TECH[tech])
            if "chiller_size_extreme_pct" in r[CLASSES[0]]:
                axes[0, j].plot(CLASSES, [r[k]["chiller_size_extreme_pct"] for k in CLASSES], marker="o", ms=7, mfc=BG, lw=1.2,
                                ls=(0, (3, 3)), color=cols[tech])
            axes[1, j].plot(CLASSES, [r[k]["water_l_per_kwh"] for k in CLASSES], marker="o", lw=2, color=cols[tech])
            if tech == "adiabatic":
                hi = [r[k]["water_on_off_l_per_kwh"] for k in CLASSES]
                axes[1, j].fill_between(CLASSES, [r[k]["water_l_per_kwh"] for k in CLASSES], hi, color=cols[tech], alpha=0.25, lw=0)
                axes[1, j].plot(CLASSES, hi, marker="o", ms=7, mfc=BG, lw=1.2, ls=(0, (3, 3)), color=cols[tech])
        axes[0, j].set_title(c + city_mark(results[c], peak=True), loc="left", fontsize=13, color=INK)
        axes[1, j].set_xlabel("coolant supply temperature at the rack (°C)")
        axes[0, j].set_ylim(-4, 104); axes[1, j].set_ylim(-0.1, 2.3)
        for ax in axes[:, j]:
            ax.grid(True, color=GRID, lw=0.5); ax.set_xticks(CLASSES); ax.tick_params(length=0)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            if j:
                ax.set_yticklabels([])
    axes[0, 0].set_ylabel("chiller capacity still needed\n(% of heat load)")
    axes[1, 0].set_ylabel("water use\n(litres per kWh of heat)")
    fig.suptitle("Warmer coolant shrinks the chiller plant; the heat rejection choice decides the water bill",
                 x=0.07, ha="left", fontsize=15, fontweight="bold", y=1.03)
    fig.text(0.07, 0.962, "Top: largest chiller share needed in any hour of the typical year (solid) and at the 20-year extreme "
             "dry-bulb (dry cooler) or wet-bulb (tower) temperature (dashed, open markers).", fontsize=9.5, color=MUTED)
    fig.text(0.07, 0.936, "Bottom: yearly average water use including bleed-off. Adiabatic: from pads wetted only as much as needed "
             "(solid, the minimum) to pads fully wet whenever they are on (dashed).", fontsize=9.5, color=MUTED)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper right", bbox_to_anchor=(0.905, 0.915), ncol=3,
               frameon=False, fontsize=10)
    notes = [f"Chiller share = shortfall / {LOOP_DT:g} K coolant rise. Water: air warms {COIL_AIR_DT:g} K across the cooler coil; "
             f"{TOWER_CYCLES:g} cycles of concentration for tower and pads; tower figure assumes all heat leaves by evaporation "
             "(somewhat high on the humid coast, low in hot dry air, where the tower also cools the air)."]
    peak = [c for c in cities if results[c]["humid_peak_above_extreme"] and not results[c]["suspect_humidity"]]
    if peak:
        notes.append("§ " + ", ".join(peak) + ": the most humid hours of this typical-year file are above the 20-year wet bulb in its own header ("
                     + "; ".join(f"{results[c]['twb_max']:.1f} against {results[c]['design']['wb_n20']:.1f} °C" for c in peak)
                     + "), so the tower's solid line lies above its dashed line. One of the two is wrong; the file cannot say which.")
    tail = [c for c in cities if results[c]["humid_tail_inconsistent"] and not results[c]["suspect_humidity"]]
    if tail:
        notes.append("† " + ", ".join(tail) + ": more hours above the header's 0.4 % wet bulb than expected; tower and adiabatic sizes may be pessimistic.")
    coin = [c for c in cities if results[c]["coincidence_inconsistent"] and not results[c]["suspect_humidity"]]
    if coin:
        notes.append("‡ " + ", ".join(coin) + ": the hottest hours in this file are more than 3 K (wet bulb) more humid than its header's "
                     "coincident value; the adiabatic sizes may be pessimistic.")
    flagged = [c for c in cities if results[c]["suspect_humidity"]]
    if flagged:
        notes.append("* " + ", ".join(flagged) + ": the humidity record in this weather file looks unreliable; treat its tower and adiabatic lines with caution.")
    notes.append("Model result, not a measurement.")
    for i, note in enumerate(notes):
        fig.text(0.07, 0.035 - 0.024 * i, note, fontsize=8.5, color=MUTED, va="center")
    fig.subplots_adjust(top=0.85, bottom=0.115 + 0.024 * (len(notes) - 1))
    fig.savefig(path, bbox_inches="tight", pad_inches=0.25)
    plt.close(fig)


def fig_heat_humidity(results, weather, path):
    """Every hour of the year as dry-bulb against wet-bulb: peak heat and peak humidity are different hours."""
    cities = [c for c in ("Dubai", "Abu Dhabi", "Riyadh") if c in results] or list(results)[:3]
    fig, axes = plt.subplots(1, len(cities), figsize=(5.4 * len(cities), 5.6), dpi=200, sharey=True,
                             gridspec_kw=dict(wspace=0.06))
    axes = np.atleast_1d(axes)
    # lower edges chosen from the data so that every hour is drawn
    X0 = float(np.floor(min(5.0, *(weather[c]["tdb"].min() for c in cities))))
    Y0 = float(np.floor(min(2.0, *(results[c]["twb"].min() for c in cities))))
    Y1 = float(max(34.0, np.ceil(max(results[c]["twb"].max() for c in cities)) + 1))
    # the colour scale starts above the darkest end of the map, so that a cell holding one hour is visible
    from matplotlib.colors import LinearSegmentedColormap
    HEX_CMAP = LinearSegmentedColormap.from_list("magma_lifted", plt.get_cmap("magma")(np.linspace(0.22, 1.0, 256)))
    for ax, c in zip(axes, cities):
        w, r = weather[c], results[c]
        ax.hexbin(w["tdb"], r["twb"], gridsize=38, cmap=HEX_CMAP, mincnt=1, bins="log", extent=(X0, 50, Y0, Y1),
                  linewidths=0)
        d, k = r["design"], r["coincidence"]
        ax.plot([X0, Y1], [X0, Y1], color=MUTED, lw=0.8, ls=(0, (4, 3)))
        ax.text(12.5, 15.2, "100 % humidity", color=MUTED, fontsize=8.5, rotation=45, rotation_mode="anchor",
                transform_rotates_text=True, ha="center", va="center")
        if d:
            ax.plot(d["db_04"], d["mcwb_04"], marker="o", ms=9, mfc="none", mec="#5aa9e6", mew=2)
            ax.annotate(f"hot design point\n{d['db_04']:.1f} °C dry bulb,\n{d['mcwb_04']:.1f} °C wet bulb", (d["db_04"], d["mcwb_04"]),
                        (0.97, 0.30), textcoords="axes fraction", ha="right", va="top", fontsize=9, color="#5aa9e6",
                        arrowprops=dict(arrowstyle="-", color="#5aa9e6", lw=0.8, shrinkA=2, shrinkB=6, relpos=(0.8, 1.0)))
            ax.plot(d["mcdb_04"], d["wb_04"], marker="s", ms=8, mfc="none", mec="#57b894", mew=2)
            ax.annotate(f"humid design point\n{d['mcdb_04']:.1f} °C dry bulb,\n{d['wb_04']:.1f} °C wet bulb", (d["mcdb_04"], d["wb_04"]),
                        (0.04, 0.955), textcoords="axes fraction", ha="left", va="top", fontsize=9, color="#57b894",
                        arrowprops=dict(arrowstyle="-", color="#57b894", lw=0.8, shrinkA=2, shrinkB=6,
                                        relpos=(1.0, 0.5)))
        ax.set_title(c + city_mark(r, peak=True), loc="left", fontsize=13, color=INK)
        ax.set_xlabel("dry-bulb temperature (°C)")
        ax.set_xlim(X0, 50); ax.set_ylim(Y0, Y1)
        ax.grid(True, color=GRID, lw=0.5); ax.tick_params(length=0)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.text(0.97, 0.035, f"hours at or above 40 °C dry bulb\nand 30 °C wet bulb: {k['hours_db40_wb30']} of {r['hours']}",
                transform=ax.transAxes, fontsize=9, color=INK, va="bottom", ha="right")
    axes[0].set_ylabel("wet-bulb temperature (°C)")
    fig.suptitle("Peak heat and peak humidity are different hours", x=0.07, ha="left", fontsize=15,
                 fontweight="bold", y=1.0)
    fig.text(0.07, 0.925, "Every hour of a typical year (brighter = more hours). Circles and squares: ASHRAE 0.4 % design "
             "conditions with their coincident values, from the weather file header (each is exceeded about 35 hours a year).",
             fontsize=9.5, color=MUTED)
    notes = []
    tail = [c for c in cities if results[c]["humid_tail_inconsistent"] and not results[c]["suspect_humidity"]]
    if tail:
        notes.append(f"† {', '.join(tail)}: more hours above the header's 0.4 % wet bulb than expected "
                     + "; ".join(f"({results[c]['quality']['hours_above_design_wb']}, about 35 expected)" for c in tail) + ".")
    coin = [c for c in cities if results[c]["coincidence_inconsistent"] and not results[c]["suspect_humidity"]]
    if coin:
        notes.append(f"‡ {', '.join(coin)}: the hottest hours in this file are more than 3 K (wet bulb) more humid than the header's coincident value.")
    peak = [c for c in cities if results[c]["humid_peak_above_extreme"] and not results[c]["suspect_humidity"]]
    if peak:
        notes.append(f"§ {', '.join(peak)}: the most humid hours in this file are above the header's 20-year extreme wet bulb. "
                     "File and header disagree; the file cannot say which is right.")
    flagged = [c for c in cities if results[c]["suspect_humidity"]]
    if flagged:
        notes.append(f"* {', '.join(flagged)}: the humidity record in this weather file looks unreliable.")
    notes.append("Typical-year weather files (TMYx), built from airport records; not a measurement at a site.")
    for i, note in enumerate(notes):
        fig.text(0.07, 0.02 - 0.024 * i, note, fontsize=8.5, color=MUTED, va="center")
    fig.subplots_adjust(top=0.84, bottom=0.11 + 0.024 * max(0, len(notes) - 1) if notes else None)
    fig.savefig(path, bbox_inches="tight", pad_inches=0.25)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--city", help="only files whose name contains this text")
    args = ap.parse_args()
    files = sorted((HERE / "weather").glob("*.epw"))
    if args.city:
        want = args.city.lower()
        keys = [k.lower() for k, v in CITY_NAMES.items() if v.lower() == want]       # display name, e.g. Manama
        files = [f for f in files if want.replace(" ", ".") in f.name.lower() or any(k in f.name.lower() for k in keys)]
    if not files:
        raise SystemExit(f"No weather file in weather/ has '{args.city}' in its name." if args.city
                         else "No weather files found in weather/. Run: python3 get_weather.py")
    # a one-city run gets its own folder, so that it cannot overwrite the all-city tables next to the all-city figures
    out = HERE / "results" / (args.city.lower().replace(" ", "_").replace(".", "_") if args.city else "")
    out.mkdir(parents=True, exist_ok=True)
    results, weather = {}, {}
    # the newest file of a station is read first, so it keeps the station's name
    years = lambda f: [int(y) for y in re.findall(r"(?<!\d)(?:19|20)\d\d(?!\d)", f.stem)] or [0]
    for f in sorted(files, key=lambda f: -max(years(f))):
        m = TMYX.match(f.stem)         # e.g. ARE_AZ_Al.Ain.Intl.AP.412180_TMYx.2011-2025 -> Al Ain
        if m and m["wmo"] in CITY_NAMES:
            name = CITY_NAMES[m["wmo"]]
        elif m:
            name = re.sub(r"(\.Intl)?(\.AP)?$", "", m["station"]).replace(".", " ")
        else:                          # another naming scheme (IWEC, PVGIS, ...): the file name
            name = f.stem
        if name in results:            # a second file for one station: listed under its file name
            print(f"  note: a second weather file for {name} ({f.name}); it is listed under its file name")
            name = f.stem
        w = read_epw(f)
        results[name], weather[name] = analyse(w), w
    cities = [c for c in ORDER if c in results] + [c for c in results if c not in ORDER]

    with open(out / "gulf_free_cooling.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["city", "heat_rejection", "coolant_supply_c", "chiller_free_hours_pct", "chiller_hours",
                     "heat_needing_chiller_pct", "chiller_size_typical_year_peak_pct", "chiller_size_exceeded_35h_pct",
                     "chiller_size_at_0.4pct_design_pct", "chiller_size_at_20yr_extreme_pct", "water_l_per_kwh_heat_minimum",
                     "water_l_per_kwh_heat_pads_on_off"])

        def num(v, nd):
            return "" if v is None or v != v else round(v, nd)

        for c in cities:
            for tech in TECH:
                for cls in CLASSES:
                    r = results[c]["tech"][tech][cls]
                    wr.writerow([c, tech, cls, round(r["free_hours_pct"], 2), r["chiller_hours"], round(r["chiller_heat_pct"], 2),
                                 round(r["chiller_size_pct"], 1), round(r["chiller_size_p996_pct"], 1), num(r["chiller_size_design04_pct"], 1),
                                 num(r.get("chiller_size_extreme_pct"), 1), round(r["water_l_per_kwh"], 3),
                                 num(r.get("water_on_off_l_per_kwh"), 3)])
    print("\nRoom air coolers (for the air-cooled share of the load, needing %g C chilled water): hours a tower could make it" % AIR_LOOP_WATER)
    print("   " + ", ".join(f"{c} {results[c]['air_loop_free_pct']:.0f} %" for c in cities))
    print("   with the approach from tower theory (band): "
          + ", ".join(f"{c} {results[c]['air_loop_free_theory_pct'][0]:.0f} to {results[c]['air_loop_free_theory_pct'][1]:.0f} %" for c in cities))
    slim = {c: dict(station=results[c]["station"], source=weather[c]["source"], design=results[c]["design"],
                    tdb_max=round(results[c]["tdb_max"], 1), twb_max=round(results[c]["twb_max"], 1),
                    air_loop_free_pct=round(results[c]["air_loop_free_pct"], 1),
                    air_loop_free_theory_pct=[round(x, 1) for x in results[c]["air_loop_free_theory_pct"]],
                    tower_sensitivity={k: {a: round(b, 2) for a, b in v.items()}
                                       for k, v in results[c]["tower_sensitivity"].items()},
                    humid_tail_inconsistent=results[c]["humid_tail_inconsistent"],
                    humid_peak_above_extreme=results[c]["humid_peak_above_extreme"],
                    coincidence_inconsistent=results[c]["coincidence_inconsistent"],
                    air_economiser_pct=round(results[c]["air_economiser_pct"], 2),
                    air_economiser_simple_pct=round(results[c]["air_economiser_simple_pct"], 1),
                    air_economiser_rh50_pct=round(results[c]["air_economiser_rh50_pct"], 1),
                    approach_sensitivity={a: {k: round(v, 2) for k, v in d.items()}
                                          for a, d in results[c]["approach_sensitivity"].items()},
                    rounding=dict(whole_degree_pct=round(results[c]["rounding"]["whole_degree_pct"], 1),
                                  dry={k: {m: round(x, 1) for m, x in d.items()}
                                       for k, d in results[c]["rounding"]["dry"].items()}),
                    coincidence={k: (v if isinstance(v, int) else round(v, 1)) for k, v in results[c]["coincidence"].items()},
                    quality={k: round(v, 2) for k, v in results[c]["quality"].items()},
                    suspect_humidity=results[c]["suspect_humidity"],
                    threshold={t: {k: round(v, 2) for k, v in results[c]["threshold"][t].items()} for t in TECH},
                    outdoor_p995={k: round(v, 2) for k, v in results[c]["outdoor_p995"].items()},
                    tower_corners_dropped=results[c]["tower_corners_dropped"],
                    tech={t: {str(k): {a: (None if b != b else round(b, 2)) for a, b in results[c]["tech"][t][k].items()}
                              for k in CLASSES} for t in TECH})
            for c in cities}
    json.dump(dict(assumptions=dict(dry_approach=DRY_APPROACH, tower_approach=TOWER_APPROACH, tower_approach_alt=TOWER_APPROACH_ALT,
                                    tower_hx=TOWER_HX, cdu_approach=CDU_APPROACH, pad_efficiency=PAD_EFFICIENCY, loop_dt=LOOP_DT,
                                    bleed=round(BLEED, 4), tower_cycles=TOWER_CYCLES, pad_cycles=PAD_CYCLES,
                                    coil_air_dt=COIL_AIR_DT, h_fg=H_FG, tower_ranges=list(TOWER_RANGES), tower_lg=list(TOWER_LG),
                                    classes=CLASSES),
                   cities=slim), open(out / "gulf_free_cooling.json", "w"), indent=1)

    print("Outside air used directly: hours inside the ASHRAE recommended envelope (dry bulb <= %g C, dew point %g to %g C, "
          "RH <= %g %%)" % (ECONOMISER_DB, ECONOMISER_DP_MIN, ECONOMISER_DP, ECONOMISER_RH))
    print("   " + ", ".join(f"{c} {results[c]['air_economiser_pct']:.0f} %" for c in cities))
    print("   with the 50 % RH limit: " + ", ".join(f"{c} {results[c]['air_economiser_rh50_pct']:.0f} %" for c in cities))
    print("   dry bulb and upper dew point only: " + ", ".join(f"{c} {results[c]['air_economiser_simple_pct']:.0f} %" for c in cities))
    print("Dry cooler, 45 C coolant at the rack: chiller-free hours for a total outdoor-to-coolant step of "
          + " / ".join(f"{a:g}" for a in APPROACHES) + " K")
    for c in cities:
        print(f"   {c:12} " + " / ".join(f"{results[c]['approach_sensitivity'][f'{a:g}']['45']:3.0f}" for a in APPROACHES) + " %")
    print("Rounding band: share of whole-degree readings, and the dry-cooler count at 45 C with hours exactly on the "
          "limit counted / not counted")
    for c in cities:
        r = results[c]["rounding"]
        print(f"   {c:12} {r['whole_degree_pct']:3.0f} % whole degrees    {r['dry']['45']['counted']:.1f} / {r['dry']['45']['not_counted']:.1f} %")
    print("Hottest 1 % of hours (dry bulb / wet bulb)  vs  most humid 1 % of hours (dry bulb / wet bulb):")
    for c in cities:
        k = results[c]["coincidence"]
        print(f"   {c:12} {k['hottest_1pct_db']:.1f} / {k['hottest_1pct_wb']:.1f}    vs    {k['humid_1pct_db']:.1f} / {k['humid_1pct_wb']:.1f}"
              f"    hours with dry bulb >= 40 and wet bulb >= 30: {k['hours_db40_wb30']}; >= 42 and >= 27: {k['hours_db42_wb27']}")
    print("Cooling tower: chiller-free hours at 30/35/40/45 C with %g K in every hour  |  %g K in every hour  |  the approach "
          "from tower theory, range %g to %g K and water-to-air ratio %g to %g, low to high (its size in K at 15/20/25/30 C wet bulb)"
          % (TOWER_APPROACH, TOWER_APPROACH_ALT, *TOWER_RANGES, *TOWER_LG))
    for c in cities:
        t = results[c]["tower_sensitivity"]
        print(f"   {c:12} " + "  |  ".join("/".join(f"{t[k][str(x)]:3.0f}" for x in CLASSES) for k in ("fixed", "fixed_alt")) + "  |  "
              + "/".join(f"{t['theory_low'][str(x)]:.0f}-{t['theory_high'][str(x)]:.0f}" for x in CLASSES)
              + "   (" + "/".join(f"{t['approach_at_wb_low'][str(x)]:.1f}-{t['approach_at_wb_high'][str(x)]:.1f}" for x in (15, 20, 25, 30)) + ")")
    print("Chiller size, % of heat load, at 30/35/40/45 C: largest hour of the typical year  |  exceeded 35 hours a year  |  "
          "ASHRAE 0.4 % design point  |  20-year extreme")
    for c in cities:
        for t in TECH:
            r = results[c]["tech"][t]
            ext = "/".join(f"{r[k]['chiller_size_extreme_pct']:3.0f}" for k in CLASSES) if "chiller_size_extreme_pct" in r[CLASSES[0]] else "not available"
            print(f"   {c:12} {t:10} " + "/".join(f"{r[k]['chiller_size_pct']:3.0f}" for k in CLASSES) + "  |  "
                  + "/".join(f"{r[k]['chiller_size_p996_pct']:3.0f}" for k in CLASSES) + "  |  "
                  + "/".join(f"{r[k]['chiller_size_design04_pct']:3.0f}" for k in CLASSES) + "  |  " + ext)
    print("Adiabatic cooler water, L per kWh of heat, at 30/35/40/45 C: minimum (pads wetted as needed)  |  pads fully wet when on")
    for c in cities:
        r = results[c]["tech"]["adiabatic"]
        print(f"   {c:12} " + "/".join(f"{r[k]['water_l_per_kwh']:.2f}" for k in CLASSES) + "  |  "
              + "/".join(f"{r[k]['water_on_off_l_per_kwh']:.2f}" for k in CLASSES))
    print(f"{'city':12} design DB/WB   dry cooler: chiller-free hours at 30/35/40/45 C   adiabatic            tower")
    for c in cities:
        r, d = results[c], results[c]["design"]
        row = "   ".join("/".join(f"{pct_label(r['tech'][t][k]['free_hours_pct']):>3}" for k in CLASSES) for t in TECH)
        print(f"{c + city_mark(r):14} " + (f"{d['db_04']:.1f}/{d['wb_04']:.1f}" if d else "    -    ") + f"    {row}")
    print("Coolant supply temperature needed for 99.5 % of hours without a chiller (dry / adiabatic / tower), "
          "and the outdoor 99.5 % dry bulb / wet bulb:")
    for c in cities:
        t, o = results[c]["threshold"], results[c]["outdoor_p995"]
        print(f"   {c:12} {t['dry']['p995']:.1f} / {t['adiabatic']['p995']:.1f} / {t['tower']['p995']:.1f} C"
              f"      outdoor {o['db']:.1f} / {o['wb']:.1f} C")
    for c in cities:
        q = results[c]["quality"]
        if results[c]["suspect_humidity"]:
            share = (f", {q['pct_hours_above_design_wb']:.1f} % of hours above the 0.4 % design wet bulb"
                     if "pct_hours_above_design_wb" in q else "")
            print(f"  * {c}: humidity data look unreliable (highest dew point {q['max_dew_point']:.1f} C{share}). "
                  f"Treat its adiabatic and tower results with caution.")
        if results[c]["humid_tail_inconsistent"]:
            print(f"  † {c}: the most humid hours exceed the file's own design values ({q['hours_above_design_wb']} hours above the "
                  f"0.4 % wet bulb, about 35 expected; 99.6th percentile {q['wb_p996_minus_design']:+.1f} K against the header; "
                  f"file maximum {results[c]['twb_max']:.1f} C against a 20-year extreme of {results[c]['design'].get('wb_n20', float('nan')):.1f} C). "
                  f"Its adiabatic and tower results may be pessimistic.")
        elif results[c]["humid_peak_above_extreme"] and not results[c]["suspect_humidity"]:
            print(f"    {c}: the most humid hour in the file ({results[c]['twb_max']:.1f} C wet bulb) is above the header's 20-year "
                  f"extreme ({results[c]['design']['wb_n20']:.1f} C); this affects the largest-hour chiller size only.")
        if results[c]["coincidence_inconsistent"]:
            print(f"  ‡ {c}: wet bulb in the hottest hours is {q['mcwb_file']:.1f} C in the file against {results[c]['design']['mcwb_04']:.1f} C "
                  f"in the header (coincident with the 0.4 % dry bulb). The adiabatic results depend on it and may be pessimistic.")
    if len(results) > 1:
        fig_matrix(results, out / "gulf_free_cooling_matrix.png")
        fig_tradeoff(results, out / "gulf_tradeoff.png")
        fig_heat_humidity(results, weather, out / "gulf_heat_vs_humidity.png")
    for c in cities:
        if c in ("Dubai", "Abu Dhabi", "Riyadh") or len(results) == 1:
            fig_carpet(c, weather[c], results[c], out / f"carpet_{c.lower().replace(' ', '_')}.png")
    print(f"\nresults: {out}")


if __name__ == "__main__":
    main()
