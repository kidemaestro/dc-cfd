#!/usr/bin/env python3
"""Put several finished runs side by side: plan views + trend charts.

    python3 compare.py --runs legacy:5 ai14:14.3 ai29:28.6 baseline:43 \\
        --xlabel "AI rack power (kW)" --unit kW --out power_sweep \\
        --title "How much AI can a legacy 5 kW row take?"

Each --runs entry is <run name>:<number for the x axis>, or <run name>:<text label> for
scenarios that are not a number (containment types, tile types ...).
Needs the cached result of each run (runs/<name>/result.vtu + result.json), which run.py
leaves behind. Output: comparisons/<out>.png and comparisons/<out>.csv
"""
import argparse
import csv
import json
import textwrap
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import yaml
from matplotlib.transforms import Bbox

import foamcase
import post
from post import BG, CRIT, GRID, INK, MUTED, WARN

HERE = Path(__file__).resolve().parent
LINE = "#8ab4f8"


def _number(text):
    try:
        return float(text)
    except ValueError:
        return None


def read_run(name):
    case = HERE / "runs" / name
    P = yaml.safe_load(open(case / "params_used.yaml"))
    L = foamcase.layout(P)
    mesh, _, _ = post.load(case, L, P)
    res = json.load(open(case / "result.json"))
    hot = np.array([r["inlet_hot"] for r in res["racks"]])
    rec, allow = res["room"]["recommended_c"], res["room"]["allowable_c"]
    room = res["room"]
    return dict(name=name, P=P, L=L, mesh_pt=mesh.cell_data_to_point_data(), res=res,
                hottest=float(hot.max()), mean_inlet=float(np.mean([r["inlet_mean"] for r in res["racks"]])),
                hottest_se=float(res["racks"][int(hot.argmax())].get("inlet_hot_se") or 0.0),
                n_rec_range=room.get("racks_above_recommended_range"), n_all_range=room.get("racks_above_allowable_range"),
                air_share=room["rack_flow_m3s"] / room["rack_flow_design_m3s"] if room.get("rack_flow_design_m3s") else 1.0,
                sealed=P.get("containment", "none") not in (None, "none"),
                n_rec=int((hot > rec).sum()), n_all=int((hot > allow).sum()), n=len(hot), rec=rec, allow=allow,
                cls=res["room"]["limit_class"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", nargs="+", required=True, metavar="NAME:X")
    ap.add_argument("--xlabel", required=True)
    ap.add_argument("--unit", default="")
    ap.add_argument("--title", default="")
    ap.add_argument("--subtitle", default="")
    ap.add_argument("--out", default="comparison")
    args = ap.parse_args()

    runs = []
    for item in args.runs:
        name, x = item.rsplit(":", 1)
        r = read_run(name)
        r["label"], r["x"] = x, _number(x)
        runs.append(r)
        print(f"  {name:<12} {x:<14} hottest inlet {r['hottest']:.1f} C   "
              f">{r['rec']:g} C: {r['n_rec']}/{r['n']}   >{r['allow']:g} C: {r['n_all']}/{r['n']}")
    numeric = all(r["x"] is not None for r in runs)
    x = np.array([r["x"] for r in runs]) if numeric else np.arange(len(runs), dtype=float)
    rec, allow, cls = runs[0]["rec"], runs[0]["allow"], runs[0]["cls"]

    n = len(runs)
    fig = plt.figure(figsize=(16, 9), dpi=200)
    fig.text(0.035, 0.945, args.title or args.xlabel, fontsize=21, fontweight="bold", va="center")
    if args.subtitle:
        fig.text(0.035, 0.900, args.subtitle, fontsize=11.5, color=MUTED, va="center")
    band = float(runs[0]["P"]["plots"].get("inlet_band_m", 0.4))
    fig.text(0.035, 0.022, f"OpenFOAM v1912 buoyantSimpleFoam, k-ε RANS. Plan views "
             f"{runs[0]['P']['plots']['plan_height']:g} m above the floor. Inlet temperature = hottest {band:g} m band "
             f"of each rack intake. Limits: ASHRAE TC 9.9 class {cls}. Model result, not a measurement."
             + (" Bars: ±2 standard errors of the sampling (hottest inlet) and the counts within them; points whose bars overlap "
                "are not resolved." if any(2 * r["hottest_se"] >= 0.05 for r in runs) else ""),
             fontsize=9, color=MUTED, va="center", wrap=True)

    # ---- row of plan views -------------------------------------------------
    left, right, gap = 0.035, 0.925, 0.012
    w = (right - left - gap * (n - 1)) / n
    aspect = runs[0]["L"]["size"][0] / runs[0]["L"]["size"][1]          # height / width of the room in plan
    h = min(0.40, w * aspect * 16 / 9)
    top = 0.83
    long = (not numeric) and any(len(r["label"]) > (16 if n <= 4 else 11) for r in runs)
    for i, r in enumerate(runs):
        ax = fig.add_axes([left + i * (w + gap), top - h, w, h])
        im = post.draw_plan(ax, r["mesh_pt"], r["L"], r["P"], compact=True)
        head = f"{r['x']:g} {args.unit}".strip() if numeric else r["label"].replace("_", " ")
        size = 13 if n <= 5 else 11
        if long:                                           # long text labels get a line to themselves
            ax.annotate(head, (0, 1), (0, 22), xycoords="axes fraction", textcoords="offset points",
                        fontsize=size - 1.5, fontweight="bold", color=INK, va="bottom")
        else:
            ax.set_title(head, loc="left", fontsize=size, fontweight="bold", color=INK, pad=6)
        ax.set_title(f"hottest inlet {r['hottest']:.0f} °C", loc="left" if long else "right",
                     fontsize=10 if n <= 5 else 8.5, color=MUTED, pad=6)
        if r["air_share"] < 0.97 or r["sealed"]:            # what the picture does not show
            note = [f"racks get {100 * r['air_share']:.0f} % of design air"] if r["air_share"] < 0.97 else []
            note += ["containment sealed (best case)"] if r["sealed"] else []
            ax.text(0, -0.03, "\n".join(note), transform=ax.transAxes, fontsize=8.5 if n <= 5 else 7.5, color=MUTED,
                    va="top", ha="left")
    post._colorbar(fig, im, fig.add_axes([0.94, top - h, 0.008, h]), "vertical")

    # ---- trend charts ------------------------------------------------------
    y0, hh = 0.11, top - h - 0.11 - 0.115
    ax1 = fig.add_axes([left + 0.02, y0, 0.40, hh])
    ax2 = fig.add_axes([0.545, y0, 0.38, hh])
    for ax in (ax1, ax2):
        ax.set_facecolor(BG)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
        ax.tick_params(length=0, labelsize=9.5)
        ax.set_xticks(x); ax.set_xlabel(args.xlabel)
        if not numeric:
            ax.set_xticklabels([textwrap.fill(r["label"].replace("_", " "), 14) for r in runs])
        pad = 0.06 * (x.max() - x.min()) if n > 1 else 0.5
        ax.set_xlim(x.min() - pad, x.max() + (pad if numeric else 0.42 * (x.max() - x.min() + pad)))   # room for the limit labels
    style = dict(lw=2 if numeric else 0, marker="o", ms=7, zorder=3)

    hot = np.array([r["hottest"] for r in runs])
    mean = np.array([r["mean_inlet"] for r in runs])
    ax1.plot(x, hot, color=LINE, label="hottest rack", **style)
    se2 = np.array([2 * r["hottest_se"] for r in runs])
    if (se2 >= 0.05).any():
        ax1.errorbar(x, hot, yerr=np.where(se2 >= 0.05, se2, 0), fmt="none", ecolor=LINE, elinewidth=1.4, capsize=4, zorder=3)
    ax1.plot(x, mean, color=MUTED, label="average of all racks", **{**style, "ms": 5})
    labels = [ax1.annotate(f"{yi:.0f}°", (xi, yi + (e if e >= 0.05 else 0)), (0, 7), textcoords="offset points", ha="center",
                           fontsize=9.5, color=INK, zorder=4, bbox=dict(boxstyle="square,pad=0.1", fc=BG, ec="none"))
              for xi, yi, e in zip(x, hot, se2)]
    supply = runs[0]["P"]["cooling"]["supply_temp_c"]
    ax1.set_ylim(min(supply, hot.min()) - 1, max(hot.max() + se2.max(), allow) + 4.5)
    # limit labels: the first of four places that covers no point, error bar or value label
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    busy = [t.get_window_extent(rend) for t in labels]
    for xi, yi, e, m in zip(x, hot, se2, mean):
        for lo, hi in ((yi - e, yi + e), (m, m)):
            (x0, y0), (x1, y1) = ax1.transData.transform([(xi, lo), (xi, hi)])
            busy.append(Bbox([[x0 - 9, y0 - 9], [x1 + 9, y1 + 9]]))
    if numeric:                                            # the lines between the points
        for ys in (hot, mean):
            for f in np.linspace(0, 1, 40):
                for a in range(n - 1):
                    px, py = ax1.transData.transform((x[a] + f * (x[a + 1] - x[a]), ys[a] + f * (ys[a + 1] - ys[a])))
                    busy.append(Bbox([[px - 3, py - 3], [px + 3, py + 3]]))
    x_lo, x_hi = ax1.get_xlim()
    spots = [(x_hi, "right"), (x_lo, "left")] + [((x[a] + x[a + 1]) / 2, "center") for a in range(n - 1)]
    for y, text in ((rec, f"recommended max {rec:g} °C"), (allow, f"{cls} allowable max {allow:g} °C")):
        ax1.axhline(y, color=MUTED, lw=0.8, ls=(0, (4, 3)), zorder=2)
        tries = [(xp, ha, dy, va) for xp, ha in spots for dy, va in ((0.3, "bottom"), (-0.3, "top"))]
        for k, (xp, ha, dy, va) in enumerate(tries):
            t = ax1.text(xp, y + dy, text, color=MUTED, fontsize=8.5, ha=ha, va=va)
            if not any(t.get_window_extent(rend).overlaps(b) for b in busy):
                break
            t.remove()
        else:                                              # nowhere free: the first place
            xp, ha, dy, va = tries[0]
            t = ax1.text(xp, y + dy, text, color=MUTED, fontsize=8.5, ha=ha, va=va)
        busy.append(t.get_window_extent(rend))
    ax1.yaxis.set_major_locator(plt.MultipleLocator(5))
    ax1.set_ylabel("°C")
    ax1.legend(loc="upper left", frameon=False, fontsize=9, ncol=2, borderaxespad=0.1, labelcolor=INK)
    ax1.set_title("Rack inlet temperature", loc="left", fontsize=11.5, color=INK)

    total = runs[0]["n"]
    for key, color, label in (("n_rec", WARN, f"above recommended ({rec:g} °C)"),
                              ("n_all", CRIT, f"above {cls} allowable ({allow:g} °C)")):
        yv = np.array([r[key] for r in runs])
        ax2.plot(x, yv, color=color, label=label, **style)
        dx = 0.018 * (x.max() - x.min() if n > 1 else 1) * (-1 if key == "n_rec" else 1)
        for xi, r in zip(x, runs):
            rng = r.get(key + "_range")
            if rng and rng[1] > rng[0]:                   # counts within two standard errors
                v = r[key]
                ax2.errorbar(xi + dx, v, yerr=[[v - rng[0]], [rng[1] - v]], fmt="none", ecolor=color, elinewidth=1.4,
                             capsize=4, zorder=3)
        for xi, yi, r in zip(x, yv, runs):
            if key == "n_all" and r["n_all"] == r["n_rec"]:
                continue                                   # same point as the other series: label once
            ax2.annotate(f"{yi}", (xi, yi), (0, 8 if key == "n_rec" else -15), textcoords="offset points",
                         ha="center", fontsize=9.5, color=INK)
    ax2.set_ylim(-1.5, total + 2.5); ax2.set_yticks(range(0, total + 1, 4))
    ax2.set_ylabel(f"racks (of {total})")
    ax2.legend(loc="upper left", frameon=False, fontsize=9, ncol=2, borderaxespad=0.1, labelcolor=INK)
    ax2.set_title("Racks with inlet air over the limits", loc="left", fontsize=11.5, color=INK)

    out = HERE / "comparisons"
    out.mkdir(exist_ok=True)
    fig.savefig(out / f"{args.out}.png")
    plt.close(fig)
    with open(out / f"{args.out}.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["run", "x", "hottest_inlet_c", "mean_inlet_c", "racks_above_recommended", "racks_above_allowable",
                     "rci_hi_A1", "rci_hi_H1", "shi", "rti", "return_temp_c", "bypass_fraction",
                     "heat_out_kw", "heat_in_kw", "heat_expected_at_return_kw"])
        for r in runs:
            room, chk = r["res"]["room"], r["res"]["checks"]
            wr.writerow([r["name"], r["label"], f"{r['hottest']:.2f}", f"{r['mean_inlet']:.2f}", r["n_rec"], r["n_all"],
                         f"{room['rci_hi_A1']:.1f}", f"{room['rci_hi_H1']:.1f}", f"{room['shi']:.3f}",
                         f"{room['rti']:.3f}", f"{room['return_temp_c']:.2f}",
                         "" if r["res"].get("bypass") is None else f"{r['res']['bypass']:.3f}",
                         f"{chk['heat_out_kw']:.2f}", f"{chk['power_kw']:.2f}",
                         f"{chk.get('expected_kw', chk['power_kw']):.2f}"])
    print(f"  -> {out / (args.out + '.png')}")


if __name__ == "__main__":
    main()
