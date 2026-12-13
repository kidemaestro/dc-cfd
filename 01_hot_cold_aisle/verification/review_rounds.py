#!/usr/bin/env python3
"""Draw examples/review_rounds.png: findings per review round, as listed on the study page (section "What independent review found")."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BG, INK, MUTED, GRID = "#0d1117", "#e8eaed", "#9aa3ad", "#2a313a"
BAR, KEY = "#8ab4f8", "#f2a93b"
ROUNDS = ["Round 1", "Round 2", "Round 3", "Round 4", "Round 5", "Round 6", "Re-test"]
COUNTS = [24, 8, 33, 31, 22, 49, 19]
KEY_FINDINGS = {0: "Grille pressure referenced\nto the floor: one rack\nread 3.2 K too hot",
                1: "Averaged before the room\nhad settled: 3.3 K off\nat one rack"}

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 15, "text.color": INK,
                     "axes.edgecolor": GRID, "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED})
fig = plt.figure(figsize=(16, 9), facecolor=BG)
ax = fig.add_axes([0.06, 0.17, 0.90, 0.58], facecolor=BG)
x = range(len(COUNTS))
cols = [KEY if i in KEY_FINDINGS else (MUTED if r == "Re-test" else BAR) for i, r in enumerate(ROUNDS)]
ax.bar(x, COUNTS, width=0.56, color=cols, zorder=3)
for i, n in enumerate(COUNTS):
    ax.text(i, n + 1.0, str(n), ha="center", va="bottom", fontsize=18, color=INK, zorder=4)
PLACE = {0: (-0.28, 52, (0.2, 0.0)), 1: (1.32, 44, (0.0, 0.0))}   # text x, text bottom y, where the leader leaves the text
for i, txt in KEY_FINDINGS.items():
    tx, ty, rel = PLACE[i]
    ax.annotate(txt + "\nAll automatic checks passed.", xy=(i, COUNTS[i] + 6.5), xytext=(tx, ty),
                fontsize=14, color=INK, ha="left", va="bottom", linespacing=1.25,
                arrowprops=dict(arrowstyle="-", color=KEY, lw=1.6, shrinkA=4, shrinkB=0, relpos=rel), zorder=5)
ax.set_xticks(list(x), ROUNDS, fontsize=16)
ax.set_ylim(0, 74)
ax.set_yticks([])
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.tick_params(axis="x", length=0, pad=10)

fig.text(0.06, 0.93, "Six rounds of AI review of this study: findings per round", fontsize=26, weight="bold", color=INK, va="top")
fig.text(0.06, 0.865, "Each round reviewed the corrected model, scripts and page. Most findings were in scripts, wording and sources.\n"
         "Orange: the rounds whose main finding moved rack temperatures by about 3 K.", fontsize=15, color=MUTED, va="top", linespacing=1.4)
fig.text(0.06, 0.055, "Counts as listed on the study page; round 6 = 25 on scripts and climate module + 24 on sources. Two further re-tests found smaller\n"
         "defects and are not counted. The reviewers were AI passes, not human experts. Every result was recomputed after the corrections.",
         fontsize=12.5, color=MUTED, va="top", linespacing=1.4)
out = Path(__file__).resolve().parents[2] / "examples" / "review_rounds.png"
fig.savefig(out, dpi=200, facecolor=BG)
print(out)
