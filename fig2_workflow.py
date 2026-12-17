"""Figure 2 - depth-zoned design workflow (8 steps of the abstract)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

BLUE, AMBER = "#257de0", "#f2a600"
INK, INK2, LINE = "#191919", "#555555", "#9a9a9a"
FILL_G, FILL_B = "#f4f4f2", "#e3eefc"
plt.rcParams.update({"font.family": "DejaVu Sans", "figure.facecolor": "none", "axes.facecolor": "none", "savefig.transparent": True})
fig = plt.figure(figsize=(6.4, 4.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 64); ax.set_ylim(0, 44); ax.axis("off")

def box(x, y, w, h, title, sub="", fc="white", ec=LINE, lw=0.9, fs=7.3):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.2,rounding_size=0.7", fc=fc, ec=ec, lw=lw, alpha=0.9))
    n = sub.count("\n") + 1 if sub else 0
    block = 1.55 + n * 1.45
    top = y + h / 2 + block / 2
    ax.text(x + w / 2, top, title, ha="center", va="top", fontsize=fs, fontweight="bold", color=INK)
    if sub:
        ax.text(x + w / 2, top - 1.75, sub, ha="center", va="top", fontsize=fs - 0.7, color=INK2, linespacing=1.3)

def arrow(x1, y1, x2, y2, col=INK2, ls="-"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=8, lw=1.0, color=col, ls=ls))

# bars
box(1, 38.6, 59, 4.6, "Inputs (Tables 1 and 2)", "field data · two H₂S cases · rate and tubing · grade envelopes, prices, lead times", fc=FILL_G)
box(1, 0.8, 59, 4.6, "Outputs", "zoned string per H₂S case · zoning map vs H₂S · 17Cr break-even · cost and tonnage vs single-point", fc=FILL_G)
# panels
P = [(1, 21, "Environment along the string", FILL_G, INK), (24, 16, "Selection", FILL_B, BLUE), (42, 18, "Checks and comparison", FILL_G, INK)]
for x, w, t, fc, tc in P:
    ax.add_patch(FancyBboxPatch((x, 7.0), w, 29.6, boxstyle="round,pad=0.2,rounding_size=0.9", fc=fc, ec="none", alpha=0.6))
    ax.text(x + w / 2, 35.4, t, ha="center", va="center", fontsize=7.6, fontweight="bold", color=tc)
# environment steps
env = [("1  Shut-in P–T (Eq. 1)", "static gas column, GERG-2008"),
       ("2  Flowing P–T (Eqs. 2–3)", "momentum + energy, Ramey heat loss"),
       ("3  H₂S, CO₂ loading (Eq. 4)", "partial pressure and fugacity"),
       ("4  Water phase (Eqs. 5–7)", "condensed water, in-situ pH"),
       ("5  CO₂ corrosion (Eqs. 8–11)", "dWM 1991/1995, NORSOK flagged,\nCRA calibration")]
h, gap, ytop = 4.4, 0.85, 33.8
ys = []
for i, (t, s) in enumerate(env):
    hh = h + (1.0 if i == 4 else 0)
    y0 = ytop - (i + 1) * h - i * gap - (1.0 if i == 4 else 0)
    ys.append((y0, hh)); box(2, y0, 19, hh, t, s)
for i in range(4):
    arrow(11.5, ys[i][0], 11.5, ys[i + 1][0] + ys[i + 1][1] + 0.05)
# selection
box(25, 21.8, 14, 11.6, "6a  Acceptance", "CR ≤ 0.1 mm/y\nSSC envelope\n(ISO 15156-3, Annex B)\ntemperature limit\n(Eq. 12)", ec=BLUE, lw=1.3)
box(25, 8.0, 14, 11.6, "6b  Optimal zoning", "min material +\ncrossover cost\n≤ 2 zones (Eq. 13)\nsingle-point design\nas comparator", ec=BLUE, lw=1.3)
arrow(32, 21.8, 32, 19.75, col=BLUE)
# checks
box(43, 21.8, 16, 11.6, "7  Mechanical checks", "von Mises, 3 load cases\n(Eq. 14)\nAPI TR 5C3 collapse\ncrossover, galvanic", )
box(43, 8.0, 16, 11.6, "8  Cost and supply", "alloy-content price\n(Eq. 15)\nnickel-alloy tonnage\nlead time, Monte Carlo")
arrow(51, 21.8, 51, 19.75)
# flow between groups and bars
arrow(11.5, 38.5, 11.5, 36.75); arrow(32, 38.5, 32, 36.75)
arrow(22.2, 21.8, 23.8, 21.8); arrow(40.2, 21.8, 41.8, 21.8)
arrow(51, 6.85, 51, 5.55)
# sensitivity loop
ax.add_patch(FancyArrowPatch((62.2, 3.1), (62.2, 40.9), arrowstyle="-|>", mutation_scale=8, lw=1.1, color=AMBER, ls="--"))
ax.plot([60.3, 62.2], [3.1, 3.1], color=AMBER, lw=1.1, ls="--"); ax.plot([60.3, 62.2], [40.9, 40.9], color=AMBER, lw=1.1, ls="--")
ax.text(63.0, 22, "sensitivities: H₂S content, 17Cr limit, prices, completion depth, tubing size", rotation=90, ha="center", va="center",
        fontsize=6.4, color=INK2)
fig.savefig("figs/fig2_workflow.png", dpi=300)
