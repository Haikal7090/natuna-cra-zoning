"""Figure 1 - authors' schematic: single-point vs depth-zoned tubing design (not to scale)."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch

BLUE, AMBER = "#257de0", "#f2a600"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
BLUE_L, AMBER_L = "#dbe9fa", "#fcefd0"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.facecolor": "none", "figure.facecolor": "none", "savefig.transparent": True})

fig, (a, b) = plt.subplots(1, 2, figsize=(6.4, 3.6), gridspec_kw={"width_ratios": [1.25, 1]})
fig.subplots_adjust(left=0.13, right=0.98, top=0.90, bottom=0.16, wspace=0.12)

# (a) H2S partial pressure vs depth (depth 0 = wellhead, 1 = sandface)
z = np.linspace(0, 1, 200)
p_si = 0.58 + 0.42 * z**1.05          # shut-in, normalised
p_fl = 0.50 + 0.40 * z**1.15          # flowing (lower)
lim = 0.81                             # leaner-grade limit
zs = np.interp(lim, p_si, z)           # zoning depth
a.axhspan(0, zs, color=BLUE, alpha=0.14, lw=0)
a.axhspan(zs, 1, color=AMBER, alpha=0.16, lw=0)
a.plot(p_si, z, color=INK, lw=2, label="Shut-in (governs)")
a.plot(p_fl, z, color=INK2, lw=1.4, ls="--", label="Flowing")
a.axvline(lim, color=BLUE, lw=1.2, ls=":")
a.text(lim + 0.01, 0.03, "SSC limit of\nleaner grade", color=INK, fontsize=7.5, va="top")
a.axhline(zs, color=INK2, lw=0.8)
a.text(0.36, zs - 0.015, "zoning depth z*", fontsize=7.5, color=INK, va="bottom")
a.text(0.36, zs * 0.45, "leaner grade\nqualifies", fontsize=7.5, color=INK, va="center")
a.text(0.36, (zs + 1) / 2, "higher alloy\nrequired", fontsize=7.5, color=INK, va="center")
a.set_xlim(0.34, 1.04); a.set_ylim(1, 0)
a.set_xticks([]); a.set_yticks([0, 1]); a.set_yticklabels(["Wellhead", "Sandface"])
a.set_xlabel("H$_2$S partial pressure →")
a.legend(loc="lower left", fontsize=7.5, frameon=False)
a.set_title("(a) Environment along the string", loc="left", fontsize=9, fontweight="bold")

# (b) two strings
b.set_xlim(0, 1); b.set_ylim(1, 0); b.axis("off")
w = 0.27
for x, zoned, lab in ((0.24, False, "Single-point\ndesign"), (0.64, True, "Depth-zoned\ndesign")):
    if zoned:
        b.add_patch(Rectangle((x - w/2, 0), w, zs, fc=BLUE, ec="white", lw=1.5))
        b.add_patch(Rectangle((x - w/2, zs), w, 1 - zs, fc=AMBER, ec="white", lw=1.5))
        b.plot([x - w/2 - 0.03, x + w/2 + 0.03], [zs, zs], color=INK, lw=1.2)
        b.text(x + w/2 + 0.04, zs, "crossover", fontsize=7.2, color=INK, va="center")
        b.text(x, zs / 2, "leaner\ngrade", ha="center", va="center", fontsize=7.5, color="white")
        b.text(x, (zs + 1) / 2, "higher\nalloy", ha="center", va="center", fontsize=7.5, color=INK)
    else:
        b.add_patch(Rectangle((x - w/2, 0), w, 1, fc=AMBER, ec="white", lw=1.5))
        b.text(x, 0.5, "bottomhole\nalloy,\nfull length", ha="center", va="center", fontsize=7.2, color=INK)
    b.text(x, 1.04, lab, ha="center", va="top", fontsize=8, color=INK, fontweight="bold", clip_on=False)
b.set_title("(b) Resulting tubing strings", loc="left", fontsize=9, fontweight="bold")
fig.savefig("figs/fig1_concept.png", dpi=300)
print("ok", round(zs, 3))
