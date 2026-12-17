"""Figures 3-6 of the paper (transparent PNG in figs/). Run final_basis.py first."""
import json, pickle, sys
import numpy as np, matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from natuna_cra_zoning import FT, PSI, K2F, K2C

BLUE, AMBER, GREEN, ORANGE = "#257de0", "#f2a600", "#00b894", "#f47230"
INK, INK2, GRID = "#191919", "#555555", "#bdbdbd"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "grid.alpha": 0.6,
                     "legend.frameon": False, "axes.facecolor": "none", "figure.facecolor": "none",
                     "savefig.transparent": True, "axes.titleweight": "bold", "axes.titlesize": 9, "axes.titlelocation": "left"})
R = json.load(open("out/final_results.json"))
runs = pickle.load(open("out/final_runs.pkl", "rb"))
res = {o["id"]: o for o in R["results"]}
r = runs["F1"]; z = r["z"] / FT; ZS = round(res["F1"]["zoned"]["zones"][0]["z_top_ft"]); ZB = 9625
YT = list(range(0, 9001, 2000)) + [9625]

# ---------- Figure 3: P, T, H2S ----------
fig, ax = plt.subplots(1, 3, figsize=(6.6, 3.9), sharey=True)
fig.subplots_adjust(left=0.11, right=0.985, top=0.9, bottom=0.27, wspace=0.12)
a = ax[0]
a.plot(r["si"]["P"] / PSI, z, color=INK, lw=1.8, label="Shut-in")
a.plot(r["fl"]["P"] / PSI, z, color=ORANGE, lw=1.8, ls="--", label="Flowing, 80 MMscfd, 1,265 psia FWHP")
a.set_xlabel("Pressure (psia)"); a.set_ylabel("True vertical depth (ft)"); a.set_title("(a) Pressure")
a.set_xlim(1000, 5600); a.set_xticks([1000, 2000, 3000, 4000, 5000])
a = ax[1]
a.plot(K2F(r["si"]["T"]), z, color=INK, lw=1.8, label="Shut-in (geotherm)")
a.plot(K2F(r["fl"]["T"]), z, color=ORANGE, lw=1.8, ls="--", label="Flowing")
a.set_xlabel("Temperature (°F)"); a.set_title("(b) Temperature")

a = ax[2]
a.axhspan(0, ZS, color=BLUE, alpha=0.10, lw=0)
a.plot(r["pH2S_si"] / 1e3, z, color=INK, lw=1.8, label="Partial pressure, shut-in")
a.plot(r["fH2S_si"] / 1e3, z, color=INK2, lw=1.4, ls=":", label="Fugacity, shut-in")
for v, lab, col in ((10, "10", INK2), (20, "20", INK2), (30, "30 (17Cr target)", BLUE)):
    a.axvline(v, color=col, lw=1.0, ls="--")
a.text(10.5, 2600, "13Cr, 22Cr", rotation=90, fontsize=6.8, color=INK2, va="bottom")
a.text(20.5, 2600, "25Cr", rotation=90, fontsize=6.8, color=INK2, va="bottom")
a.text(30.5, 2600, "17Cr target", rotation=90, fontsize=6.8, color=BLUE, va="bottom")
a.axhline(ZS, color=BLUE, lw=0.8)
a.text(1, ZS - 150, f"z* = {ZS:,} ft", fontsize=7.2, color=BLUE, va="bottom")
a.set_xlim(0, 40); a.set_xlabel("H₂S, Case A (kPa)"); a.set_title("(c) H₂S loading")
ax[0].set_ylim(ZB, 0); ax[0].set_yticks(YT); ax[0].set_yticklabels([f"{v:,}" for v in YT])
h1, l1 = ax[0].get_legend_handles_labels(); h3, l3 = ax[2].get_legend_handles_labels()
fig.legend(h1 + h3[1:], ["Shut-in", "Flowing, 80 MMscfd", "H₂S fugacity, shut-in (panel c)"],
           loc="lower center", ncol=3, fontsize=7.6, bbox_to_anchor=(0.55, 0.02))
fig.savefig("figs/fig3_profiles.png", dpi=300, bbox_inches="tight", pad_inches=0.04)

# ---------- Figure 4: pH and corrosion ----------
fig, ax = plt.subplots(1, 2, figsize=(6.4, 3.8), sharey=True)
fig.subplots_adjust(left=0.12, right=0.985, top=0.9, bottom=0.27, wspace=0.12)
a = ax[0]
a.plot(r["pH_si"], z, color=INK, lw=1.8, label="Shut-in")
a.plot(r["pH_fl"], z, color=ORANGE, lw=1.8, ls="--", label="Flowing")
ON = res["F1"]["summary"]["cond_onset_flowing_ft"]; a.axhline(ON, color=GRID2 if "GRID2" in globals() else "#888888", lw=0.8, ls=":"); a.text(3.59, ON - 120, f"flowing condensation onset, {ON:,.0f} ft", fontsize=6.6, color="#555555", ha="right", va="bottom")
a.axvline(3.2, color=BLUE, lw=1.0, ls="--"); a.text(3.205, 9450, "17Cr SSC test\npH 3.2", fontsize=6.8, color=BLUE, va="bottom")
a.axvline(3.5, color=INK2, lw=1.0, ls=":"); a.text(3.505, 9450, "NORSOK\nlower bound", fontsize=6.8, color=INK2, va="bottom")
a.set_xlim(3.0, 3.6); a.set_xlabel("In-situ pH of condensed water"); a.set_ylabel("True vertical depth (ft)"); a.set_title("(a) Water phase")
a.legend(loc="upper right", fontsize=7.4)
a = ax[1]
a.plot(r["CR_dwm95"], z, color=INK, lw=1.6, label="Carbon steel, dWM-1995")
a.plot(r["CR_dwm91"], z, color=INK2, lw=1.4, ls="-.", label="Carbon steel, dWM-1991")
a.plot(r["CR_cra"]["17Cr-110"], z, color=BLUE, lw=1.8, label="17Cr (calibrated)")
a.plot(r["CR_cra"]["22Cr-125"], z, color=INK, lw=1.2, ls=(0, (1, 1)), label="22Cr (×0.375)")
a.plot(r["CR_cra"]["25Cr-125"], z, color=GREEN, lw=1.8, ls="--", label="25Cr (×0.32)")
a.axvline(0.1, color=INK, lw=1.0, ls=":"); a.text(0.105, 300, "0.1 mm/y", fontsize=7.2, color=INK, va="top")
a.set_xscale("log"); a.set_xlim(0.004, 40); a.set_xticks([0.01, 0.1, 1, 10]); a.set_xticklabels(["0.01", "0.1", "1", "10"]); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); a.set_xlabel("Corrosion rate (mm/y, log scale)"); a.set_title("(b) CO₂ corrosion severity")
ax[0].set_ylim(ZB, 0); ax[0].set_yticks(YT); ax[0].set_yticklabels([f"{v:,}" for v in YT])
h, l = a.get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=2, fontsize=7.6, bbox_to_anchor=(0.56, 0.0))
fig.savefig("figs/fig4_water_corrosion.png", dpi=300, bbox_inches="tight", pad_inches=0.04)

# ---------- Figure 5: strings and cost ----------
COL = {"Ni 4c (Alloy 028/825, SM2535)": AMBER, "17Cr-110": BLUE, "22Cr-125": GREEN, "25Cr-125": GREEN}
LAB = {"Ni 4c (Alloy 028/825, SM2535)": "Ni 4c", "17Cr-110": "17Cr", "22Cr-125": "22Cr", "25Cr-125": "25Cr"}
def zl(fid): return [(zn["grade"], zn["z_bot_ft"], zn["z_top_ft"]) for zn in res[fid]["zoned"]["zones"]]
def ni(fid, zoned=True):
    if zoned: return sum(v for k, v in res[fid].get("tonnes", {}).items() if k.startswith("Ni"))
    return 0
t_sp = res["F4"]["tonnes"]["Ni 4c (Alloy 028/825, SM2535)"]
cols = [
  ("Screening\nall-22Cr (F6)", [("22Cr-125", 11106, 0)], res["F6"]["cost_sp"], 0),
  ("Screening\nzoned (F6)", zl("F6"), res["F6"]["zoned"]["cost_usd"], 0),
  ("Producer\nall-Ni 4c, ISO", [("Ni 4c (Alloy 028/825, SM2535)", 9625, 0)], res["F1"]["cost_sp"], t_sp),
  ("Producer\nzoned, ISO (F1)", zl("F1"), res["F1"]["zoned"]["cost_usd"], ni("F1")),
  ("Producer\nzoned, FFP (F3)", zl("F3"), res["F3"]["zoned"]["cost_usd"], 0),
]
fig, ax = plt.subplots(figsize=(6.4, 4.0)); fig.subplots_adjust(left=0.12, right=0.98, top=0.86, bottom=0.2)
ax.grid(False)
for i, (lab, zones, cost, t) in enumerate(cols):
    for g, zb, zt in zones:
        ax.bar(i, zb - zt, bottom=zt, width=0.56, color=COL[g], edgecolor="white", linewidth=2)
        ax.text(i, (zb + zt) / 2, LAB[g], ha="center", va="center", fontsize=7.8, color="white" if g == "17Cr-110" else INK, fontweight="bold")
    ax.text(i, -350, f"USD {cost/1e6:.2f}M", ha="center", va="bottom", fontsize=8, color=INK, fontweight="bold")
    ax.text(i, -1150, f"Ni alloy {t:.0f} t" if t else "no Ni alloy", ha="center", va="bottom", fontsize=7, color=INK2)
ax.plot([1.5, 4.4], [ZS, ZS], color=BLUE, lw=0.8, ls="--"); ax.text(4.42, ZS, f"{ZS:,} ft", fontsize=7, color=BLUE, va="center", ha="left")
Z6 = round(res["F6"]["zoned"]["zones"][-1]["z_bot_ft"]) if res["F6"]["zoned"]["zones"][-1]["grade"]=="17Cr-110" else 0
ax.plot([-0.4, 1.4], [Z6, Z6], color=BLUE, lw=0.8, ls="--"); ax.text(0.5, Z6 - 60, f"{Z6:,} ft", fontsize=7, color=BLUE, va="bottom", ha="center")
ax.axvline(1.5, color=GRID, lw=0.8)
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c[0] for c in cols], fontsize=7.6)
ax.set_ylim(11300, -1300); ax.set_yticks(range(0, 11001, 2000)); ax.set_yticklabels([f"{v:,}" for v in range(0, 11001, 2000)]); ax.set_ylabel("True vertical depth (ft)")
ax.spines["bottom"].set_visible(False); ax.tick_params(axis="x", length=0)
fig.savefig("figs/fig5_strings.png", dpi=300, bbox_inches="tight", pad_inches=0.04)

# ---------- Figure 6: zoning map and 17Cr break-even ----------
fig, ax = plt.subplots(1, 2, figsize=(6.4, 3.7)); fig.subplots_adjust(left=0.1, right=0.98, top=0.9, bottom=0.25, wspace=0.28)
a = ax[0]
for basis, col, ls, lab in (("partial", INK, "-", "Partial pressure (ISO basis)"), ("fugacity", INK2, ":", "Fugacity (sensitivity)")):
    rows = [m for m in R["zoning_map"] if m["basis"] == basis]
    a.plot([m["h2s_ppm"] for m in rows], [m["saving_pct"] for m in rows], color=col, ls=ls, lw=1.8, marker="o", ms=3.5, label=lab)
a.set_xscale("log"); a.set_xlim(250, 8000); a.set_ylim(-3, 72)
a.set_xticks([300, 500, 1000, 2000, 5000]); a.set_xticklabels(["300", "500", "1,000", "2,000", "5,000"]); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.axvline(910, color=BLUE, lw=0.9, ls="--"); a.text(880, 4, "Case A\n910 ppm", fontsize=7, color=BLUE, va="bottom", ha="right")
a.axvline(5500, color=AMBER, lw=0.9, ls="--"); a.text(5300, 68, "Case B\n5,500 ppm", fontsize=7, color=INK, va="top", ha="right")
a.axvspan(1330, 8000, color=INK2, alpha=0.08, lw=0); a.text(3600, 36, "no zoning\n(ISO basis)", fontsize=7, color=INK2, ha="center")
a.set_xlabel("H₂S in gas (ppm, log scale)"); a.set_ylabel("Material saving per well (%)"); a.set_title("(a) Zoning window")
h, l = a.get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=2, fontsize=7.6, bbox_to_anchor=(0.3, 0.0))
a = ax[1]
be = R["breakeven"]
a.plot([b["lim17_kPa"] for b in be], [b["saving_pct"] for b in be], color=BLUE, lw=1.8, marker="o", ms=3.5)
a.axvline(30, color=INK2, lw=0.9, ls="--"); a.text(30.6, 4, "Annex B\ntarget 30 kPa", fontsize=7, color=INK2)
for b in be:
    if b["lim17_kPa"] in (20, 25, 30, 35):
        a.annotate(f"{b['saving_pct']:.0f}%", (b["lim17_kPa"], b["saving_pct"]), xytext=(-14, 6), textcoords="offset points", fontsize=7, color=INK)
a.set_xlim(8, 62); a.set_ylim(-3, 72); a.set_xlabel("Qualified H₂S limit of 17Cr-110 (kPa)"); a.set_title("(b) 17Cr break-even, Case A")
fig.savefig("figs/fig6_window.png", dpi=300, bbox_inches="tight", pad_inches=0.04)
print("ok")
