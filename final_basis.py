"""Final design basis of the paper: scenarios F1-F7 (Table 3), zoning map vs H2S and 17Cr break-even (Figure 6),
400-sample price Monte Carlo, and the F3/F6 saving across a 30-40% 17Cr discount.
Writes out/final_results.json, out/final_runs.pkl, out/zoning_map.csv and out/breakeven_17cr.csv.
"""
import copy, json, math, csv, random
import numpy as np
from natuna_cra_zoning import *

OUT = "out"; os.makedirs(OUT, exist_ok=True)

# ---- D4 (v4): reservoir reference = volume centroid, 12,300 ft, 5,717 psig (5,732 psia), 340 F (Fenter & Hadiatno 1996,
# SPE 37026). Producers: open-hole completion in the top 1,000 ft of the reservoir with 7-in. tubing (same source);
# crest 8,625 ft subsea, so the tubing is taken to 9,625 ft TVDss (conservative for crestal wells).
# Shut-in pressure and static temperature at the tubing shoe are integrated from the centroid.
CENTROID = dict(P_psia=5732.0, T_F=340.0, z_ft=12300.0)
SHOE_FT = 9625.0
WELLS = 44            # ASSUMPTION: ~3.5 Bscf/d / 80 MMscfd; matches the 44 well slots of Fenter's initial plan
FWHP_PSIA = 1265.0    # initial flowing wellhead pressure set by the processing facilities (Fenter and Hadiatno 1996)
BASE = dict(centroid=True, z_ft=SHOE_FT, q_mmscfd=80, tubing="7in 29ppf", wells=WELLS, fwhp_psia=FWHP_PSIA)
_dd_cache = {}
def drawdown_for_fwhp(h2s, P, T, z_ft, q, tubing, fwhp, n=60):
    """Drawdown (psi) that gives the target flowing wellhead pressure at rate q (secant on the flowing profile).
    The flowing case bounds the tubing environment; reservoir deliverability is not modelled."""
    key = (h2s, round(P), round(T), round(z_ft), q, tubing, fwhp)
    if key in _dd_cache: return _dd_cache[key]
    def f(dd):
        r = run_case("dd", h2s, P, T, z_ft, q, tubing, drawdown_psi=dd, n=n)
        return r["fl"]["P"][-1] / PSI - fwhp
    a, b = 300.0, 1500.0; fa, fb = f(a), f(b)
    for _ in range(12):
        c = b - fb * (b - a) / (fb - fa)
        c = min(max(c, 0.0), P - 200.0)
        fc = f(c)
        a, fa, b, fb = b, fb, c, fc
        if abs(fc) < 2.0: break
    _dd_cache[key] = b
    return b
# First-pass screening point = single-point design condition of the CCS injector study (Zulfikar et al. 2026,
# SPE-230984, Table 2): SIBHP 6,325 psi, BHT 370 F, 910 ppm H2S; injector TD 11,106 ft TVD (Table 1).
SCREEN = dict(centroid=False, P_sibhp_psia=6325.0, T_res_F=370.0, z_ft=11106.0)
_shoe_cache = {}
def state_from_centroid(h2s, z_ft):
    key = (h2s, round(z_ft))
    if key not in _shoe_cache:
        r = run_case("centroid", h2s, CENTROID["P_psia"], CENTROID["T_F"], CENTROID["z_ft"], 80, "7in 29ppf", n=200)
        zz = r["si"]["z"] / FT
        P = float(np.interp(z_ft, zz[::-1], (r["si"]["P"] / PSI)[::-1]))
        T = float(np.interp(z_ft, zz[::-1], K2F(r["si"]["T"])[::-1]))
        _shoe_cache[key] = (P, T)
    return _shoe_cache[key]
# ---- Two H2S cases (Section 2): Case A 910 ppm (Zulfikar et al. 2026, Table 2), Case B 0.55% (Murbini 1999) ----
H2S_A, H2S_B = 910, 5500
# ---- Grade table (Table 2): ISO 15156-3 Annex A envelopes, alloy-content prices (Eq. 15), lead times.
#      Lead times: CRA tubulars about 24 months (Fitzgerald et al. 2008); 17Cr 40% shorter than 22Cr (Johari et al. 2018).
#      13Cr and S13Cr: ISO 15156-3 A.18/A.19 allow 10 kPa only at pH >= 3.5; the condensed water (pH 3.1-3.4) is below
#      that bound at every depth, so their envelope is set to 0 kPa (excluded).
#      ASSUMPTION: lead times of 13Cr (6) and S13Cr (8 months); 17Cr envelope = 30 kPa Annex B target
#      (qualified at pH 3.2 in condensed water by Sunaba et al. 2021); 13Cr/S13Cr/17Cr temperature limits from
#      manufacturer data. ----
P22 = unit_price("22Cr-125")
def mkgrade(name, env, lead, fac, basis, cra_fac):
    return dict(name=name, env=env, Tmax_C=max(e[0] for e in env), pH2S_kPa=max(e[1] for e in env),
                cost=unit_price(name) / P22, lead_mo=lead, fac_key=fac, cra_fac=cra_fac, basis=basis)
NI_4C = [(232, 200), (204, 1000), (132, 1e9)]
NI_4D = [(232, 200), (218, 2000), (204, 1000), (132, 1e9)]
GRADES_ISO = [
    mkgrade("13Cr-80",   [(150, 0)], 6,  "13Cr", "ISO 15156-3 A.18", "13Cr"),
    mkgrade("S13Cr-110", [(180, 0)], 8,  "13Cr", "ISO 15156-3 A.19", "13Cr"),
    mkgrade("17Cr-110",  [(200, 30)], 14,  "17Cr", "CONDITIONAL: Annex B target 30 kPa", "17Cr"),
    mkgrade("22Cr-125",  [(232, 10)], 24, "22Cr", "ISO 15156-3 A.24 PREN 30-40", "22Cr"),
    mkgrade("25Cr-125",  [(232, 20)], 24, "25Cr", "ISO 15156-3 A.24 PREN 40-45", "25Cr"),
    mkgrade("Ni 4c (Alloy 028/825, SM2535)", NI_4C, 24, "Ni", "ISO 15156-3 A.14 type 4c", "Ni"),
    mkgrade("Ni 4d (G3/2550, SM2550)",       NI_4D, 24, "Ni", "ISO 15156-3 A.14 type 4d", "Ni"),
    mkgrade("Ni 4e (C-276)",                 NI_4D, 24, "Ni", "ISO 15156-3 A.14 type 4e", "Ni"),
]
# v4: grade factors = corrosion rates relative to 17Cr predicted by Zulfikar et al. (2026, Table 4) at 6,325 psi / 370 F:
# 13Cr 0.322, 17Cr 0.136, 22Cr 0.051, 25Cr 0.043, Alloy 718 0.014 mm/y. Nickel alloys use the Alloy 718 ratio (ASSUMPTION: proxy).
FAC = {"13Cr": 0.322/0.136, "17Cr": 1.0, "22Cr": 0.051/0.136, "25Cr": 0.043/0.136, "Ni": 0.014/0.136,
       "22Cr_ffp": 0.051/0.136, "25Cr_ffp": 0.043/0.136}
FFP_KPA = 40.0   # duplex fit-for-purpose limit = 5.8 psi, the H2S partial pressure at which Zulfikar et al. (2026) select 25Cr
# v3: duplex FFP scenario (F3) keeps the sourced corrosion factors (22Cr = 17Cr, Ishiguro et al. 2013); the earlier
# 0.32 factor only reproduced the preliminary abstract and had no independent source.

def grades_variant(ffp_duplex=False, lim17=30, no17=False):
    g = copy.deepcopy(GRADES_ISO)
    for gi in g:
        if gi["name"] == "17Cr-110":
            gi["env"] = [(200, lim17)]; gi["pH2S_kPa"] = lim17
        if ffp_duplex and gi["name"] in ("22Cr-125", "25Cr-125"):
            gi["env"] = [(232, FFP_KPA)]; gi["pH2S_kPa"] = FFP_KPA
            gi["fac_key"] = "22Cr_ffp" if gi["name"].startswith("22") else "25Cr_ffp"
            gi["basis"] = f"FFP duplex qualified to {FFP_KPA:.0f} kPa (scenario) - needs Annex B"
    if no17:
        g = [gi for gi in g if gi["name"] != "17Cr-110"]
    return g

def run(label, h2s, over=None, basis="partial", ffp=False, lim17=30, no17=False, max_zones=2, xo=75e3, n=120):
    p = dict(BASE); p.update(over or {})
    if p.get("centroid"):
        p["P_sibhp_psia"], p["T_res_F"] = state_from_centroid(h2s, p["z_ft"])
    dd = drawdown_for_fwhp(h2s, p["P_sibhp_psia"], p["T_res_F"], p["z_ft"], p["q_mmscfd"], p["tubing"], p["fwhp_psia"])
    p["drawdown_psi"] = dd
    r = run_case(label, h2s, p["P_sibhp_psia"], p["T_res_F"], p["z_ft"], p["q_mmscfd"], p["tubing"], n=n,
                 drawdown_psi=dd, grades=grades_variant(ffp, lim17, no17), fac=FAC)
    z = optimal_zoning(r, basis, max_zones=max_zones, xo_cost_usd=xo, price22_usd_kg=P22)
    # v4: the single-point comparator is the cheapest ISO-listed (or, in FFP scenarios, FFP-qualified) grade accepted at
    # every depth; conditional 17Cr enters only the depth-zoned string.
    sp = single_point_grade(dict(r, grades=[g for g in r["grades"] if g["name"] != "17Cr-110"]), basis)
    summ = summarize(r)
    # flowing condensation onset: shallowest point at which the flowing gas becomes water-saturated
    # (saturated water content at flowing P,T below the reservoir water content); None = no condensation
    Wfl = np.array([bukacek_lb_mmscf(T, P) for T, P in zip(r["fl"]["T"], r["fl"]["P"])])
    wet = Wfl < summ["W_res_lb_mmscf"]
    summ["cond_onset_flowing_ft"] = float(r["z"][np.argmax(wet)] / FT) if wet.any() else None
    o = dict(label=label, h2s=h2s, basis=basis, ffp=ffp, lim17=lim17, params=p, summary=summ,
             single_point=sp, cost_sp=full_string_cost(r, sp, P22) if sp else None, zoned=z)
    for gname in ("22Cr-125", "25Cr-125"):
        o[f"full_{gname}_ok"] = full_string_passes(r, gname, basis)
        o[f"cost_full_{gname}"] = full_string_cost(r, gname, P22)
    if z and o["cost_sp"]:
        o["saving_pct"] = 100 * (1 - z["cost_usd"] / o["cost_sp"])
        o["saving_usd_well"] = o["cost_sp"] - z["cost_usd"]
        gl = {g["name"]: g for g in r["grades"]}
        o["lead_mo"] = max(gl[zn["grade"]]["lead_mo"] for zn in z["zones"])
        tb = TUBING[p["tubing"]]; kgpm = tb["ppf"] * KG_PER_M_PER_PPF
        o["tonnes"] = {zn["grade"]: zn["length_ft"] * FT * kgpm / 1000 for zn in z["zones"]}
        o["vme"] = vme_check(r, z["zones"])
        # API collapse vs max collapse load (tubing leak at bottom)
        si = r["si"]; tbv = TUBING[p["tubing"]]; t_in = (tbv["OD"] - tbv["ID"]) / 2
        grad_pf = 9.0 * 119.826 * G
        coll = []
        for zn in z["zones"]:
            g = gl[zn["grade"]]; Y = ksi_of(g["name"]) * 1000
            i = int(np.argmin(np.abs(r["z"] - zn["z_bot_ft"] * FT)))
            load = (grad_pf * r["z"][i] + si["P"][-1] - r["fl"]["P"][i]) / PSI
            rating, regime = api_collapse_psi(tbv["OD"], t_in, Y * yield_derate(g, K2C(r["fl"]["T"][i])))
            coll.append(dict(grade=g["name"], depth_ft=round(zn["z_bot_ft"]), load_psi=round(load), rating_psi=round(rating),
                             regime=regime, SF=rating / load))
        o["collapse"] = coll
    return r, o

def zone_str(z):
    return " / ".join(f"{zn['grade'].split(' (')[0]} {round(zn['z_bot_ft']):,}-{round(zn['z_top_ft']):,} ft" for zn in z["zones"]) if z else "-"

if __name__ == "__main__":
    print("unit prices USD/kg:", {g["name"]: round(unit_price(g["name"]), 2) for g in GRADES_ISO}, "P22", round(P22, 2))
    F = [
      ("F1", "Case A 910 ppm, ISO + conditional 17Cr (BASE)", H2S_A, {}, "partial", False),
      ("F2", "Case A, fugacity basis",                          H2S_A, {}, "fugacity", False),
      ("F3", "Case A, duplex fit-for-purpose to 40 kPa",        H2S_A, {}, "partial", True),
      ("F4", "Case B 5,500 ppm, ISO",                           H2S_B, {}, "partial", False),
      ("F5", "Case A, deeper target: tubing to centroid 12,300 ft", H2S_A, dict(z_ft=12300.0), "partial", False),
      ("F6", "First-pass screening: injector condition of Zulfikar et al. (2026), duplex FFP", H2S_A, SCREEN, "partial", True),
      ("F7", "Case A, 9-5/8in 47ppf at 200 MMscfd (18 wells)",  H2S_A, dict(q_mmscfd=200, tubing="9-5/8in 47ppf", wells=18), "partial", False),
    ]
    res, runs = [], {}
    for fid, lab, h2s, over, basis, ffp in F:
        r, o = run(lab, h2s, over, basis, ffp); o["id"] = fid; res.append(o); runs[fid] = r
        s = o["summary"]
        print(f"\n{fid} {lab}\n  WHSIP {s['WHSIP_psia']:.0f} FWHP {s['FWHP_psia']:.0f} FWHT {s['FWHT_F']:.0f}F v {s['v_top_ms']:.1f} "
              f"pH2S BH/WH {s['pH2S_BH_psi']:.2f}/{s['pH2S_WH_psi']:.2f} psi fH2S {s['fH2S_BH_psi']:.2f}/{s['fH2S_WH_psi']:.2f} "
              f"pH {s['pH_cond_WH_shutin']:.2f}-{s['pH_cond_BH_shutin']:.2f} CR17 {s['CR_17Cr_BH']:.3f}/{s['CR_17Cr_WH']:.3f}")
        print(f"  single-point {o['single_point']} USD {o['cost_sp']/1e6:.2f}M | zoned {zone_str(o['zoned'])} USD {o['zoned']['cost_usd']/1e6:.2f}M "
              f"| saving {o.get('saving_pct',0):.1f}% (USD {o.get('saving_usd_well',0)/1e6:.2f}M/well) | lead {o.get('lead_mo')} mo")
        print(f"  full22 ok={o['full_22Cr-125_ok']} {o['cost_full_22Cr-125']/1e6:.2f}M; full25 ok={o['full_25Cr-125_ok']} {o['cost_full_25Cr-125']/1e6:.2f}M")
        if "vme" in o:
            print(f"  VME minSF {min(v['SF'] for v in o['vme']):.2f}; collapse", [(c['grade'][:8], c['load_psi'], c['rating_psi'], round(c['SF'],2)) for c in o['collapse']])
    # ---- v3: F3 (duplex FFP) saving vs all-22Cr across the 17Cr discount quoted in the abstract (30-40%) ----
    f3_range = []
    for fid in ("F3", "F6"):
        o3 = [o for o in res if o["id"] == fid][0]
        kgpm3 = TUBING[o3["params"]["tubing"]]["ppf"] * KG_PER_M_PER_PPF; nw = o3["params"]["wells"]
        Ld = sum(zn["length_ft"] for zn in o3["zoned"]["zones"] if zn["grade"] in ("22Cr-125", "25Cr-125"))
        gd = [zn["grade"] for zn in o3["zoned"]["zones"] if zn["grade"] in ("22Cr-125", "25Cr-125")]
        L17 = sum(zn["length_ft"] for zn in o3["zoned"]["zones"] if zn["grade"] == "17Cr-110")
        nxo = len(o3["zoned"]["zones"]) - 1
        for idx in (0.60, 0.67, 0.70):
            c = (Ld * FT * kgpm3 * unit_price(gd[0]) if gd else 0) + L17 * FT * kgpm3 * P22 * idx + 75e3 * nxo
            f3_range.append(dict(id=fid, idx17=idx, cost_usd=c, vs22_pct=100 * (1 - c / o3["cost_full_22Cr-125"]),
                                 vs22_usd_field=nw * (o3["cost_full_22Cr-125"] - c), wells=nw,
                                 vs25_pct=100 * (1 - c / o3["cost_full_25Cr-125"])))
            print(fid, "17Cr index", idx, f"vs 22Cr {f3_range[-1]['vs22_pct']:.1f}% (USD {f3_range[-1]['vs22_usd_field']/1e6:.2f}M / {nw} wells), vs 25Cr {f3_range[-1]['vs25_pct']:.1f}%")
    # ---- zoning map vs H2S ----
    ppm_grid = [300, 400, 500, 600, 700, 800, 910, 1000, 1200, 1500, 2000, 3000, 4000, 5000, 5500, 6000, 7000]
    zm = []
    for basis in ("partial", "fugacity"):
        for ppm in ppm_grid:
            _, o = run(f"map {ppm}", ppm, {}, basis, False, n=90)
            zm.append(dict(basis=basis, h2s_ppm=ppm, single_point=o["single_point"], zones=zone_str(o["zoned"]),
                           saving_pct=round(o.get("saving_pct", 0), 1), saving_usd_well=round(o.get("saving_usd_well", 0)),
                           zones_raw=o["zoned"]["zones"] if o["zoned"] else []))
            print("map", basis, ppm, zm[-1]["zones"], zm[-1]["saving_pct"])
    # ---- 17Cr break-even (Case A) ----
    be = []
    for lim in (10, 15, 20, 22, 25, 27.5, 30, 35, 40, 50, 60):
        _, o = run(f"be {lim}", H2S_A, {}, "partial", False, lim17=lim, n=90)
        L17 = sum(zn["length_ft"] for zn in o["zoned"]["zones"] if zn["grade"] == "17Cr-110")
        be.append(dict(lim17_kPa=lim, len17_ft=round(L17), saving_pct=round(o.get("saving_pct", 0), 1), zones=zone_str(o["zoned"])))
        print("be", be[-1])
    # ---- Monte Carlo on F1 saving: metal prices and conversion premia +-30 % ----
    # ASSUMPTION: metal prices and route premiums varied uniformly by +/-30%, 400 samples, fixed seed
    random.seed(7); mc = []
    r1 = runs["F1"]
    for k in range(400):
        metal = {e: v * random.uniform(0.7, 1.3) for e, v in METAL_USD_KG.items()}
        conv = {e: v * random.uniform(0.7, 1.3) for e, v in CONV_USD_KG.items()}
        p22 = unit_price("22Cr-125", metal, conv)
        rr = dict(r1); rr["grades"] = copy.deepcopy(r1["grades"])
        for g in rr["grades"]:
            g["cost"] = unit_price(g["name"], metal, conv) / p22
        z = optimal_zoning(rr, "partial", 2, 75e3, p22); sp = single_point_grade(dict(rr, grades=[g for g in rr["grades"] if g["name"] != "17Cr-110"]), "partial")
        c_sp = full_string_cost(rr, sp, p22)
        mc.append(dict(saving_pct=100 * (1 - z["cost_usd"] / c_sp), saving_usd=c_sp - z["cost_usd"], zones=zone_str(z)))
    sv = np.array([m["saving_pct"] for m in mc]); su = np.array([m["saving_usd"] for m in mc])
    mcs = dict(p10=float(np.percentile(sv, 10)), p50=float(np.percentile(sv, 50)), p90=float(np.percentile(sv, 90)),
               usd_p10=float(np.percentile(su, 10)), usd_p50=float(np.percentile(su, 50)), usd_p90=float(np.percentile(su, 90)),
               distinct_strings=sorted({m["zones"] for m in mc}))
    print("MC", mcs)
    def clean(o):
        if isinstance(o, dict): return {k: clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)): return [clean(v) for v in o]
        if isinstance(o, np.floating): return float(o)
        if isinstance(o, np.integer): return int(o)
        if isinstance(o, np.bool_): return bool(o)
        if isinstance(o, np.ndarray): return o.tolist()
        return o
    json.dump(clean(dict(results=res, f3_17cr_price_range=f3_range, zoning_map=zm, breakeven=be, mc=mcs, P22=P22,
                         prices={g["name"]: unit_price(g["name"]) for g in GRADES_ISO},
                         metal=METAL_USD_KG, conv=CONV_USD_KG)), open(f"{OUT}/final_results.json", "w"), indent=1)
    import pickle
    pickle.dump({k: {kk: vv for kk, vv in v.items() if kk != "grades"} for k, v in runs.items()}, open(f"{OUT}/final_runs.pkl", "wb"))
    with open(f"{OUT}/zoning_map.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["basis", "H2S_ppm", "single_point", "zoned_string", "saving_pct", "saving_usd_per_well"])
        for m in zm: w.writerow([m["basis"], m["h2s_ppm"], m["single_point"], m["zones"], m["saving_pct"], m["saving_usd_well"]])
    with open(f"{OUT}/breakeven_17cr.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["17Cr_limit_kPa", "17Cr_length_ft", "saving_pct", "zoned_string"])
        for b in be: w.writerow([b["lim17_kPa"], b["len17_ft"], b["saving_pct"], b["zones"]])
    print("done")
