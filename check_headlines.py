"""Re-check every headline number quoted in the full paper against out/final_results.json (run final_basis.py first)."""
import json, math
from natuna_cra_zoning import K2F
R = json.load(open("out/final_results.json"))
res = {o["id"]: o for o in R["results"]}
s1 = res["F1"]["summary"]
f3r = {(x["id"], round(x["idx17"], 2)): x for x in R["f3_17cr_price_range"]}
zm = {(m["basis"], m["h2s_ppm"]): m["saving_pct"] for m in R["zoning_map"]}
be = {b["lim17_kPa"]: b["saving_pct"] for b in R["breakeven"]}
vme_min = min(v["SF"] for v in res["F1"]["vme"])
coll = {c["grade"][:4]: c for c in res["F1"]["collapse"]}
s6 = res["F6"]["summary"]
ni = lambda fid: sum(v for k, v in res[fid].get("tonnes", {}).items() if k.startswith("Ni"))
W = res["F1"]["params"]["wells"]

checks = [  # (description, computed, value printed in the paper, decimals)
 ("Screening pH2S sandface, psi (abstract)", s6["pH2S_BH_psi"], 5.8, 1),
 ("Screening pH2S wellhead, psi (abstract)", s6["pH2S_WH_psi"], 3.5, 1),
 ("Screening zoning depth, ft", res["F6"]["zoned"]["zones"][0]["z_top_ft"], 3453, 0),
 ("Screening 17Cr fraction, % (abstract: upper third)", 100 * res["F6"]["zoned"]["zones"][0]["z_top_ft"] / 11106, 31, 0),
 ("Screening 22Cr rate, mm/y (abstract)", s6["CR_22Cr_BH"], 0.06, 2),
 ("Screening 22Cr rate, mm/y (Sec. 4.3)", s6["CR_22Cr_BH"], 0.062, 3),
 ("Screening 17Cr rate, mm/y", s6["CR_17Cr_BH"], 0.166, 3),
 ("F6 vs all-22Cr, 17Cr 30% cheaper, %", f3r[("F6", 0.7)]["vs22_pct"], 5, 0),
 ("F6 vs all-22Cr, 17Cr 40% cheaper, %", f3r[("F6", 0.6)]["vs22_pct"], 8, 0),
 ("F6 44 wells, 17Cr 30% cheaper, USD M (abstract)", f3r[("F6", 0.7)]["vs22_usd_field"] / 1e6, 4.0, 1),
 ("F6 44 wells, 17Cr 40% cheaper, USD M (abstract)", f3r[("F6", 0.6)]["vs22_usd_field"] / 1e6, 6.4, 1),
 ("F6 saving, %", res["F6"]["saving_pct"], 6.1, 1),
 ("Shoe shut-in pressure, psia", s1["SIBHP_psia"], 5249, 0),
 ("Shoe temperature, F", s1["BHT_F"], 280, 0),
 ("WHSIP, psia", s1["WHSIP_psia"], 3118, 0),
 ("Pressure drop shoe->wellhead, %", 100 * (1 - s1["WHSIP_psia"] / s1["SIBHP_psia"]), 41, 0),
 ("FWHT, F", s1["FWHT_F"], 190, 0),
 ("Wellhead velocity, m/s", s1["v_top_ms"], 16.3, 1),
 ("pH2S shoe, kPa", s1["pH2S_BH_psi"] * 6.894757, 33, 0),
 ("pH2S wellhead, kPa", s1["pH2S_WH_psi"] * 6.894757, 20, 0),
 ("pH2S shoe, psi", s1["pH2S_BH_psi"], 4.8, 1),
 ("pH2S wellhead, psi", s1["pH2S_WH_psi"], 2.8, 1),
 ("fH2S coefficient shoe", s1["phiH2S_BH"], 0.57, 2),
 ("fH2S coefficient wellhead", s1["phiH2S_WH"], 0.25, 2),
 ("Zoning depth F1, ft", res["F1"]["zoned"]["zones"][0]["z_top_ft"], 7037, 0),
 ("17Cr fraction F1, %", 100 * res["F1"]["zoned"]["zones"][0]["z_top_ft"] / 9625, 73, 0),
 ("pH shut-in wellhead", s1["pH_cond_WH_shutin"], 3.15, 2),
 ("pH shoe", s1["pH_cond_BH_shutin"], 3.32, 2),
 ("Water content, lb/MMscf", s1["W_res_lb_mmscf"], 781, 0),
 ("Condensed water, bbl/d", s1["cond_water_bpd"], 78, 0),
 ("CS dWM-1995 shoe, mm/y", s1["CR_CS_dWM95_BH"], 9.7, 1),
 ("CS dWM-1991 shoe, mm/y", s1["CR_CS_dWM91_BH"], 8.3, 1),
 ("NORSOK shoe (flagged), mm/y", s1["CR_CS_NORSOK_BH"], 133, 0),
 ("17Cr shoe, mm/y", s1["CR_17Cr_BH"], 0.047, 3),
 ("17Cr wellhead, mm/y", s1["CR_17Cr_WH"], 0.005, 3),
 ("F17 x 1e5", s1["F17"] * 1e5, 3.51, 2),
 ("F1 single-point cost, USD M", res["F1"]["cost_sp"] / 1e6, 2.89, 2),
 ("F1 zoned cost, USD M", res["F1"]["zoned"]["cost_usd"] / 1e6, 1.61, 2),
 ("F1 saving, %", res["F1"]["saving_pct"], 44.4, 1),
 ("F1 saving per well, USD M", res["F1"]["saving_usd_well"] / 1e6, 1.28, 2),
 ("F1 saving 44 wells, USD M", W * res["F1"]["saving_usd_well"] / 1e6, 56.4, 1),
 ("Ni tonnage single-point, t/well", ni("F4"), 127, 0),
 ("Ni tonnage zoned, t/well", ni("F1"), 34, 0),
 ("Ni order reduction, %", 100 * (1 - ni("F1") / ni("F4")), 73, 0),
 ("MC P10 saving, %", R["mc"]["p10"], 38, 0),
 ("MC P90 saving, %", R["mc"]["p90"], 50, 0),
 ("F2 saving, %", res["F2"]["saving_pct"], 39.7, 1),
 ("F3 saving vs all-22Cr, %", res["F3"]["saving_pct"], 19.3, 1),
 ("F3 vs all-22Cr, 17Cr 30% cheaper, %", f3r[("F3", 0.7)]["vs22_pct"], 17, 0),
 ("F3 vs all-22Cr, 17Cr 40% cheaper, %", f3r[("F3", 0.6)]["vs22_pct"], 24, 0),
 ("F3 44 wells, 17Cr 30% cheaper, USD M", f3r[("F3", 0.7)]["vs22_usd_field"] / 1e6, 11.6, 1),
 ("F3 44 wells, 17Cr 40% cheaper, USD M", f3r[("F3", 0.6)]["vs22_usd_field"] / 1e6, 16.5, 1),
 ("F3 vs all-25Cr, %", f3r[("F3", 0.67)]["vs25_pct"], 27, 0),
 ("F5 saving, %", res["F5"]["saving_pct"], 34.7, 1),
 ("F7 saving, %", res["F7"]["saving_pct"], 45.4, 1),
 ("VME minimum safety factor", vme_min, 3.52, 2),
 ("Collapse SF Ni 4c", coll["Ni 4"]["SF"], 1.71, 2),
 ("Collapse SF 17Cr", coll["17Cr"]["SF"], 1.91, 2),
 ("Break-even 20 kPa, %", be[20], 0, 0),
 ("Break-even 22 kPa, %", be[22], 7, 0),
 ("Break-even 25 kPa, %", be[25], 20, 0),
 ("Break-even 30 kPa, %", be[30], 44, 0),
 ("Break-even 35 kPa, %", be[35], 64, 0),
 ("Zoning map 1,200 ppm, %", zm[("partial", 1200)], 10, 0),
 ("Flowing condensation onset F1, ft", s1["cond_onset_flowing_ft"], 4125, 0),
 ("pH flowing min", min(s1["pH_cond_BH_flow"], s1["pH_cond_WH_flow"]), 3.32, 2),
 ("pH flowing max", max(s1["pH_cond_BH_flow"], s1["pH_cond_WH_flow"]), 3.41, 2),
 ("Ni alloy removed per well, t", ni("F4") - ni("F1"), 93, 0),
 ("Ni alloy removed, 44 wells, t (about 4,100)", W * (ni("F4") - ni("F1")), 4073, 0),
 ("Lead time F1 string, months", res["F1"]["lead_mo"], 24, 0),
 ("Lead time 17Cr (F2 full 17Cr), months", res["F2"]["lead_mo"], 14, 0),
 ("F7 field saving, 18 wells, USD M", res["F7"]["params"]["wells"] * res["F7"]["saving_usd_well"] / 1e6, 38.2, 1),
 ("Fallback (17Cr above onset) saving, %", 100 * (1 - (res["F4"]["cost_sp"] * (9625 - 4125) / 9625 + res["F2"]["zoned"]["cost_usd"] * 4125 / 9625 + 75e3) / res["F4"]["cost_sp"]), 25, 0),
 ("Zoning map 1,500 ppm, %", zm[("partial", 1500)], 0.0, 1),
]
import sys
if "--rates" in sys.argv:   # slow (about 1-2 min): erosional rate limits of Section 2
    from erosional_rate import max_rate_for_tubing
    checks.append(("Max rate 7in 29ppf, MMscfd (Sec. 2)", max_rate_for_tubing("7in 29ppf"), 108, 0))
    checks.append(("Max rate 9-5/8in 47ppf, MMscfd (Sec. 2)", max_rate_for_tubing("9-5/8in 47ppf"), 209, 0))
fails = 0
for d, v, p, n in checks:
    ok = round(v, n) == round(p, n)
    fails += not ok
    print(f"{'PASS' if ok else 'FAIL'}  {d:<52} computed {v:.4g}  paper {p}")
print(f"\n{len(checks) - fails}/{len(checks)} headline values match the paper.")
