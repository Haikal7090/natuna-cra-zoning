# natuna-cra-zoning

**Depth-zoned corrosion-resistant alloy (CRA) tubing screening for producers in the 71% CO₂ Natuna D-Alpha gas field, Indonesia.**

This repository holds the Python code behind every number, table, and figure in the paper

> Girsang, D., Sulaeman, H., and Raju, M. 2026. *Right Alloy, Right Depth: Depth-Zoned CRA Tubing Design for Cost-Effective, Supply-Chain-Resilient Wells in the 71% CO₂ Natuna D-Alpha Field.* Superbowl 2026 Paper and Poster Competition, SPE Institut Teknologi Bandung Student Chapter.

Instead of buying the alloy that the bottomhole needs for the whole string (a *single-point design*), the code follows the environment up the well and gives each depth interval the least-alloyed grade that passes three tests: CO₂ corrosion, sulfide stress cracking (SSC), and temperature. It then optimizes where to switch grades and checks the resulting string.

> **Scope.** This is a screening-level tool for a student paper. It is **not** a completion design and must not be used to specify tubing. The ISO 15156-3 envelopes are transcribed into the code for screening; check them against your own copy of the standard before relying on them.

---

## Workflow

![Depth-zoned design workflow](docs/workflow.png)

| Step | Calculation | Paper |
|---|---|---|
| 1 | Shut-in pressure–temperature profile (gas column, GERG-2008 through CoolProp) | Eq. 1 |
| 2 | Flowing profile: momentum and energy balance, Ramey heat loss | Eqs. 2–3 |
| 3 | H₂S and CO₂ partial pressure and fugacity per interval | Eq. 4 |
| 4 | Governing water phase: condensed water (Bukacek) and in-situ pH (IAPWS Henry constants, K₁ of CO₂ and H₂S) | Eqs. 5–7 |
| 5 | CO₂ corrosion: de Waard–Milliams 1991 and 1995, NORSOK M-506 with validity flags, CRA rate scaled from 17Cr test data | Eqs. 8–11 |
| 6 | Grade acceptance (≤ 0.1 mm/y, ISO 15156-3 SSC envelope, temperature limit) and optimal zoning by dynamic programming | Eqs. 12–13 |
| 7 | von Mises check for three load cases and API TR 5C3 collapse | Eq. 14 |
| 8 | Alloy-content unit prices, nickel-alloy tonnage, lead time, ±30% price Monte Carlo | Eq. 15 |

## Key results (base case F1: Case A, 910 ppm H₂S, ISO 15156-3)

Producer completed as in Fenter and Hadiatno (1996): open hole in the top 1,000 ft of the reservoir, 7-in. tubing to 9,625 ft TVDss; shut-in pressure and temperature integrated from the volume centroid (12,300 ft, 5,732 psia, 340 °F).

| Quantity | Value |
|---|---|
| Shut-in pressure, tubing shoe → wellhead | 5,249 → 3,118 psia (−41%) |
| H₂S partial pressure, shoe → wellhead | 33 → 20 kPa |
| Depth above which H₂S stays below the 30 kPa 17Cr target | 7,037 ft TVD (upper 73% of the string) |
| In-situ pH of condensed water | 3.15–3.41 |
| Carbon steel, dWM-1995 | 9.7 mm/y at the shoe, 40 mm/y at the wellhead |
| 17Cr (calibrated) | 0.047 mm/y at the shoe, 0.005 mm/y at the wellhead |
| Optimal string | Ni 4c below 7,037 ft, 17Cr-110 above |
| Tubing material cost per well | USD 2.89 M (full Ni 4c) → USD 1.61 M, **−44%** (USD 56.4 M for 44 wells) |
| Price uncertainty ±30% (P10–P90) | 38–50% saving; the optimal string never changes |
| Nickel-alloy order per well | 127 t → 34 t (−73%) |
| Minimum von Mises safety factor; collapse safety factors | 3.52; 1.71 (Ni 4c) and 1.91 (17Cr) |
| Flowing case | 80 MMscfd against 1,265 psia FWHP (Fenter and Hadiatno 1996); condensation above 4,125 ft |
| Supply | 73% of the string on the ~14-month 17Cr route; 93 t less nickel alloy per well on the ~24-month route |
| Zoning window (ISO basis) | closes above about 1,330 ppm H₂S |
| First-pass screening (F6, 6,325 psi, 370 °F, Zulfikar et al. 2026) | H₂S 5.8 → 3.5 psi; upper 31% in 17Cr; 5–8% saving against all-22Cr |

![Strings and cost per well](docs/strings.png)

![Zoning window and 17Cr break-even](docs/zoning_window.png)

## Quick start

Requires Python 3.10 or later. Tested with Python 3.13, NumPy 2.5, SciPy 1.18, Matplotlib 3.11, and CoolProp 8.1.

```bash
git clone https://github.com/Haikal7090/natuna-cra-zoning.git
cd natuna-cra-zoning
python3 -m pip install -r requirements.txt

python3 final_basis.py        # scenarios F1–F7, zoning map, 17Cr break-even, Monte Carlo (about 20 s)
python3 check_headlines.py    # compares 74 numbers quoted in the paper with this run
python3 results_figs.py       # Figures 3–6 in figs/
python3 fig1_concept.py       # Figure 1 (schematic)
python3 fig2_workflow.py      # Figure 2 (workflow)
python3 erosional_rate.py     # per-well rate limits of Section 2 (about 15 s)
```

A successful run of `check_headlines.py` ends with

```
74/74 headline values match the paper.
```

Run `python3 check_headlines.py --rates` to add the 7-in. and 9⅝-in. erosional rate limits at 1,265 psia (76 checks).

**CoolProp is required to reproduce the paper.** Without it the engine falls back to a volume-translated Peng–Robinson model, which gives densities 4–8% higher, and several checks will fail.

## Repository layout

| File | Purpose |
|---|---|
| `natuna_cra_zoning.py` | Calculation engine: equation of state, profiles, water chemistry, corrosion models, grade acceptance, zoning, mechanical checks, prices |
| `final_basis.py` | Final design basis of the paper: inputs, grade table (Table 2), scenarios F1–F7 (Table 3), zoning map, break-even, Monte Carlo |
| `erosional_rate.py` | API RP 14E rate limit per tubing size (Section 2) |
| `check_headlines.py` | Reproducibility check of 74 values quoted in the paper |
| `results_figs.py` | Figures 3–6 |
| `fig1_concept.py`, `fig2_workflow.py` | Figures 1–2 |
| `out/` | Reference outputs of the paper run (`final_results.json`, `zoning_map.csv`, `breakeven_17cr.csv`); `final_runs.pkl` is regenerated by `final_basis.py` |
| `figs/` | Paper figures (transparent PNG) |
| `docs/` | White-background copies of three figures for this README |

## Scenarios (Table 3 of the paper)

| ID | Case and basis | Single-point design | Zoned string (bottom → top) | Zoned cost, USD M (saving) |
|---|---|---|---|---|
| F1 | A, 910 ppm; ISO 15156-3 (base) | Ni 4c, 2.89 | Ni 4c below 7,037 ft; 17Cr above | 1.61 (44.4%) |
| F2 | A; H₂S fugacity basis | 25Cr, 1.71 | 17Cr full string | 1.03 (39.7%) |
| F3 | A; duplex qualified fit-for-purpose to 40 kPa | 22Cr, 1.54 | 22Cr below 7,037 ft; 17Cr above | 1.24 (19.3%) |
| F4 | B, 5,500 ppm; ISO 15156-3 | Ni 4c, 2.89 | Ni 4c full string | 2.89 (0%) |
| F5 | A; tubing to the centroid, 12,300 ft | Ni 4c, 3.69 | Ni 4c below 7,029 ft; 17Cr above | 2.41 (34.7%) |
| F6 | A; first-pass screening at 6,325 psi, 370 °F, 11,106 ft; duplex FFP | 22Cr, 1.78 | 22Cr below 3,453 ft; 17Cr above | 1.67 (6.1%) |
| F7 | A; 9⅝ in. tubing, 200 MMscfd, 18 wells | Ni 4c, 4.68 | Ni 4c below 7,037 ft; 17Cr above | 2.56 (45.4%) |

## Changing the inputs

Every input without a published source is tagged `# ASSUMPTION` in the code and listed in Tables 1 and 2 of the paper.

| Input | Where |
|---|---|
| Centroid pressure and temperature, tubing-shoe depth, wells, rate, tubing, screening point | `CENTROID`, `SHOE_FT`, `WELLS`, `BASE`, `SCREEN` in `final_basis.py` |
| H₂S cases | `H2S_A`, `H2S_B` in `final_basis.py` |
| Grade envelopes, lead times, 17Cr qualification target | `GRADES_ISO` and `grades_variant()` in `final_basis.py` |
| CRA corrosion factors relative to 17Cr | `FAC` in `final_basis.py` |
| 17Cr calibration data | `CAL_17CR` in `natuna_cra_zoning.py` |
| Gas composition | `composition()` in `natuna_cra_zoning.py` |
| Metal prices, route premiums, nominal alloy compositions | `METAL_USD_KG`, `CONV_USD_KG`, `ALLOY_COMP` in `natuna_cra_zoning.py` |
| Tubing sizes | `TUBING` in `natuna_cra_zoning.py` |
| Crossover cost, maximum number of zones | arguments `xo` and `max_zones` of `run()` in `final_basis.py` |
| Heat transfer, roughness, drawdown, packer fluid, design factor | defaults of `flowing_profile()`, `run_case()`, `vme_check()` in `natuna_cra_zoning.py` |

After a change, rerun `final_basis.py`. `check_headlines.py` will then report which numbers in the paper no longer hold.

## Output: `out/final_results.json`

| Key | Content |
|---|---|
| `results` | One entry per scenario F1–F7: `summary` (profiles at tubing shoe and wellhead, pH, corrosion rates), `single_point`, `cost_sp`, `zoned`, `saving_pct`, `saving_usd_well`, `tonnes`, `lead_mo`, `vme`, `collapse`, full-22Cr and full-25Cr costs |
| `f3_17cr_price_range` | F3 and F6 saving against all-22Cr for a 17Cr discount of 30–40% |
| `zoning_map` | Saving against H₂S content (300–7,000 ppm), partial-pressure and fugacity bases |
| `breakeven` | Saving in Case A against the qualified H₂S limit of 17Cr-110 (10–60 kPa) |
| `mc` | Monte Carlo P10, P50, P90 of the saving and the distinct optimal strings |
| `prices`, `P22`, `metal`, `conv` | Unit prices per grade and the price inputs |

## Methods and sources

- Equation of state: GERG-2008 (Kunz and Wagner 2012) through CoolProp (Bell et al. 2014); Peng–Robinson (1976) with Péneloux et al. (1982) volume translation as cross-check.
- Heat loss: Ramey (1962). Friction: Colebrook (1939).
- Water content: Bukacek (1955). Henry constants: IAPWS G7-04 (2004). Dissociation constants: Plummer and Busenberg (1982) for CO₂, Kharaka et al. (1988) for H₂S.
- CO₂ corrosion: de Waard, Lotz, and Milliams (1991); de Waard, Lotz, and Dugstad (1995); NORSOK M-506 (2005), outside its validity range here and reported with flags only.
- CRA calibration: 17Cr autoclave rates at 230 °C (He et al. 2026); grade factors from the relative rates predicted by Zulfikar et al. (2026, Table 4).
- SSC envelopes: ISO 15156-3:2020 Annex A; 17Cr-110 target 30 kPa in condensed water (Sunaba et al. 2021); fugacity as sensitivity per ISO 15156-2:2020 Annex C.
- Collapse: API TR 5C3 / ISO/TR 10400:2018. Erosional velocity: API RP 14E (1991).
- Field data: Fenter and Hadiatno (1996, SPE-37026-MS); Zulfikar et al. (2026, SPE-230984-MS); Murbini (1999); Bell and Davis (1987); Nirwana et al. (2026). Full references are in the paper.

## Limitations

- Screening level: one representative producer, average gas composition, hydrocarbons modelled as methane.
- CRA corrosion rates rest on one 17Cr data set and on grade ratios from one predictive model; nickel alloys use the Alloy 718 ratio as a proxy.
- 17Cr-110 is not listed in ISO 15156-3 Annex A; its 30 kPa limit is a qualification target, not a qualified value.
- Formation water, elemental sulfur, and acid stimulation are excluded from the base case.
- Unit prices combine published metal prices with assumed manufacturing premiums; they are not mill quotations.

## How to cite

```
Girsang, D., Sulaeman, H., and Raju, M. 2026. Right Alloy, Right Depth: Depth-Zoned CRA Tubing Design for
Cost-Effective, Supply-Chain-Resilient Wells in the 71% CO2 Natuna D-Alpha Field. Superbowl 2026 Paper and
Poster Competition, SPE ITB Student Chapter, Bandung, Indonesia. Code: https://github.com/Haikal7090/natuna-cra-zoning.
```

## License and contact

Released under the MIT License (see `LICENSE`).

Defal Girsang, Haikal Sulaeman, and Muhammad Raju, Petroleum Engineering, Institut Teknologi Bandung. Contact: girsangdefal@gmail.com.
