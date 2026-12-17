"""
natuna_cra_zoning.py
Depth-zoned CRA tubing screening for Natuna D-Alpha producers
(Superbowl 2026 PPC - team Kidang Pananjung) - calculation engine

Workflow (follows the abstract's method):
 1. Shut-in & flowing P-T profiles   (PR-EOS + Peneloux, cross-checked with CoolProp GERG/HEOS)
 2. Per interval: pCO2, pH2S (partial pressure AND fugacity, ISO 15156-2:2020 Annex C)
 3. Governing water phase: condensed water (Bukacek water content) + in-situ pH (Henry/IAPWS + K1)
 4. CO2 corrosion severity: de Waard-Milliams (1991 / 1995) + NORSOK M-506 (validity flags),
    CRA rate = calibration factor x CS-model rate (factor from published CRA autoclave data)
 5. Least-alloyed grade per interval meeting: CR <= 0.1 mm/y, SSC envelope, temperature limit
 6. Triaxial (von Mises) check, crossover count, cost & lead-time vs full-22Cr / full-25Cr

Everything that is an ASSUMPTION (not from a published source) is tagged  # ASSUMPTION
Units: SI internally (Pa, K, m, kg). Field units only for reporting.
"""
import math, json, csv, os
import numpy as np
from scipy.optimize import brentq

R = 8.314462618
G = 9.80665
PSI = 6894.757
FT = 0.3048
def F2K(f): return (f - 32) / 1.8 + 273.15
def K2F(k): return (k - 273.15) * 1.8 + 32
def K2C(k): return k - 273.15

# ----------------------------------------------------------------------------------
# 1. Components & PR-EOS
# ----------------------------------------------------------------------------------
COMP = ["CO2", "CH4", "N2", "H2S"]
TC = np.array([304.128, 190.564, 126.192, 373.101])          # K   (CoolProp)
PC = np.array([73.773, 45.992, 33.958, 89.989]) * 1e5         # Pa  (CoolProp)
OM = np.array([0.22394, 0.01142, 0.0372, 0.1005])            # acentric (CoolProp)
MW = np.array([44.0095, 16.0425, 28.0134, 34.0809]) / 1000.  # kg/mol
# PR binary interaction parameters (typical literature values; Knapp/DECHEMA-type)
KIJ = np.array([[0.0,    0.0919, -0.0170, 0.0974],
                [0.0919, 0.0,     0.0311, 0.0800],
                [-0.0170, 0.0311, 0.0,    0.1767],
                [0.0974, 0.0800,  0.1767, 0.0]])
mPR = 0.37464 + 1.54226 * OM - 0.26992 * OM**2
a_c = 0.45724 * R**2 * TC**2 / PC
b_i = 0.07780 * R * TC / PC
# Peneloux volume translation (Jhaveri-Youngren style via Rackett Z_RA)
Z_RA = 0.29056 - 0.08775 * OM
c_i = 0.40768 * R * TC / PC * (0.29441 - Z_RA)

def _ai(T):
    sq = np.sqrt(T / TC)
    alpha = (1 + mPR * (1 - sq))**2
    ai = a_c * alpha
    dai = -a_c * mPR * (1 + mPR * (1 - sq)) / np.sqrt(T * TC)
    return ai, dai

def pr_state(x, T, P):
    """Return dict: Z, rho (kg/m3, volume translated), lnphi (per comp), Hres (J/mol), MWmix"""
    x = np.asarray(x, float)
    ai, dai = _ai(T)
    sa = np.sqrt(np.outer(ai, ai))
    aij = sa * (1 - KIJ)
    am = x @ aij @ x
    # d(aij)/dT
    daij = (1 - KIJ) * 0.5 * (np.outer(dai, ai) + np.outer(ai, dai)) / sa
    dam = x @ daij @ x
    bm = x @ b_i
    A = am * P / (R * T)**2
    B = bm * P / (R * T)
    coeffs = [1, -(1 - B), A - 3 * B**2 - 2 * B, -(A * B - B**2 - B**3)]
    roots = np.roots(coeffs)
    roots = np.real(roots[np.abs(np.imag(roots)) < 1e-8])
    roots = roots[roots > B]
    s2 = math.sqrt(2)
    def lnphi_of(Z):
        lg = np.log((Z + (1 + s2) * B) / (Z + (1 - s2) * B))
        return (b_i / bm) * (Z - 1) - np.log(Z - B) - A / (2 * s2 * B) * (2 * (aij @ x) / am - b_i / bm) * lg
    if len(roots) > 1:   # choose min Gibbs root
        g = [x @ lnphi_of(z) for z in roots]
        Z = roots[int(np.argmin(g))]
    else:
        Z = roots[0]
    lnphi = lnphi_of(Z)
    lg = np.log((Z + (1 + s2) * B) / (Z + (1 - s2) * B))
    Hres = R * T * (Z - 1) + (T * dam - am) / (2 * s2 * bm) * lg
    cm = x @ c_i
    Mm = x @ MW
    v = Z * R * T / P - cm                     # translated molar volume
    lnphi_t = lnphi - c_i * P / (R * T)         # consistent fugacity shift
    return dict(Z=Z, rho=Mm / v, lnphi=lnphi_t, Hres=Hres, MW=Mm, v=v)

# ideal-gas Cp (J/mol/K) from CoolProp pure fluids, tabulated once
try:
    import CoolProp.CoolProp as CP
    _CPNAMES = ["CO2", "Methane", "Nitrogen", "HydrogenSulfide"]
    _TG = np.linspace(250, 520, 55)
    _CP0 = np.array([[CP.PropsSI("CP0MOLAR", "T", t, "P", 101325, n) for n in _CPNAMES] for t in _TG])
    HAVE_CP = True
except Exception:
    HAVE_CP = False
    _TG = np.linspace(250, 520, 55)
    # fallback: constant-ish Cp (J/mol/K)
    _CP0 = np.tile(np.array([40.0, 38.0, 29.2, 35.0]), (len(_TG), 1))

def cp0_mix(x, T):
    return float(np.interp(T, _TG, _CP0 @ np.asarray(x)))

def h_ig(x, T, Tref=288.15):
    ts = np.linspace(Tref, T, 40)
    return float(np.trapezoid([cp0_mix(x, t) for t in ts], ts))

def coolprop_rho(x, T, P):
    if not HAVE_CP: return float("nan")
    s = "HEOS::" + "&".join(f"{n}[{xi:.6f}]" for n, xi in zip(_CPNAMES, x))
    try:
        return CP.PropsSI("Dmass", "T", T, "P", P, s)
    except Exception:
        return float("nan")

# ---- PRIMARY property engine: CoolProp HEOS (GERG-2008-type mixture model); PR-EOS = cross-check/fallback
_AS = {}
def state(x, T, P):
    """dict(rho kg/m3, phi[4], h J/mol, src). CoolProp HEOS first, PR fallback."""
    key = tuple(np.round(x, 8))
    if HAVE_CP:
        try:
            if key not in _AS:
                a = CP.AbstractState("HEOS", "CO2&Methane&Nitrogen&HydrogenSulfide")
                a.set_mole_fractions(list(x)); _AS[key] = a
            a = _AS[key]
            a.update(CP.PT_INPUTS, P, T)
            return dict(rho=a.rhomass(), phi=np.array([a.fugacity_coefficient(i) for i in range(4)]),
                        h=a.hmolar(), src="CoolProp")
        except Exception:
            pass
    s = pr_state(x, T, P)
    return dict(rho=s["rho"], phi=np.exp(s["lnphi"]), h=h_ig(x, T) + s["Hres"], src="PR")

# ----------------------------------------------------------------------------------
# 2. Water chemistry: Henry (IAPWS 2004 / Harvey 1996), K1, pH of condensed water
# ----------------------------------------------------------------------------------
def psat_water(T):
    # Wagner-Pruss simplified (IAPWS-IF97 region 4 would be better; this is within 0.1% to 200C)
    Tc, Pc = 647.096, 22.064e6
    tau = 1 - T / Tc
    a = [-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502]
    s = (a[0]*tau + a[1]*tau**1.5 + a[2]*tau**3 + a[3]*tau**3.5 + a[4]*tau**4 + a[5]*tau**7.5)
    return Pc * math.exp(Tc / T * s)

HARVEY = {"CO2": (-8.55445, 4.01195, 9.52345), "H2S": (-4.51499, 5.23538, 4.42126)}  # IAPWS G7-04
VINF = {"CO2": 35e-6, "H2S": 35e-6}   # partial molar volume at infinite dilution, m3/mol (approx.)

def henry_Pa(gas, T):
    A, B, C = HARVEY[gas]
    Tr = T / 647.096; tau = 1 - Tr
    lnk = math.log(psat_water(T)) + A / Tr + B * tau**0.355 / Tr + C * Tr**-0.41 * math.exp(tau)
    return math.exp(lnk)          # Pa, mole-fraction basis

def logK1_CO2(T):   # Plummer & Busenberg (1982), 0-250 C
    return -356.3094 - 0.06091964*T + 21834.37/T + 126.8339*math.log10(T) - 1684915/T**2

def logK1_H2S(T):   # Kharaka et al. (SOLMINEQ.88) form
    return 11.17 - 0.02386*T - 3279.0/T

def ph_condensed(fCO2, fH2S, T, P):
    """pH of pure condensed water in equilibrium with gas of given fugacities (Pa)."""
    ps = psat_water(T)
    out = {}
    for g, f in (("CO2", fCO2), ("H2S", fH2S)):
        poy = math.exp(VINF[g] * (P - ps) / (R * T))
        xg = f / (henry_Pa(g, T) * poy)
        out[g] = xg * 55.508   # mol/kg approx (dilute)
    K1c = 10**logK1_CO2(T); K1s = 10**logK1_H2S(T)
    H = math.sqrt(K1c * out["CO2"] + K1s * out["H2S"])
    return -math.log10(H), out["CO2"], out["H2S"]

def bukacek_lb_mmscf(T, P):
    """Sweet-gas saturated water content, lb/MMscf (T in K, P in Pa). Sour gas holds MORE water."""
    Tf = K2F(T); Ppsia = P / PSI
    pv = psat_water(T) / PSI
    B = 10**(-3083.87 / (459.6 + Tf) + 6.69449)
    return 47484 * pv / Ppsia + B

# ----------------------------------------------------------------------------------
# 3. CO2 corrosion models (carbon steel) + CRA calibration
# ----------------------------------------------------------------------------------
def dwm1991(T, fCO2_bar, scale=True):
    """de Waard, Lotz & Milliams (1991), mm/y. T in K."""
    lv = 5.8 - 1710 / T + 0.67 * math.log10(fCO2_bar)
    v = 10**lv
    if scale:
        fs = 10**(2400 / T - 0.6 * math.log10(fCO2_bar) - 6.7)
        v *= min(1.0, fs)
    return v

def dwm1995(T, fCO2_bar, U, d, scale=True):
    """de Waard, Lotz & Dugstad (1995) resistance model, mm/y."""
    vr = 10**(4.93 - 1119 / T + 0.58 * math.log10(fCO2_bar))
    vm = 2.45 * U**0.8 / d**0.2 * fCO2_bar
    v = 1 / (1 / vr + 1 / vm)
    if scale:
        fs = 10**(2400 / T - 0.6 * math.log10(fCO2_bar) - 6.7)
        v *= min(1.0, fs)
    return v

NORSOK_T = [5, 15, 20, 40, 60, 80, 90, 120, 150]
NORSOK_K = [0.42, 1.59, 4.762, 8.927, 10.695, 9.949, 6.250, 7.770, 5.203]
def _fph(t, pH):
    if t in (5, 15, 20, 40):
        if pH < 4.6: return 2.0676 - 0.2309 * pH
        c = {5: (4.342, -1.051), 15: (4.986, -1.191), 20: (5.1885, -1.2353), 40: (5.1885, -1.2353)}[t]
        return c[0] + c[1] * pH + 0.0708 * pH**2
    if t == 60:
        return 1.836 - 0.1818 * pH if pH < 4.6 else 15.444 - 6.1291*pH + 0.8204*pH**2 - 0.0371*pH**3
    if t == 80:
        return 2.6727 - 0.3636 * pH if pH < 4.6 else 331.68 * math.exp(-1.2618 * pH)
    if t == 90:
        if pH < 4.57: return 3.1355 - 0.4673 * pH
        if pH < 5.62: return 21254 * math.exp(-2.1811 * pH)
        return 0.4014 - 0.0538 * pH
    if t == 120:
        if pH < 4.3: return 1.5375 - 0.125 * pH
        if pH < 5.0: return 5.9757 - 1.157 * pH
        return 0.546125 - 0.071225 * pH
    if t == 150:
        if pH < 3.8: return 1.0
        if pH < 5.0: return 17.634 - 7.0945 * pH + 0.715 * pH**2
        return 0.037

def norsok_m506(T, P, yCO2, pH, S):
    """NORSOK M-506 Rev.2 (2005) CS rate, mm/y. Returns (rate, flags). Inputs clamped to validity."""
    flags = []
    tC = K2C(T)
    if tC > 150: flags.append(f"T={tC:.0f}C>150C (clamped)")
    tC = min(max(tC, 5), 150)
    Pbar = P / 1e5
    a = 10**((Pbar if Pbar <= 250 else 250) * (0.0031 - 1.4 / (tC + 273.15)))
    f = a * yCO2 * Pbar
    if yCO2 * Pbar > 10: flags.append(f"pCO2={yCO2*Pbar:.0f}bar>10bar")
    if pH < 3.5: flags.append(f"pH={pH:.2f}<3.5 (clamped)")
    pH = min(max(pH, 3.5), 6.5)
    S = min(max(S, 1), 150)
    def cr_at(t):
        k = NORSOK_K[NORSOK_T.index(t)]
        ex = 0.36 if t in (5, 15) else 0.62
        return k * f**ex * (S / 19)**(0.146 + 0.0324 * math.log10(f)) * _fph(t, pH)
    for i in range(len(NORSOK_T) - 1):
        t1, t2 = NORSOK_T[i], NORSOK_T[i + 1]
        if t1 <= tC <= t2:
            c1, c2 = cr_at(t1), cr_at(t2)
            return c1 + (c2 - c1) * (tC - t1) / (t2 - t1), flags
    return cr_at(150), flags

# CRA calibration data: 17Cr ferritic-martensitic, 230 C, 4.12 wt% NaCl, static autoclave
# (MDPI Materials 2026, doi:10.3390/ma19132899): pCO2 6.36/18.28/24.57 MPa -> 0.138/0.266/0.326 mm/y
CAL_17CR = [(230 + 273.15, 6.36e6, 0.138), (230 + 273.15, 18.28e6, 0.266), (230 + 273.15, 24.57e6, 0.326)]

def pure_co2_fug(T, P):
    if HAVE_CP:
        a = CP.AbstractState("HEOS", "CO2"); a.update(CP.PT_INPUTS, P, T)
        return P * a.fugacity_coefficient(0)
    st = pr_state([1, 0, 0, 0], T, P)
    return P * math.exp(st["lnphi"][0])

def calib_factor(data):
    """F = CR_test / CR_dWM1991(no scale) at test conditions, using CO2 fugacity. Returns mean, list."""
    fs = []
    for T, P, cr in data:
        f = pure_co2_fug(T, P) / 1e5
        fs.append(cr / dwm1991(T, f, scale=False))
    return float(np.mean(fs)), fs

# ----------------------------------------------------------------------------------
# 4. Profiles
# ----------------------------------------------------------------------------------
def geotherm(z, z_ml, T_ml, z_res, T_res, T_surf):
    """Static temperature at TVD z (m below sea level/wellhead)."""
    if z <= z_ml:
        return T_surf + (T_ml - T_surf) * z / z_ml
    return T_ml + (T_res - T_ml) * (z - z_ml) / (z_res - z_ml)

def shut_in_profile(x, P_res, z_res, T_of_z, n=300):
    """Integrate dP/dz = rho g upward from datum. Returns arrays z, P, T, rho."""
    zs = np.linspace(z_res, 0, n)
    P = P_res; out = []
    for i, z in enumerate(zs):
        T = T_of_z(z)
        st = state(x, T, P); rho = st["rho"]
        out.append((z, P, T, rho, *st["phi"]))
        if i < n - 1:
            dz = zs[i] - zs[i + 1]
            # RK2
            Pm = P - 0.5 * rho * G * dz
            rho_m = state(x, T_of_z(z - 0.5 * dz), Pm)["rho"]
            P = P - rho_m * G * dz
    a = np.array(out)
    return dict(z=a[:, 0], P=a[:, 1], T=a[:, 2], rho=a[:, 3], phi=a[:, 4:8])

def colebrook(Re, rel):
    if Re < 2300: return 64 / Re
    f = 0.02
    for _ in range(30):
        f = (-2 * math.log10(rel / 3.7 + 2.51 / (Re * math.sqrt(f))))**-2
    return f

def flowing_profile(x, P_bh, T_bh, z_res, T_of_z, q_mmscfd, ID, rough=2.5e-5,
                    k_e=2.0, U_to=20.0, r_to=None, t_days=365., alpha=1.0e-6, n=300):
    """Steady single-phase gas flow up the tubing: momentum + energy (EOS enthalpy, heat loss Ramey f(t))."""
    Mm = np.asarray(x) @ MW
    w = q_mmscfd * 1e6 / 379.49 * 0.45359237 * 1000 / 86400 * Mm   # kg/s (379.49 scf/lbmol @60F,14.696)
    A = math.pi * ID**2 / 4
    r_to = r_to or ID / 2 + 0.012
    ft = math.log(2 * math.sqrt(alpha * t_days * 86400) / (r_to + 0.1)) - 0.29
    Rth = (ft + k_e / (r_to * U_to)) / (2 * math.pi * k_e)       # K.m/W
    zs = np.linspace(z_res, 0, n)
    P, T = P_bh, T_bh
    st = state(x, T, P)
    h = st["h"]          # J/mol
    out = []
    mu = 2.5e-5   # Pa.s  # ASSUMPTION (dense CO2-rich gas viscosity ~0.02-0.04 cP)
    for i, z in enumerate(zs):
        st = state(x, T, P)
        rho = st["rho"]; v = w / (rho * A)
        Re = rho * v * ID / mu
        f = colebrook(Re, rough / ID)
        tau = f / 8 * rho * v**2                 # wall shear stress, Pa
        out.append((z, P, T, rho, v, tau, *st["phi"]))
        if i == n - 1: break
        dz = zs[i] - zs[i + 1]
        dPdz = rho * G + f * rho * v**2 / (2 * ID)
        Pn = P - dPdz * dz
        if Pn < 1e5: raise ValueError("tubing cannot lift this rate (P<1 bar)")
        Te = T_of_z(z)
        q_loss = (T - Te) / Rth * dz             # W lost over dz
        rho_n = state(x, T, Pn)["rho"]; vn = w / (rho_n * A)
        hn = h - G * dz * Mm - q_loss / (w / Mm) - 0.5 * (vn**2 - v**2) * Mm
        def resid(Tt):
            return state(x, Tt, Pn)["h"] - hn
        T = brentq(resid, T - 40, T + 10)
        P, h = Pn, hn
    a = np.array(out)
    return dict(z=a[:, 0], P=a[:, 1], T=a[:, 2], rho=a[:, 3], v=a[:, 4], tau=a[:, 5], phi=a[:, 6:10], w=w,
                Rth=Rth)

# ----------------------------------------------------------------------------------
# 5. Materials database (SSC envelope, temperature limit, cost index, lead time)
# ----------------------------------------------------------------------------------
# pH2S limits in kPa. 'basis': ISO = ISO 15156-3 Annex A; FFP = fit-for-purpose literature/mill
GRADES = [
 dict(name="13Cr-80",  pH2S_kPa=10,  Tmax_C=150, cost=0.40, lead_mo=6,  cra_fac="13Cr", basis="ISO 15156-3 Tab.A.18 (10 kPa, pH>=3.5)"),
 dict(name="S13Cr-110",pH2S_kPa=10,  Tmax_C=180, cost=0.55, lead_mo=8,  cra_fac="13Cr", basis="ISO 15156-3 Tab.A.19 (10 kPa); T per NSSC chart"),
 dict(name="17Cr-110", pH2S_kPa=30,  Tmax_C=200, cost=0.65, lead_mo=8,  cra_fac="17Cr", basis="FFP condensed water (abstract claim 30 kPa) - SOURCE TO CONFIRM; T per NSSC SM17CRS"),
 dict(name="22Cr-125", pH2S_kPa=10,  Tmax_C=232, cost=1.00, lead_mo=13, cra_fac="22Cr", basis="ISO 15156-3 Tab.A.24 30<=PREN<=40"),
 dict(name="25Cr-125", pH2S_kPa=20,  Tmax_C=232, cost=1.35, lead_mo=13, cra_fac="25Cr", basis="ISO 15156-3 Tab.A.24 40<PREN<=45"),
 dict(name="Fe-Ni 25-35-3 (028/SM2535)", pH2S_kPa=1000, Tmax_C=149, cost=2.2, lead_mo=15, cra_fac="Ni", basis="NSSC SM2535 (>0.1 bar H2S; T<=149C)"),
 dict(name="Ni 2550/G3 (SM2550)",        pH2S_kPa=7000, Tmax_C=177, cost=3.0, lead_mo=15, cra_fac="Ni", basis="NSSC chart T<=177C"),
 dict(name="Ni C-276 class (SM2050/C276)", pH2S_kPa=1e9, Tmax_C=204, cost=4.5, lead_mo=16, cra_fac="Ni", basis="NSSC chart T<=204C"),
]
# cost index relative to 22Cr = 1.00  -> ASSUMPTION except 17Cr (abstract: 30-40% < 22Cr)
# lead time (months): duplex 12-14 (CRA Alloys case study), Ni-alloy 12-18 (CRA Alloys), others ASSUMPTION

CRA_FACTOR_SCALE = {"13Cr": 3.0, "17Cr": 1.0, "22Cr": 1.0, "25Cr": 0.7, "Ni": 0.05}
# relative to 17Cr calibration; 22Cr = 17Cr per Ishiguro et al. (NACE 2013 #2436: 17Cr 'equivalent to 22Cr');
# 13Cr, 25Cr, Ni scale factors are ASSUMPTION (directional only)

# ----------------------------------------------------------------------------------
# 6. Triaxial check (Lame thick wall, VME) - simplified load cases
# ----------------------------------------------------------------------------------
def vme(pi, po, Fa, OD, ID, r=None):
    ro, ri = OD / 2, ID / 2
    r = r or ri
    As = math.pi * (ro**2 - ri**2)
    k = (pi * ri**2 - po * ro**2) / (ro**2 - ri**2)
    c = (pi - po) * ri**2 * ro**2 / (ro**2 - ri**2)
    sr = k - c / r**2; st = k + c / r**2
    sa = Fa / As
    return math.sqrt(0.5 * ((sa - st)**2 + (st - sr)**2 + (sr - sa)**2))

def yield_derate(grade, TC_):
    # ASSUMPTION: linear derate 20C->200C; duplex 0.85 @200C, martensitic 0.90, Ni 0.92 (replace with mill tables)
    base = {"13Cr": 0.90, "17Cr": 0.90, "22Cr": 0.85, "25Cr": 0.85, "Ni": 0.92}[grade["cra_fac"]]
    return 1 - (1 - base) * max(0, TC_ - 20) / 180

def ksi_of(name):
    for s in ("125", "110", "80"):
        if s in name: return int(s)
    return 125

# ----------------------------------------------------------------------------------
# 7. Case runner
# ----------------------------------------------------------------------------------
TUBING = {  # OD in, nominal ppf, ID in
    "7in 29ppf":      dict(OD=7.000, ppf=29.0, ID=6.184),
    "7-5/8in 33.7ppf":dict(OD=7.625, ppf=33.7, ID=6.765),
    "9-5/8in 47ppf":  dict(OD=9.625, ppf=47.0, ID=8.681),
}
KG_PER_M_PER_PPF = 0.45359237 / 0.3048     # 1 lb/ft = 1.488 kg/m

def composition(h2s_ppm, co2=71.0, hc=28.0, n2=0.5):
    x = np.array([co2, hc, n2, h2s_ppm / 1e4]); return x / x.sum()

def run_case(name, h2s_ppm, P_sibhp_psia, T_res_F, z_ft, q_mmscfd, tubing, drawdown_psi=300.0,
             T_seabed_F=75.0, T_surf_F=82.0, water_depth_ft=475.0, n=120, grades=None, fac=None):
    import copy
    grades = copy.deepcopy(grades or GRADES); fac = dict(fac or CRA_FACTOR_SCALE)
    x = composition(h2s_ppm)
    z = z_ft * FT; zml = water_depth_ft * FT
    Tz = lambda zz: geotherm(zz, zml, F2K(T_seabed_F), z, F2K(T_res_F), F2K(T_surf_F))
    si = shut_in_profile(x, P_sibhp_psia * PSI, z, Tz, n=n)
    tb = TUBING[tubing]
    fl = flowing_profile(x, (P_sibhp_psia - drawdown_psi) * PSI, F2K(T_res_F), z, Tz, q_mmscfd,
                         tb["ID"] * 0.0254, r_to=tb["OD"] * 0.0254 / 2, n=n)
    # both profiles share the same z-grid (z_res -> 0)
    zz = si["z"]
    yH2S, yCO2 = x[3], x[0]
    res = dict(name=name, x=x.tolist(), z=zz, si=si, fl=fl, tubing=tubing, q=q_mmscfd, grades=grades, fac=fac,
               h2s_ppm=h2s_ppm, P_res=P_sibhp_psia, T_res=T_res_F, z_ft=z_ft)
    res["pH2S_si"] = yH2S * si["P"]                    # Pa
    res["fH2S_si"] = yH2S * si["P"] * si["phi"][:, 3]
    res["pH2S_fl"] = yH2S * fl["P"]
    res["fH2S_fl"] = yH2S * fl["P"] * fl["phi"][:, 3]
    res["pCO2_si"] = yCO2 * si["P"]; res["fCO2_si"] = yCO2 * si["P"] * si["phi"][:, 0]
    res["pCO2_fl"] = yCO2 * fl["P"]; res["fCO2_fl"] = yCO2 * fl["P"] * fl["phi"][:, 0]
    # in-situ pH of condensed water
    res["pH_si"] = np.array([ph_condensed(fc, fh, T, P)[0] for fc, fh, T, P in
                             zip(res["fCO2_si"], res["fH2S_si"], si["T"], si["P"])])
    res["pH_fl"] = np.array([ph_condensed(fc, fh, T, P)[0] for fc, fh, T, P in
                             zip(res["fCO2_fl"], res["fH2S_fl"], fl["T"], fl["P"])])
    # corrosion: CS models along flowing profile
    d = tb["ID"] * 0.0254
    res["CR_dwm91"] = np.array([dwm1991(T, f / 1e5) for T, f in zip(fl["T"], res["fCO2_fl"])])
    res["CR_dwm95"] = np.array([dwm1995(T, f / 1e5, v, d) for T, f, v in zip(fl["T"], res["fCO2_fl"], fl["v"])])
    nor = [norsok_m506(T, P, yCO2, ph, tau) for T, P, ph, tau in zip(fl["T"], fl["P"], res["pH_fl"], fl["tau"])]
    res["CR_norsok"] = np.array([a for a, _ in nor]); res["norsok_flags"] = sorted({f.split('=')[0] for _, fl_ in nor for f in fl_})
    F17, Fl = calib_factor(CAL_17CR); res["F17"] = F17; res["F17_list"] = Fl
    # CRA severity = envelope of the shut-in and flowing profiles (unscaled dWM-1991)
    base_fl = np.array([dwm1991(T, f / 1e5, scale=False) for T, f in zip(fl["T"], res["fCO2_fl"])])
    base_si = np.array([dwm1991(T, f / 1e5, scale=False) for T, f in zip(si["T"], res["fCO2_si"])])
    base = np.maximum(base_fl, base_si)
    res["CR_cra"] = {g["name"]: F17 * fac[g.get("fac_key", g["cra_fac"])] * base for g in grades}
    # envelopes
    res["pH2S_max"] = np.maximum(res["pH2S_si"], res["pH2S_fl"])
    res["fH2S_max"] = np.maximum(res["fH2S_si"], res["fH2S_fl"])
    res["T_max"] = np.maximum(si["T"], fl["T"])
    # water
    res["W_res_lb_mmscf"] = bukacek_lb_mmscf(F2K(T_res_F), P_sibhp_psia * PSI)
    res["W_wh_lb_mmscf"] = bukacek_lb_mmscf(fl["T"][-1], fl["P"][-1])
    res["cond_water_bpd"] = (res["W_res_lb_mmscf"] - res["W_wh_lb_mmscf"]) * q_mmscfd / 350.
    return res

def envelope_ok(g, p_kPa, T_C):
    """True where (T, pH2S) lies inside ANY row of the grade's envelope. Rows: (Tmax_C, pH2S_max_kPa)."""
    rows = g.get("env") or [(g["Tmax_C"], g["pH2S_kPa"])]
    ok = np.zeros_like(np.asarray(p_kPa, float), dtype=bool)
    for Tm, pm in rows:
        ok |= (np.asarray(T_C) <= Tm) & (np.asarray(p_kPa) <= pm)
    return ok

def pass_matrix(res, basis="partial", cr_limit=0.1):
    h = res["pH2S_max"] if basis == "partial" else res["fH2S_max"]
    M = []
    for g in res["grades"]:
        ok_env = envelope_ok(g, h / 1e3, K2C(res["T_max"]))
        ok_cr = res["CR_cra"][g["name"]] <= cr_limit
        M.append(ok_env & ok_cr)
    return np.array(M)        # [grade, node]

def optimal_zoning(res, basis="partial", max_zones=2, xo_cost_usd=75e3, price22_usd_kg=13.8, cr_limit=0.1):
    """DP over nodes (bottom->top). Minimise material cost + crossover cost with <= max_zones zones."""
    M = pass_matrix(res, basis, cr_limit)
    z = res["z"]                              # descending: z[0]=bottom
    seg = np.abs(np.diff(z))                  # node i covers seg between i and i+1 (len n-1)
    tb = TUBING[res["tubing"]]
    kgpm = tb["ppf"] * KG_PER_M_PER_PPF
    ng, nn = M.shape[0], len(seg)
    ok = M[:, :-1] & M[:, 1:]                 # grade must pass both ends of a segment
    GR = res["grades"]
    cost_seg = np.array([[seg[j] * kgpm * price22_usd_kg * GR[g]["cost"] for j in range(nn)] for g in range(ng)])
    INF = 1e30
    # dp[k][g] = min cost covering segments 0..j with k zones, last zone grade g
    best = None
    dp = np.full((max_zones + 1, ng), INF); dp[1] = np.where(ok[:, 0], cost_seg[:, 0], INF)
    back = [[[None] * ng for _ in range(max_zones + 1)] for _ in range(nn)]
    for g in range(ng): back[0][1][g] = (None, None)
    for j in range(1, nn):
        new = np.full((max_zones + 1, ng), INF)
        for k in range(1, max_zones + 1):
            for g in range(ng):
                if not ok[g, j]: continue
                c_stay = dp[k][g]
                c_sw, gs = INF, None
                if k > 1:
                    for g2 in range(ng):
                        if g2 != g and dp[k - 1][g2] + xo_cost_usd < c_sw:
                            c_sw, gs = dp[k - 1][g2] + xo_cost_usd, g2
                if c_stay <= c_sw:
                    new[k][g] = c_stay + cost_seg[g, j]; back[j][k][g] = (k, g)
                else:
                    new[k][g] = c_sw + cost_seg[g, j]; back[j][k][g] = (k - 1, gs)
        dp = new
    k, g = np.unravel_index(np.argmin(dp), dp.shape)
    if dp[k, g] >= INF: return None
    total = dp[k, g]
    path = []
    kk, gg = k, g
    for j in range(nn - 1, -1, -1):
        path.append(gg)
        if j > 0:
            kk, gg = back[j][kk][gg]
    path = path[::-1]          # grade per segment, bottom -> top
    zones = []
    start = 0
    for j in range(1, nn + 1):
        if j == nn or path[j] != path[start]:
            zones.append(dict(grade=GR[path[start]]["name"], z_bot_ft=z[start] / FT, z_top_ft=z[j] / FT,
                              length_ft=(z[start] - z[j]) / FT))
            start = j
    return dict(cost_usd=float(total), zones=zones, n_xo=len(zones) - 1)

def full_string_cost(res, grade_name, price22_usd_kg=13.8):
    tb = TUBING[res["tubing"]]; L = res["z"][0]
    g = [g for g in res["grades"] if g["name"] == grade_name][0]
    return L * tb["ppf"] * KG_PER_M_PER_PPF * price22_usd_kg * g["cost"]

def single_point_grade(res, basis="partial", cr_limit=0.1):
    """Cheapest grade that passes the WORST point (max H2S, max T, max CR) - the 'single-point' design."""
    M = pass_matrix(res, basis, cr_limit)
    names = [g["name"] for g in res["grades"]]
    for g in sorted(res["grades"], key=lambda g: g["cost"]):
        if M[names.index(g["name"])].all():
            return g["name"]
    return None

def full_string_passes(res, grade_name, basis="partial", cr_limit=0.1):
    i = [g["name"] for g in res["grades"]].index(grade_name)
    return bool(pass_matrix(res, basis, cr_limit)[i].all())

def vme_check(res, zones, packer_fluid_ppg=9.0, DF=1.25):
    """Simplified VME screening at top/bottom of each zone for 3 load cases."""
    tb = TUBING[res["tubing"]]; OD, ID = tb["OD"] * 0.0254, tb["ID"] * 0.0254
    si, fl = res["si"], res["fl"]; z = res["z"]
    As = math.pi / 4 * (OD**2 - ID**2); kgpm = tb["ppf"] * KG_PER_M_PER_PPF
    grad_pf = packer_fluid_ppg * 119.826 * G          # Pa/m
    E, alpha = 200e9, 13e-6
    out = []
    for zn in zones:
        g = [g for g in res["grades"] if g["name"] == zn["grade"]][0]
        Y = ksi_of(g["name"]) * 1000 * PSI
        for zf in (zn["z_top_ft"], zn["z_bot_ft"]):
            zm = zf * FT; i = int(np.argmin(np.abs(z - zm)))
            w_below = kgpm * (z[0] - zm) * G * (1 - 1198 / 7850)
            Tsi, Tfl = si["T"][i], fl["T"][i]
            dT_avg = float(np.mean(fl["T"] - si["T"]))
            cases = {
              "shut-in": (si["P"][i], grad_pf * zm, w_below),
              "tubing-leak (collapse)": (si["P"][i], grad_pf * zm + si["P"][-1], w_below),
              "flowing, anchored packer": (fl["P"][i], grad_pf * zm, w_below - E * alpha * As * dT_avg),
            }
            for cname, (pi, po, Fa) in cases.items():
                s = max(vme(pi, po, Fa, OD, ID, ID / 2), vme(pi, po, Fa, OD, ID, OD / 2))
                Tc_ = K2C(Tfl if "flowing" in cname else Tsi)
                SF = Y * yield_derate(g, Tc_) / s
                out.append(dict(grade=g["name"], depth_ft=round(zf), case=cname, VME_ksi=s / PSI / 1000,
                                Yd_ksi=Y * yield_derate(g, Tc_) / PSI / 1000, SF=SF, ok=SF >= DF))
    return out

def summarize(res):
    i_top, i_bot = -1, 0
    si, fl = res["si"], res["fl"]
    return dict(
        case=res["name"], h2s_ppm=res["h2s_ppm"], tubing=res["tubing"], q_mmscfd=res["q"],
        SIBHP_psia=res["P_res"], BHT_F=res["T_res"], datum_TVD_ft=res["z_ft"],
        WHSIP_psia=si["P"][i_top] / PSI, FBHP_psia=fl["P"][i_bot] / PSI, FWHP_psia=fl["P"][i_top] / PSI,
        FWHT_F=K2F(fl["T"][i_top]), v_top_ms=fl["v"][i_top], rho_top_flow=fl["rho"][i_top],
        rho_bh=si["rho"][i_bot], rho_wh_si=si["rho"][i_top],
        pH2S_BH_psi=res["pH2S_si"][i_bot] / PSI, pH2S_WH_psi=res["pH2S_si"][i_top] / PSI,
        fH2S_BH_psi=res["fH2S_si"][i_bot] / PSI, fH2S_WH_psi=res["fH2S_si"][i_top] / PSI,
        phiH2S_BH=si["phi"][i_bot, 3], phiH2S_WH=si["phi"][i_top, 3],
        pCO2_BH_psi=res["pCO2_si"][i_bot] / PSI, fCO2_BH_psi=res["fCO2_si"][i_bot] / PSI,
        pH_cond_BH_shutin=res["pH_si"][i_bot], pH_cond_WH_shutin=res["pH_si"][i_top],
        pH_cond_BH_flow=res["pH_fl"][i_bot], pH_cond_WH_flow=res["pH_fl"][i_top],
        CR_CS_dWM91_BH=res["CR_dwm91"][i_bot], CR_CS_dWM95_BH=res["CR_dwm95"][i_bot],
        CR_CS_NORSOK_BH=res["CR_norsok"][i_bot], NORSOK_flags=";".join(res["norsok_flags"]),
        F17=res["F17"], CR_17Cr_BH=res["CR_cra"]["17Cr-110"][i_bot], CR_17Cr_WH=res["CR_cra"]["17Cr-110"][i_top],
        CR_22Cr_BH=res["CR_cra"]["22Cr-125"][i_bot],
        frac_below_30kPa_partial=float(np.mean(res["pH2S_max"] <= 30e3)),
        frac_below_30kPa_fug=float(np.mean(res["fH2S_max"] <= 30e3)),
        W_res_lb_mmscf=res["W_res_lb_mmscf"], cond_water_bpd=res["cond_water_bpd"],
    )


# ----------------------------------------------------------------------------------
# 8. API TR 5C3 / ISO/TR 10400 collapse rating (minimum, without axial correction)
# ----------------------------------------------------------------------------------
def api_collapse_psi(OD_in, t_in, Yp_psi):
    Dt = OD_in / t_in; Y = Yp_psi
    A = 2.8762 + 0.10679e-5 * Y + 0.21301e-10 * Y**2 - 0.53132e-16 * Y**3
    B = 0.026233 + 0.50609e-6 * Y
    C = -465.93 + 0.030867 * Y - 0.10483e-7 * Y**2 + 0.36989e-13 * Y**3
    r = B / A
    F = 46.95e6 * (3 * r / (2 + r))**3 / (Y * (3 * r / (2 + r) - r) * (1 - 3 * r / (2 + r))**2)
    Gc = F * r
    Dt_yp = (math.sqrt((A - 2)**2 + 8 * (B + C / Y)) + (A - 2)) / (2 * (B + C / Y))
    Dt_pt = Y * (A - F) / (C + Y * (B - Gc))
    Dt_te = (2 + r) / (3 * r)
    if Dt <= Dt_yp:
        return 2 * Y * (Dt - 1) / Dt**2, "yield"
    if Dt <= Dt_pt:
        return Y * (A / Dt - B) - C, "plastic"
    if Dt <= Dt_te:
        return Y * (F / Dt - Gc), "transition"
    return 46.95e6 / (Dt * (Dt - 1)**2), "elastic"

# ----------------------------------------------------------------------------------
# 9. Alloy-content cost model (transparent replacement for guessed cost indices)
# ----------------------------------------------------------------------------------
METAL_USD_KG = {"Ni": 15.85, "Mo": 83.2, "Cr": 2.5, "W": 50.0, "Cu": 12.0, "Fe": 0.38}
# Ni: LME 3-month 15,850 USD/t (3 Dec 2026, Katadata databoks); Mo: 37.75 USD/lb (30 Nov 2026, MetalpriceAPI via
# metalsplace) = 83.2 USD/kg; Fe: billet ~383 USD/t (Argus Jan 2025); Cr, W, Cu = ASSUMPTION
CONV_USD_KG = {"martensitic": 4.0, "duplex": 8.0, "nickel": 14.0}   # ASSUMPTION: manufacturing route premium
ALLOY_COMP = {   # nominal wt%; balance Fe
    "13Cr-80":   ({"Cr": 13.0}, "martensitic"),
    "S13Cr-110": ({"Cr": 12.5, "Ni": 5.0, "Mo": 2.0}, "martensitic"),
    "17Cr-110":  ({"Cr": 17.0, "Ni": 4.0, "Mo": 2.5, "Cu": 2.0, "W": 1.0}, "martensitic"),
    "22Cr-125":  ({"Cr": 22.0, "Ni": 5.5, "Mo": 3.0}, "duplex"),
    "25Cr-125":  ({"Cr": 25.0, "Ni": 7.0, "Mo": 3.0, "W": 2.0, "Cu": 0.5}, "duplex"),
    "Ni 4c (Alloy 028/825, SM2535)": ({"Cr": 25.0, "Ni": 35.0, "Mo": 3.0}, "nickel"),
    "Ni 4d (G3/2550, SM2550)":       ({"Cr": 25.0, "Ni": 50.0, "Mo": 6.0}, "nickel"),
    "Ni 4e (C-276)":                 ({"Cr": 15.5, "Ni": 57.0, "Mo": 16.0, "W": 3.75}, "nickel"),
}
def unit_price(name, metal=None, conv=None):
    metal = metal or METAL_USD_KG; conv = conv or CONV_USD_KG
    comp, route = ALLOY_COMP[name]
    fe = 100 - sum(comp.values())
    alloy = sum(metal[el] * w / 100 for el, w in comp.items()) + metal["Fe"] * fe / 100
    return alloy + conv[route]
