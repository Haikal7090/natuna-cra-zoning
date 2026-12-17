"""Largest gas rate per well whose flowing velocity stays below the API RP 14E erosional velocity (Section 2 of the paper).

Usage:  python3 erosional_rate.py          (prints the limit for 7 in., 7-5/8 in. and 9-5/8 in. tubing at the 1,265 psia flowing wellhead pressure)
"""
import numpy as np
from natuna_cra_zoning import TUBING, FT, PSI, F2K, composition, geotherm, flowing_profile

from final_basis import state_from_centroid, SHOE_FT, FWHP_PSIA, drawdown_for_fwhp
_P, _T = state_from_centroid(910, SHOE_FT)
FINAL_BASIS = dict(h2s_ppm=910, z_ft=SHOE_FT, T_res_F=_T, P_sibhp_psia=_P)   # tubing shoe, integrated from the centroid


def max_rate_for_tubing(tubing, C=200, p=FINAL_BASIS, fwhp_psia=FWHP_PSIA):
    """Largest q (MMscfd) whose flowing velocity is at or below v_e = C / sqrt(rho_m) everywhere (v_e ft/s, rho_m lbm/ft3)."""
    x = composition(p["h2s_ppm"]); tb = TUBING[tubing]
    z = p["z_ft"] * FT; zml = 475 * FT                                  # 475 ft water depth
    Tz = lambda zz: geotherm(zz, zml, F2K(75), z, F2K(p["T_res_F"]), F2K(82))   # ASSUMPTION: seabed 75 F, surface 82 F

    def margin(q):
        try:
            drawdown_psi = drawdown_for_fwhp(p["h2s_ppm"], p["P_sibhp_psia"], p["T_res_F"], p["z_ft"], q, tubing, fwhp_psia)
            f = flowing_profile(x, (p["P_sibhp_psia"] - drawdown_psi) * PSI, F2K(p["T_res_F"]), z, Tz, q,
                                tb["ID"] * 0.0254, r_to=tb["OD"] * 0.0254 / 2, n=60)
        except Exception:
            return -1.0
        ve = C / np.sqrt(f["rho"] / 16.0185) * FT                       # m/s
        return float(np.min(ve - f["v"]))

    lo, hi = 20.0, 400.0
    if margin(hi) > 0:
        return hi
    for _ in range(14):                                                 # bisection
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if margin(mid) > 0 else (lo, mid)
    return lo


if __name__ == "__main__":
    for t in ("7in 29ppf", "7-5/8in 33.7ppf", "9-5/8in 47ppf"):
        q = max_rate_for_tubing(t)
        print(f"{t:<16} {q:6.0f} MMscfd per well -> {3500 / q:4.1f} wells for 3.5 Bscf/d")
