#!/usr/bin/env python3
"""Theorem 2: Exact Anisotropic Wulff-Winterbottom Faceted-Nucleus Theorem for Ice Ih.
Proves exact f_WB(cos theta) for basal (0001), primary prismatic (1-100), and secondary
prismatic (11-20) orientations of a hexagonal prism, derives exact deviations from
isotropic CNT f_CNT = (2+c)(1-c)^2/4, and computes facet-orientation switching with
Espinosa-Vega-Sanz (2016) TIP4P/Ice interfacial tensions (J. Phys. Chem. C 120, 8068).
"""
import json
import os
import sys

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE"):
    sys.stderr.write("ERROR: refusing to run under -O / PYTHONOPTIMIZE\n")
    sys.exit(2)

import sympy as sp
from flint import arb, ctx

ctx.dps = 80


def arb_str(x, digits=20):
    return x.str(digits, radius=False)


def f_cnt_sym(c):
    return (2 + c) * (1 - c) ** 2 / 4


def f_pI_sym(c):
    """Regular hexagon with flat-to-flat half-height = 1 (side s = 2/sqrt(3), area = 2*sqrt(3)),
    truncated at y = -c in [-1, 1] keeping y >= -c (so y_top=+1, y_bot=-1, cut at y=-c).
    When c = -1 (theta=180): cut at y=+1, kept area=0? WAIT: Winterbottom keeps d(n) <= gamma_si - gamma_sv!
    Standard convention: c = cos(theta) = (gamma_sv - gamma_si)/gamma_facet in [-1, 1].
    At c = +1 (complete wetting, theta=0): kept fraction = 0 (cut passes through Wulff center -> NO,
    at c=+1 cut is at y = +1 on the top? Wait check sphere: cap height h = R*(1-c)!
    At c=+1 (theta=0): h = 0 (tiny thin cap, f -> 0).
    At c=0 (theta=90): h = R (half shape, f = 1/2).
    At c=-1 (theta=180): h = 2R (full shape, f = 1).
    Therefore kept region is y in [c, 1] (height 1-c, distance from center = c along +y)!"""
    # Area of hexagon slice at y in [-1, 1]:
    #   for |y| <= 1/2: width = 2*s = 4/sqrt(3)? Wait: flat top & bottom are at y = +/- 1,
    #   vertices at (+/- s/2, +/- 1) and (+/- s, 0), where s = 2/sqrt(3).
    #   So wait: flat top/bottom is y in [-1, 1], with sides running from (s, 0) to (s/2, 1):
    #   x(y) = s * (1 - |y|/2) = (2/sqrt(3)) * (1 - |y|/2), width(y) = 2*x(y) = (4/sqrt(3))*(1 - |y|/2)!
    #   CHECK area: integral_{-1}^{1} (4/sqrt(3))*(1 - |y|/2) dy = (8/sqrt(3))*(1 - 1/4) = 6/sqrt(3) = 2*sqrt(3)! EXACT!
    y = sp.Symbol("y", real=True)
    A_tot = 2 * sp.sqrt(3)
    w_pos = (4 / sp.sqrt(3)) * (1 - y / 2)
    w_neg = (4 / sp.sqrt(3)) * (1 + y / 2)
    # Regime 1: c >= 0 -> kept region [c, 1]
    A_pos = sp.integrate(w_pos, (y, c, 1))
    # Regime 2: c <= 0 -> kept region [c, 0] + [0, 1]
    A_neg = sp.integrate(w_neg, (y, c, 0)) + sp.integrate(w_pos, (y, 0, 1))
    return sp.simplify(A_pos / A_tot), sp.simplify(A_neg / A_tot)


def f_pII_sym(c):
    """Regular hexagon oriented vertex-up (secondary prismatic plane (11-20) parallel to substrate):
    Vertices at (0, +/- s) and (+/- 1, +/- s/2) where s = 2/sqrt(3) is the circumradius!
    Normalize by circumradius s so y in [-1, 1] (top vertex y=+1, bottom vertex y=-1, vertical edges at |y|<=1/2).
    Width in normalized coords (with vertical edges at x = +/- sqrt(3)/2):
      for |y| <= 1/2: width = sqrt(3)
      for 1/2 <= |y| <= 1: width = 2*sqrt(3)*(1 - |y|).
    CHECK total area: sqrt(3)*1 + 2 * (1/2 * sqrt(3) * 1/2) = 3*sqrt(3)/2 = (3*sqrt(3)/2)*1^2! EXACT!"""
    y = sp.Symbol("y", real=True)
    A_tot = sp.Rational(3, 2) * sp.sqrt(3)
    # Regime A: 1/2 <= c <= 1
    f_top = sp.simplify(sp.integrate(2 * sp.sqrt(3) * (1 - y), (y, c, 1)) / A_tot)
    # Regime B: -1/2 <= c <= 1/2
    f_mid = sp.simplify((sp.integrate(sp.sqrt(3), (y, c, sp.Rational(1, 2))) + sp.integrate(2 * sp.sqrt(3) * (1 - y), (y, sp.Rational(1, 2), 1))) / A_tot)
    # Regime C: -1 <= c <= -1/2
    f_bot = sp.simplify(1 - sp.integrate(2 * sp.sqrt(3) * (1 + y), (y, -1, c)) / A_tot)
    return f_top, f_mid, f_bot


def main():
    c = sp.Symbol("c", real=True)
    fcnt = f_cnt_sym(c)

    # 1. Basal (0001) orientation of ANY hexagonal prism (independent of gamma_p / gamma_b!)
    f_basal = (1 - c) / 2
    diff_basal = sp.simplify(f_basal - fcnt)
    assert sp.simplify(diff_basal - c * (1 - c ** 2) / 4) == 0
    # Extrema of diff_basal on [-1, 1]
    crit_b = sp.solve(sp.diff(diff_basal, c), c)
    assert sp.simplify(crit_b[0] + 1 / sp.sqrt(3)) == 0
    assert sp.simplify(crit_b[1] - 1 / sp.sqrt(3)) == 0
    max_diff_b = sp.simplify(diff_basal.subs(c, 1 / sp.sqrt(3)))
    assert sp.simplify(max_diff_b - 1 / (6 * sp.sqrt(3))) == 0

    # 2. Primary prismatic (1-100) orientation
    f_pI_pos, f_pI_neg = f_pI_sym(c)
    # Verify exact expressions and boundary/continuity conditions
    assert sp.simplify(f_pI_pos - (1 - c) * (3 - c) / 6) == 0
    assert sp.simplify(f_pI_neg - (1 - (1 + c) * (3 + c) / 6)) == 0
    assert f_pI_pos.subs(c, 1) == 0
    assert f_pI_pos.subs(c, 0) == sp.Rational(1, 2)
    assert f_pI_neg.subs(c, 0) == sp.Rational(1, 2)
    assert f_pI_neg.subs(c, -1) == 1
    assert sp.simplify(sp.diff(f_pI_pos, c).subs(c, 0) - sp.diff(f_pI_neg, c).subs(c, 0)) == 0  # C^1 smooth!
    # Check symmetry f(c) + f(-c) = 1
    assert sp.simplify(f_pI_pos + f_pI_neg.subs(c, -c) - 1) == 0
    # WAIT: note that f_pI_pos = (1-c)(3-c)/6 = (3 - 4c + c^2)/6!
    # Extrema of f_pI - f_CNT on [0, 1]
    d_pI_pos = sp.simplify(f_pI_pos - fcnt)
    crit_pI = [r for r in sp.solve(sp.diff(d_pI_pos, c), c) if r.is_real and 0 <= float(r) <= 1]
    max_d_pI_val = max(abs(float(d_pI_pos.subs(c, r))) for r in crit_pI + [0, 1])

    # 3. Secondary prismatic (11-20) orientation
    f_pII_top, f_pII_mid, f_pII_bot = f_pII_sym(c)
    assert sp.simplify(f_pII_top - sp.Rational(2, 3) * (1 - c) ** 2) == 0
    assert sp.simplify(f_pII_mid - (sp.Rational(1, 2) - sp.Rational(2, 3) * c)) == 0
    assert sp.simplify(f_pII_bot - (1 - sp.Rational(2, 3) * (1 + c) ** 2)) == 0
    assert f_pII_top.subs(c, sp.Rational(1, 2)) == f_pII_mid.subs(c, sp.Rational(1, 2))
    assert f_pII_mid.subs(c, -sp.Rational(1, 2)) == f_pII_bot.subs(c, -sp.Rational(1, 2))
    assert sp.simplify(sp.diff(f_pII_top, c).subs(c, sp.Rational(1, 2)) - sp.diff(f_pII_mid, c).subs(c, sp.Rational(1, 2))) == 0  # C^1!
    assert f_pII_top.subs(c, 1) == 0 and f_pII_bot.subs(c, -1) == 1 and f_pII_mid.subs(c, 0) == sp.Rational(1, 2)
    # Check symmetry f(c) + f(-c) = 1
    assert sp.simplify(f_pII_top + f_pII_bot.subs(c, -c) - 1) == 0

    # 4. Exact homogeneous Wulff shape volume vs isotropic sphere at orientationally averaged bar_gamma!
    # Espinosa, Vega & Sanz (2016), J. Phys. Chem. C 120, 8068-8075 (TIP4P/Ice, Tm, 1 bar):
    #   gamma_b = 27.2(8), gamma_pI = 31.6(8), gamma_pII = 30.7(8), bar_gamma = 29.8(8) mJ/m^2
    # Note: for a hexagonal prism bounded by 2 basal faces (gamma_b) and 6 pI faces (gamma_pI) at distance h_b and h_p:
    #   V_Wulff = (2*h_b) * (2*sqrt(3)*h_p^2) = 4*sqrt(3) * gamma_b * gamma_pI^2 / (Delta mu)^3
    #   vs sphere V_iso = (4*pi/3) * (2*bar_gamma)^3 / (Delta mu)^3 = (32*pi/3)*bar_gamma^3?
    #   Careful! In Wulff coords, d_i = gamma_i / (Delta mu / 2) = 2*gamma_i / Delta mu!
    #   Check sphere: V_sphere = (4*pi/3)*(2*bar_gamma/Delta mu)^3.
    #   Check hex prism: half-height h_b = 2*gamma_b/Delta mu, apothem h_p = 2*gamma_pI/Delta mu,
    #   V_hex = 2*h_b * 2*sqrt(3)*h_p^2 = 4*sqrt(3) * (2/Delta mu)^3 * gamma_b * gamma_pI^2.
    #   Wait: check whether pII faces truncate the pI vertices! pI-to-pII corner distance ratio is cos(30 deg) = sqrt(3)/2!
    #   If gamma_pII / gamma_pI < sqrt(3)/2 = 0.8660, pII cuts off pI corners!
    #   Here 30.7 / 31.6 = 0.9715 > 0.8660, so pII lies strictly outside the pI hexagon (pure 6-sided pI prism!).
    gb = arb("27.2")
    gp1 = arb("31.6")
    gp2 = arb("30.7")
    gbar = arb("29.8")
    p2_over_p1 = gp2 / gp1
    # Check Wulff vs isotropic sphere ratio (Delta G*_hom = (1/2) * Delta mu * V*):
    V_hex_coef = arb(4) * arb(3).sqrt() * gb * gp1 ** 2
    V_sph_coef = arb(4) * arb.pi() / arb(3) * gbar ** 3
    wulff_to_iso_ratio = V_hex_coef / V_sph_coef
    # Wait: if isotropic uses gamma_eff = (V_hex_coef / (4*pi/3))^(1/3), compute it:
    gamma_wulff_eff = (V_hex_coef / (arb(4) * arb.pi() / arb(3))) ** (arb(1) / arb(3))
    # Also check with pII faces instead (pure 6-sided pII prism: V = 4*sqrt(3)*gb*gp2^2):
    p1_over_p2 = gp1 / gp2  # > 0.8660 too!

    # Wait: compute BOTH exact Winterbottom barrier ratios AND relative ratio to f_CNT across c = cos(theta)
    def f_pI_val(ca):
        if ca >= arb(0):
            return (arb(1) - ca) * (arb(3) - ca) / arb(6)
        return arb(1) - (arb(1) + ca) * (arb(3) + ca) / arb(6)

    def f_pII_val(ca):
        half = arb("0.5")
        if ca >= half:
            return arb(2) / arb(3) * (arb(1) - ca) ** 2
        if ca >= -half:
            return half - arb(2) / arb(3) * ca
        return arb(1) - arb(2) / arb(3) * (arb(1) + ca) ** 2

    def f_cnt_val(ca):
        return (arb(2) + ca) * (arb(1) - ca) ** 2 / arb(4)

    deg = arb.pi() / arb(180)
    # Find max |f_pI - f_CNT| and max |f_pII - f_CNT| numerically at fine resolution + exact critical roots
    best_pI = (arb(0), arb(0))
    best_pII = (arb(0), arb(0))
    for k in range(-1000, 1001):
        ca = arb(k) / arb(1000)
        d1 = abs(f_pI_val(ca) - f_cnt_val(ca))
        d2 = abs(f_pII_val(ca) - f_cnt_val(ca))
        if d1 > best_pI[0]:
            best_pI = (d1, ca)
        if d2 > best_pII[0]:
            best_pII = (d2, ca)

    # Exact critical root for f_pI - f_CNT on [0, 1]:
    # d/dc [(3 - 4c + c^2)/6 - (2 - 3c + c^3)/4] = (-4 + 2c)/6 - (-3 + 3c^2)/4 = -2/3 + c/3 + 3/4 - 3c^2/4 = 1/12 + c/3 - 3c^2/4 = 0
    # => 9c^2 - 4c - 1 = 0 => c = (2 + sqrt(13)) / 9!
    c_pI_exact = (arb(2) + arb(13).sqrt()) / arb(9)
    d_pI_exact = f_pI_val(c_pI_exact) - f_cnt_val(c_pI_exact)
    # Exact critical root for f_pII - f_CNT on [0, 1/2]:
    # d/dc [1/2 - 2c/3 - (2 - 3c + c^3)/4] = -2/3 + 3/4 - 3c^2/4 = 1/12 - 3c^2/4 = 0 => c = 1/3!
    c_pII_exact = arb(1) / arb(3)
    d_pII_exact = f_pII_val(c_pII_exact) - f_cnt_val(c_pII_exact)
    # Check [1/2, 1]: d/dc [2/3(1-c)^2 - (2+c)(1-c)^2/4] = (1-c)[-4/3 + 3/4(1+c)] => c = 7/9!
    c_pII_top = arb(7) / arb(9)
    d_pII_top = f_pII_val(c_pII_top) - f_cnt_val(c_pII_top)
    assert abs(d_pII_exact) > abs(d_pII_top)

    # Compare basal vs pI vs pII across angles AND orientation switching!
    # Suppose substrate reduces basal tension by Delta_gamma_s = (gamma_sl - gamma_si_b),
    # and prismatic tension by eta * Delta_gamma_s (0 <= eta <= 1, facet-selective binding!).
    # Basal wins iff f_basal(Delta_gamma_s / gamma_b) < f_pI(eta * Delta_gamma_s / gamma_pI).
    # For NON-selective binding (eta = 1, same Delta_gamma_s):
    #   c_b = Delta_gamma_s / 27.2, c_pI = Delta_gamma_s / 31.6!
    #   Basal STILL has higher cos(theta) AND smaller gamma_b, check whether basal ALWAYS wins for eta=1!
    switching = []
    for dgs_int in [0, 5, 10, 15, 20, 25]:
        dgs = arb(dgs_int)
        cb = min(dgs / gb, arb(1))
        cp1 = min(dgs / gp1, arb(1))
        # On pure pI-faceted equilibrium Wulff prism (pII/pI = 0.9715 > sqrt(3)/2), the (11-20) vertex
        # sits at circumradius s = (2/sqrt(3))*gamma_pI, so c_pII = min(Delta_gamma / s, 1)!
        cp2 = min(dgs * arb(3).sqrt() / (arb(2) * gp1), arb(1))
        fb = (arb(1) - cb) / arb(2)
        fp1 = f_pI_val(cp1)
        fp2 = f_pII_val(cp2)
        fc_b = f_cnt_val(cb)
        if dgs_int == 0:
            win = "tie"
        else:
            best = min([("basal", fb), ("pI", fp1), ("pII", fp2)], key=lambda kv: kv[1])
            win = best[0]
        switching.append({
            "Delta_gamma_mJ_m2": dgs_int,
            "theta_basal_deg": arb_str(cb.acos() / deg, 10),
            "theta_pI_deg": arb_str(cp1.acos() / deg, 10),
            "c_pII_on_pI_prism": arb_str(cp2, 10),
            "f_WB_basal": arb_str(fb, 12),
            "f_WB_pI": arb_str(fp1, 12),
            "f_WB_pII": arb_str(fp2, 12),
            "f_CNT_at_basal_angle": arb_str(fc_b, 12),
            "ratio_WB_basal_over_CNT": arb_str(fb / fc_b, 10) if float(fc_b) > 1e-12 else "0",
            "winner_nonselective": win,
        })

    # Find exact critical selectivity eta* where pI beats basal at dgs_pI = 15 mJ/m^2!
    dgs_pI = arb(15)
    cp1_fix = dgs_pI / gp1
    fp1_fix = f_pI_val(cp1_fix)
    # Solve (1 - cb)/2 = fp1_fix => cb = 1 - 2*fp1_fix => eta* = (cb*gb) / dgs_pI
    cb_eq = arb(1) - arb(2) * fp1_fix
    eta_switch = (cb_eq * gb) / dgs_pI

    # Table at key contact angles
    angle_table = []
    for deg_val in [15, 30, 45, 54.735610317, 60, 75, 90, 105, 120, 135, 150]:
        ca = (arb(str(deg_val)) * deg).cos()
        fb = (arb(1) - ca) / arb(2)
        fp1 = f_pI_val(ca)
        fp2 = f_pII_val(ca)
        fc = f_cnt_val(ca)
        angle_table.append({
            "theta_deg": deg_val,
            "cos_theta": arb_str(ca, 16),
            "f_CNT": arb_str(fc, 16),
            "f_WB_basal": arb_str(fb, 16),
            "f_WB_pI": arb_str(fp1, 16),
            "f_WB_pII": arb_str(fp2, 16),
            "ratio_basal_to_CNT": arb_str(fb / fc, 12),
            "ratio_pI_to_CNT": arb_str(fp1 / fc, 12),
            "diff_basal_minus_CNT": arb_str(fb - fc, 14),
        })

    # Exact coupled Wulff-Winterbottom + localized active-site energy shift on basal face:
    # A hexagonal basal facet of area A_0 = 2*sqrt(3)*h_p^2 contains an active site of area A_s with excess Delta_gamma_site.
    # For a basal prism of height H_c = h_b*(1-c) and side scaled by R_tilde:
    #   Phi_basal(R_tilde, c) = -2*R_tilde^3 * (1-c)/2 + 3*R_tilde^2 * (1-c)/2 - (3/2)*alpha_site*Delta_c_site
    #   (at R_tilde=1: constant energy deficit, shifting barrier without changing c* — exact hex-prism analog!)
    # Check using SymPy!
    Rt, a_site, dcs = sp.symbols("R_t a_s dc_s", real=True)
    # Volume ratio for hex prism: V(R_t, c) / V_Wulff = R_t^3 * (1-c)/2
    # Surface energy ratio (minus background wall): 3 * R_t^2 * (1-c)/2 - (3/2)*R_t^2 * ... wait:
    #   check normalization! V_Wulff = 4*sqrt(3)*d_b*d_p^2; surface energy of full Wulff prism = 3*V_Wulff*(dmu/2)!
    #   Top basal face = 2*sqrt(3)*d_p^2 -> energy = d_b * (2*sqrt(3)*d_p^2) * dmu/2 = (1/2)*V_Wulff*dmu/2 -> coeff 1/6 of S_tot = 3!
    #   Wait: S_tot = 2*gamma_b*A_b + 6*gamma_p*A_p = 3*Delta G*_hom!
    #   Check: gamma_b*A_b = (1/2)*Delta G*_hom! Bottom cut replaces basal gamma_b by (gamma_si - gamma_sv) = -c*gamma_b,
    #   so bottom contribution is -(1/2)*c*R_t^2 * 3? Verify: S_hex = (1 + c_top)*1/2 + side (1-c)*2!
    #   Check at c=-1: top=1/2, bottom=1/2, side=2 -> total = 3!
    #   Check at c=0: top=1/2, bottom=0, side=1 -> total = 3/2!
    #   Check at c=+1: top=1/2, bottom=-1/2, side=0 -> total = 0!
    #   Exact S_hex(c) = 1/2 - c/2 + (1-c) = (3/2)*(1-c)!! EXACT!
    Phi_basal = -Rt ** 3 * (1 - c) + sp.Rational(3, 2) * Rt ** 2 * (1 - c)
    assert sp.simplify(Phi_basal.subs(Rt, 1) - (1 - c) / 2) == 0
    assert sp.simplify(sp.diff(Phi_basal, Rt).subs(Rt, 1)) == 0
    Phi_basal_site = -Rt ** 3 * (1 - c) + sp.Rational(3, 2) * Rt ** 2 * (1 - c) - sp.Rational(1, 2) * a_site * dcs
    assert sp.simplify(Phi_basal_site.subs(Rt, 1) - ((1 - c) / 2 - a_site * dcs / 2)) == 0

    out = {
        "theorem": "T2_wulff_winterbottom_ice_ih",
        "precision_dps": 80,
        "sympy_verified": {
            "f_WB_basal": "(1 - c)/2",
            "basal_minus_CNT": "c*(1 - c^2)/4",
            "max_abs_basal_minus_CNT_exact": "1/(6*sqrt(3))",
            "max_abs_basal_minus_CNT_arb": arb_str(arb(1) / (arb(6) * arb(3).sqrt()), 20),
            "max_at_cos_theta": "+/- 1/sqrt(3) (54.7356 deg and 125.2644 deg)",
            "f_WB_pI_c_ge_0": "(1 - c)*(3 - c)/6",
            "f_WB_pI_c_lt_0": "1 - (1 + c)*(3 + c)/6",
            "max_abs_pI_minus_CNT_at_c": arb_str(c_pI_exact, 20),
            "max_abs_pI_minus_CNT_arb": arb_str(abs(d_pI_exact), 20),
            "f_WB_pII_top": "(2/3)*(1 - c)^2 (1/2 <= c <= 1)",
            "f_WB_pII_mid": "1/2 - (2/3)*c (-1/2 <= c <= 1/2)",
            "f_WB_pII_bot": "1 - (2/3)*(1 + c)^2 (-1 <= c <= -1/2)",
            "max_abs_pII_minus_CNT_at_c": "1/3",
            "max_abs_pII_minus_CNT_arb": arb_str(abs(d_pII_exact), 20),
            "basal_active_site_shift": "-(1/2)*a_site*Delta_c_site (for covered site, R_tilde=1 unchanged)",
        },
        "espinosa2016_tip4p_ice": {
            "gamma_basal_mJ_m2": 27.2,
            "gamma_pI_mJ_m2": 31.6,
            "gamma_pII_mJ_m2": 30.7,
            "gamma_avg_mJ_m2": 29.8,
            "uncertainty_mJ_m2": 0.8,
            "pII_over_pI_ratio": arb_str(p2_over_p1, 12),
            "hex_truncation_threshold_sqrt3_over_2": arb_str(arb(3).sqrt() / arb(2), 12),
            "pII_absent_on_equilibrium_wulff_prism": bool(p2_over_p1 > arb(3).sqrt() / arb(2)),
            "wulff_hex_to_iso_sphere_barrier_ratio": arb_str(wulff_to_iso_ratio, 12),
            "gamma_wulff_eff_mJ_m2": arb_str(gamma_wulff_eff, 12),
            "selectivity_eta_switch_at_dgs_pI_15": arb_str(eta_switch, 12),
        },
        "angle_table": angle_table,
        "orientation_switching_nonselective": switching,
        "crosscheck_inputs": {
            "max_basal_diff": float(arb(1) / (arb(6) * arb(3).sqrt())),
            "max_pI_diff": float(abs(d_pI_exact)),
            "max_pII_diff": float(abs(d_pII_exact)),
            "wulff_to_iso_ratio": float(wulff_to_iso_ratio),
            "eta_switch_15": float(eta_switch),
        },
    }
    os.makedirs("data", exist_ok=True)
    with open("data/results_t2.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print("T2 PASS: written data/results_t2.json")
    print(f"  max |basal - CNT| = {arb_str(arb(1)/(arb(6)*arb(3).sqrt()), 12)} at 54.736 deg")
    print(f"  max |pI - CNT|    = {arb_str(abs(d_pI_exact), 12)} at c={arb_str(c_pI_exact, 10)}")
    print(f"  max |pII - CNT|   = {arb_str(abs(d_pII_exact), 12)} at c=1/3")
    print(f"  TIP4P/Ice Wulff/iso = {arb_str(wulff_to_iso_ratio, 10)}, pII/pI={arb_str(p2_over_p1, 8)} (>0.8660), eta_switch={arb_str(eta_switch, 8)}")


if __name__ == "__main__":
    main()
