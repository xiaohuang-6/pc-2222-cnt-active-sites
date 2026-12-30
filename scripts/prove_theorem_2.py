#!/usr/bin/env python3
"""Theorem 2: Exact Anisotropic Wulff-Winterbottom Faceted-Nucleus Theorem for Ice Ih.
Proves exact f_WB(cos theta) for:
  (a) basal (0001) orientation (universal for ANY uniform prism cross-section),
  (b) general 12-sided dodecagonal prism (both pI (1-100) and pII (11-20) equilibrium
      side faces, present whenever sqrt(3)/2 < gamma_pII / gamma_pI < 2/sqrt(3)),
  (c) limiting 6-sided regular hexagonal prisms (pure pI for rho >= 2/sqrt(3),
      pure pII for rho <= sqrt(3)/2).
Applies the exact 12-sided dodecagonal Wulff construction to Espinosa, Vega & Sanz (2016)
TIP4P/Ice interfacial tensions (J. Phys. Chem. C 120, 8068): basal 27.2(8), pI 31.6(8),
pII 30.7(8), avg 29.8(8) mJ/m^2, where 0.8660 < 30.7/31.6 = 0.9715 < 1.1547 so BOTH
pI and pII faces appear on the equilibrium Wulff prism (12 side faces).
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


def f_pI_hex6_sym(c):
    """Limiting pure 6-sided pI regular hexagon (valid for rho = gamma_pII/gamma_pI >= 2/sqrt(3))."""
    y = sp.Symbol("y", real=True)
    A_tot = 2 * sp.sqrt(3)
    w_pos = (4 / sp.sqrt(3)) * (1 - y / 2)
    w_neg = (4 / sp.sqrt(3)) * (1 + y / 2)
    A_pos = sp.integrate(w_pos, (y, c, 1))
    A_neg = sp.integrate(w_neg, (y, c, 0)) + sp.integrate(w_pos, (y, 0, 1))
    return sp.simplify(A_pos / A_tot), sp.simplify(A_neg / A_tot)


def f_pII_hex6_sym(c):
    """Limiting pure 6-sided pII regular hexagon (vertex-up, valid for rho <= sqrt(3)/2)."""
    y = sp.Symbol("y", real=True)
    A_tot = sp.Rational(3, 2) * sp.sqrt(3)
    f_top = sp.simplify(sp.integrate(2 * sp.sqrt(3) * (1 - y), (y, c, 1)) / A_tot)
    f_mid = sp.simplify(
        (
            sp.integrate(sp.sqrt(3), (y, c, sp.Rational(1, 2)))
            + sp.integrate(2 * sp.sqrt(3) * (1 - y), (y, sp.Rational(1, 2), 1))
        )
        / A_tot
    )
    f_bot = sp.simplify(1 - sp.integrate(2 * sp.sqrt(3) * (1 + y), (y, -1, c)) / A_tot)
    return f_top, f_mid, f_bot


def f_dodec12_sym(cc, rho):
    """Exact 12-sided dodecagonal-prism Winterbottom ratio f_12(c; rho) for c in [0, 1]
    and sqrt(3)/2 <= rho <= 2/sqrt(3).

    Normals: primary cut faces at 0, 60, 120, 180, 240, 300 deg (distance 1),
             secondary faces at 30, 90, 150, 210, 270, 330 deg (distance rho).
    By exact 30-deg duality:
      f_WB^pI(c)  = f_12(c; gamma_pII / gamma_pI)
      f_WB^pII(c) = f_12(c; gamma_pI / gamma_pII)
    For c in [-1, 0], f_12(c; rho) = 1 - f_12(-c; rho).
    """
    x = sp.Symbol("x", real=True)
    s3 = sp.sqrt(3)
    x2 = s3 * rho - 1
    x3 = 2 - s3 * rho
    y_a = 2 * rho - s3 * x       # edge on 30-deg face for x in [x2, 1]
    y_b = (2 - x) / s3           # edge on 60-deg face for x in [x3, x2]
    y_c = rho                    # edge on 90-deg face for x in [0, x3]
    A_full = sp.simplify(4 * (sp.integrate(y_a, (x, x2, 1)) + sp.integrate(y_b, (x, x3, x2)) + sp.integrate(y_c, (x, 0, x3))))
    f_seg1 = sp.simplify(2 * sp.integrate(y_a, (x, cc, 1)) / A_full)
    f_seg2 = sp.simplify(2 * (sp.integrate(y_b, (x, cc, x2)) + sp.integrate(y_a, (x, x2, 1))) / A_full)
    f_seg3 = sp.simplify(
        2 * (sp.integrate(y_c, (x, cc, x3)) + sp.integrate(y_b, (x, x3, x2)) + sp.integrate(y_a, (x, x2, 1))) / A_full
    )
    return A_full, x2, x3, f_seg1, f_seg2, f_seg3


def f_cnt_arb(ca):
    return (arb(2) + ca) * (arb(1) - ca) ** 2 / arb(4)


def f_pI_hex6_arb(ca):
    if ca >= arb(0):
        return (arb(1) - ca) * (arb(3) - ca) / arb(6)
    return arb(1) - (arb(1) + ca) * (arb(3) + ca) / arb(6)


def f_pII_hex6_arb(ca):
    half = arb("0.5")
    if ca >= half:
        return arb(2) / arb(3) * (arb(1) - ca) ** 2
    if ca >= -half:
        return half - arb(2) / arb(3) * ca
    return arb(1) - arb(2) / arb(3) * (arb(1) + ca) ** 2


def f_dodec12_arb(ca, rho):
    if ca < arb(0):
        return arb(1) - f_dodec12_arb(-ca, rho)
    s3 = arb(3).sqrt()
    D = arb(4) * rho - s3 * (arb(1) + rho ** 2)
    x2 = s3 * rho - arb(1)
    x3 = arb(2) - s3 * rho
    if ca >= x2:
        return (arb(1) - ca) * (arb(4) * rho - s3 * (arb(1) + ca)) / (arb(6) * D)
    if ca >= x3:
        return arb(1) / arb(3) + s3 * (ca ** 2 - arb(4) * ca + arb(1)) / (arb(18) * D)
    return arb("0.5") - rho * ca / (arb(3) * D)


def exact_max_diff_dodec12_arb(rho):
    """Exact global maximum of |f_12(c; rho) - f_CNT(c)| on [-1, 1] by solving all three
    segment derivative quadratics in 80-dps Arb and checking endpoints/breakpoints."""
    s3 = arb(3).sqrt()
    D = arb(4) * rho - s3 * (arb(1) + rho ** 2)
    x2 = s3 * rho - arb(1)
    x3 = arb(2) - s3 * rho
    cands = [("0", arb(0)), ("x3", x3), ("x2", x2), ("1", arb(1))]

    # seg3: [0, x3]: 3/4 - rho/(3D) - 3/4 c^2 = 0 => c^2 = 1 - 4*rho/(9*D)
    c3_sq = arb(1) - arb(4) * rho / (arb(9) * D)
    if c3_sq > arb(0):
        c3 = c3_sq.sqrt()
        if arb(0) <= c3 <= x3:
            cands.append(("seg3_root", c3))

    # seg2: [x3, x2]: 27*D*c^2 - 4*s3*c + (8*s3 - 27*D) = 0
    disc2 = arb(48) - arb(108) * D * (arb(8) * s3 - arb(27) * D)
    if disc2 >= arb(0):
        sd2 = disc2.sqrt()
        for nm, r in [("seg2_root_p", (arb(4) * s3 + sd2) / (arb(54) * D)), ("seg2_root_m", (arb(4) * s3 - sd2) / (arb(54) * D))]:
            if x3 <= r <= x2:
                cands.append((nm, r))

    # seg1: [x2, 1]: 9*D*c^2 + 4*s3*c - (8*rho + 9*D) = 0
    disc1 = arb(48) + arb(36) * D * (arb(8) * rho + arb(9) * D)
    if disc1 >= arb(0):
        sd1 = disc1.sqrt()
        for nm, r in [("seg1_root_p", (-arb(4) * s3 + sd1) / (arb(18) * D)), ("seg1_root_m", (-arb(4) * s3 - sd1) / (arb(18) * D))]:
            if x2 <= r <= arb(1):
                cands.append((nm, r))

    best = (arb(0), arb(0), "0")
    for nm, cv in cands:
        diff = abs(f_dodec12_arb(cv, rho) - f_cnt_arb(cv))
        if diff > best[0]:
            best = (diff, cv, nm)

    # Cross-check against 4001-point uniform scan
    scan_best = arb(0)
    for k in range(-2000, 2001):
        ca = arb(k) / arb(2000)
        d = abs(f_dodec12_arb(ca, rho) - f_cnt_arb(ca))
        if d > scan_best:
            scan_best = d
    assert best[0] >= scan_best - arb("1e-12")
    assert float(abs(best[0] - scan_best).upper()) < 1e-5
    return best


def bisect_crossing(fn, lo_f, hi_f):
    """Find root of fn(x) = 0 on [lo_f, hi_f] (assuming opposite signs) to < 1e-25."""
    lo, hi = arb(str(lo_f)), arb(str(hi_f))
    f_lo = fn(lo)
    f_hi = fn(hi)
    assert (f_lo < arb(0) and f_hi > arb(0)) or (f_lo > arb(0) and f_hi < arb(0))
    for _ in range(150):
        mid = (lo + hi) / arb(2)
        f_mid = fn(mid)
        if (f_mid < arb(0)) == (f_lo < arb(0)):
            lo, f_lo = mid, f_mid
        else:
            hi, f_hi = mid, f_mid
        if float(abs(hi - lo).upper()) < 1e-25:
            break
    return (lo + hi) / arb(2)


def main():
    c = sp.Symbol("c", real=True)
    rho_sym = sp.Symbol("rho", positive=True)
    s3 = sp.sqrt(3)
    fcnt = f_cnt_sym(c)

    # 1. Basal (0001) orientation (universal for ANY uniform prism cross-section!)
    f_basal = (1 - c) / 2
    diff_basal = sp.simplify(f_basal - fcnt)
    assert sp.simplify(diff_basal - c * (1 - c ** 2) / 4) == 0
    crit_b = sp.solve(sp.diff(diff_basal, c), c)
    assert sp.simplify(crit_b[0] + 1 / s3) == 0
    assert sp.simplify(crit_b[1] - 1 / s3) == 0
    max_diff_b = sp.simplify(diff_basal.subs(c, 1 / s3))
    assert sp.simplify(max_diff_b - 1 / (6 * s3)) == 0

    # 2. General 12-sided dodecagonal prism (sqrt(3)/2 <= rho <= 2/sqrt(3))
    A_full, x2_sym, x3_sym, f1_sym, f2_sym, f3_sym = f_dodec12_sym(c, rho_sym)
    D_sym = 4 * rho_sym - s3 * (1 + rho_sym ** 2)
    assert sp.simplify(A_full - 6 * D_sym) == 0
    assert sp.simplify(f1_sym - (1 - c) * (4 * rho_sym - s3 * (1 + c)) / (6 * D_sym)) == 0
    assert sp.simplify(f2_sym - (sp.Rational(1, 3) + s3 * (c ** 2 - 4 * c + 1) / (18 * D_sym))) == 0
    assert sp.simplify(f3_sym - (sp.Rational(1, 2) - rho_sym * c / (3 * D_sym))) == 0
    # C0 and C1 continuity at x2 and x3, boundary values, and limiting reductions
    assert sp.simplify(f1_sym.subs(c, x2_sym) - f2_sym.subs(c, x2_sym)) == 0
    assert sp.simplify(f2_sym.subs(c, x3_sym) - f3_sym.subs(c, x3_sym)) == 0
    assert sp.simplify(sp.diff(f1_sym, c).subs(c, x2_sym) - sp.diff(f2_sym, c).subs(c, x2_sym)) == 0
    assert sp.simplify(sp.diff(f2_sym, c).subs(c, x3_sym) - sp.diff(f3_sym, c).subs(c, x3_sym)) == 0
    assert sp.simplify(f1_sym.subs(c, 1)) == 0
    assert sp.simplify(f3_sym.subs(c, 0) - sp.Rational(1, 2)) == 0
    # Pure 6-sided pI limit at rho = 2/sqrt(3) (x3=0, x2=1)
    assert sp.simplify(f2_sym.subs(rho_sym, 2 / s3) - (1 - c) * (3 - c) / 6) == 0
    # Pure 6-sided pII limit at rho = sqrt(3)/2 (x3=1/2, x2=1/2)
    assert sp.simplify(f1_sym.subs(rho_sym, s3 / 2) - sp.Rational(2, 3) * (1 - c) ** 2) == 0
    assert sp.simplify(f3_sym.subs(rho_sym, s3 / 2) - (sp.Rational(1, 2) - sp.Rational(2, 3) * c)) == 0

    # 3. Limiting 6-sided regular hexagonal prisms (rho >= 2/sqrt(3) or rho <= sqrt(3)/2)
    f_pI_pos, f_pI_neg = f_pI_hex6_sym(c)
    assert sp.simplify(f_pI_pos - (1 - c) * (3 - c) / 6) == 0
    assert sp.simplify(f_pI_neg - (1 - (1 + c) * (3 + c) / 6)) == 0
    assert sp.simplify(sp.diff(f_pI_pos, c).subs(c, 0) - sp.diff(f_pI_neg, c).subs(c, 0)) == 0
    assert sp.simplify(f_pI_pos + f_pI_neg.subs(c, -c) - 1) == 0

    f_pII_top, f_pII_mid, f_pII_bot = f_pII_hex6_sym(c)
    assert sp.simplify(f_pII_top - sp.Rational(2, 3) * (1 - c) ** 2) == 0
    assert sp.simplify(f_pII_mid - (sp.Rational(1, 2) - sp.Rational(2, 3) * c)) == 0
    assert sp.simplify(f_pII_bot - (1 - sp.Rational(2, 3) * (1 + c) ** 2)) == 0
    assert sp.simplify(sp.diff(f_pII_top, c).subs(c, sp.Rational(1, 2)) - sp.diff(f_pII_mid, c).subs(c, sp.Rational(1, 2))) == 0
    assert sp.simplify(f_pII_top + f_pII_bot.subs(c, -c) - 1) == 0

    c_pI_hex6_exact = (arb(2) + arb(13).sqrt()) / arb(9)
    d_pI_hex6_exact = f_pI_hex6_arb(c_pI_hex6_exact) - f_cnt_arb(c_pI_hex6_exact)
    c_pII_hex6_exact = arb(1) / arb(3)
    d_pII_hex6_exact = f_pII_hex6_arb(c_pII_hex6_exact) - f_cnt_arb(c_pII_hex6_exact)
    assert abs(d_pII_hex6_exact) > abs(f_pII_hex6_arb(arb(7) / arb(9)) - f_cnt_arb(arb(7) / arb(9)))

    # 4. Application to TIP4P/Ice (Espinosa, Vega & Sanz 2016, J. Phys. Chem. C 120, 8068-8075)
    #   gamma_b = 27.2(8), gamma_pI = 31.6(8), gamma_pII = 30.7(8), bar_gamma = 29.8(8) mJ/m^2
    # Both pI and pII side faces appear iff sqrt(3)/2 < gamma_pII / gamma_pI < 2/sqrt(3)
    #   i.e., 0.866025 < 0.971519 < 1.154701 (equivalently 30.7 < (2/sqrt(3))*31.6 = 36.489
    #   and 31.6 < (2/sqrt(3))*30.7 = 35.449 mJ/m^2). Therefore the equilibrium prism has 12 side faces!
    gb = arb("27.2")
    gp1 = arb("31.6")
    gp2 = arb("30.7")
    gbar = arb("29.8")
    unc = arb("0.8")
    s3a = arb(3).sqrt()
    lo_bound = s3a / arb(2)
    hi_bound = arb(2) / s3a
    rho_pI = gp2 / gp1
    rho_pII = gp1 / gp2
    assert lo_bound < rho_pI < hi_bound

    # Robustness across the entire +/- 0.8 mJ/m^2 uncertainty box:
    rho_min_box = (gp2 - unc) / (gp1 + unc)
    rho_max_box = (gp2 + unc) / (gp1 - unc)
    always_12_faces_in_box = bool(lo_bound < rho_min_box and rho_max_box < hi_bound)
    assert always_12_faces_in_box

    # Exact 12-sided Wulff volume vs isotropic sphere at orientation-averaged bar_gamma = 29.8 mJ/m^2
    A12_coef = arb(6) * (arb(4) * gp1 * gp2 - s3a * (gp1 ** 2 + gp2 ** 2))
    V_wulff_coef = arb(2) * gb * A12_coef
    V_sph_coef = (arb(4) * arb.pi() / arb(3)) * gbar ** 3
    wulff_to_iso_ratio = V_wulff_coef / V_sph_coef
    gamma_wulff_eff = (V_wulff_coef / (arb(4) * arb.pi() / arb(3))) ** (arb(1) / arb(3))
    # Geometric factor for regular 12-gon prism of unit apothem/half-height vs sphere of unit radius:
    geom_12_reg = arb(24) * (arb(2) - s3a) / (arb(4) * arb.pi() / arb(3))
    # Also compute pure 6-sided pI prism ratio strictly as a diagnostic comparison
    V_hex6_pI_coef = arb(4) * s3a * gb * gp1 ** 2
    hex6_pI_to_iso_diagnostic = V_hex6_pI_coef / V_sph_coef
    # Uncertainty sensitivity holding gbar=29.8 fixed and varying (gb, gp1, gp2) by +/-0.8 (worst-case corners)
    ratio_box = []
    for sb in (-1, 1):
        for s1 in (-1, 1):
            for s2 in (-1, 1):
                gb_c = gb + arb(sb) * unc
                gp1_c = gp1 + arb(s1) * unc
                gp2_c = gp2 + arb(s2) * unc
                Ac = arb(6) * (arb(4) * gp1_c * gp2_c - s3a * (gp1_c ** 2 + gp2_c ** 2))
                gb_avg_c = (gb_c + gp1_c + gp2_c) / arb(3)
                ratio_box.append((
                    float((arb(2) * gb_c * Ac / V_sph_coef).mid()),
                    float((arb(2) * gb_c * Ac / ((arb(4) * arb.pi() / arb(3)) * gb_avg_c ** 3)).mid()),
                ))
    wulff_ratio_box_fixed_gbar = [min(x[0] for x in ratio_box), max(x[0] for x in ratio_box)]
    wulff_ratio_box_self_avg = [min(x[1] for x in ratio_box), max(x[1] for x in ratio_box)]

    # Exact 12-sided max deviations |f_WB - f_CNT| for TIP4P/Ice
    max_pI_12, c_pI_12, seg_pI_12 = exact_max_diff_dodec12_arb(rho_pI)
    max_pII_12, c_pII_12, seg_pII_12 = exact_max_diff_dodec12_arb(rho_pII)
    deg = arb.pi() / arb(180)
    theta_pI_12_deg = c_pI_12.acos() / deg
    theta_pII_12_deg = c_pII_12.acos() / deg

    # Non-selective orientation switching (all three faces present on the 12-sided Wulff prism!)
    switching = []
    for dgs_int in [0, 5, 10, 15, 20, 25]:
        dgs = arb(dgs_int)
        cb = min(dgs / gb, arb(1))
        cp1 = min(dgs / gp1, arb(1))
        cp2 = min(dgs / gp2, arb(1))
        fb = (arb(1) - cb) / arb(2)
        fp1 = f_dodec12_arb(cp1, rho_pI)
        fp2 = f_dodec12_arb(cp2, rho_pII)
        fc_b = f_cnt_arb(cb)
        if dgs_int == 0:
            win = "tie"
        else:
            win = min([("basal", fb), ("pI", fp1), ("pII", fp2)], key=lambda kv: kv[1])[0]
        switching.append({
            "Delta_gamma_mJ_m2": dgs_int,
            "theta_basal_deg": arb_str(cb.acos() / deg, 10),
            "theta_pI_deg": arb_str(cp1.acos() / deg, 10),
            "theta_pII_deg": arb_str(cp2.acos() / deg, 10),
            "f_WB_basal": arb_str(fb, 12),
            "f_WB_pI": arb_str(fp1, 12),
            "f_WB_pII": arb_str(fp2, 12),
            "f_CNT_at_basal_angle": arb_str(fc_b, 12),
            "ratio_WB_basal_over_CNT": arb_str(fb / fc_b, 10) if float(fc_b) > 1e-12 else "0",
            "winner_nonselective": win,
        })

    # Exact non-selective switchover thresholds Delta_gamma (pII -> pI, then pI -> basal)
    dg_pII_to_pI = bisect_crossing(lambda d: f_dodec12_arb(d / gp1, rho_pI) - f_dodec12_arb(d / gp2, rho_pII), 15.0, 16.0)
    dg_pI_to_basal = bisect_crossing(lambda d: (arb(1) - d / gb) / arb(2) - f_dodec12_arb(d / gp1, rho_pI), 22.0, 23.5)

    # Exact critical selectivity eta* at Delta_gamma = 15 mJ/m^2 for basal to tie pII (winner) and pI
    dgs_15 = arb(15)
    fp1_15 = f_dodec12_arb(dgs_15 / gp1, rho_pI)
    fp2_15 = f_dodec12_arb(dgs_15 / gp2, rho_pII)
    eta_switch_pII = ((arb(1) - arb(2) * fp2_15) * gb) / dgs_15
    eta_switch_pI = ((arb(1) - arb(2) * fp1_15) * gb) / dgs_15

    # Angle table (primary: exact 12-sided TIP4P/Ice; hex6 columns retained for comparison)
    angle_table = []
    for deg_val in [15, 30, 45, 54.735610317, 60, 75, 90, 105, 120, 135, 150]:
        ca = (arb(str(deg_val)) * deg).cos()
        fb = (arb(1) - ca) / arb(2)
        fp1 = f_dodec12_arb(ca, rho_pI)
        fp2 = f_dodec12_arb(ca, rho_pII)
        fc = f_cnt_arb(ca)
        angle_table.append({
            "theta_deg": deg_val,
            "cos_theta": arb_str(ca, 16),
            "f_CNT": arb_str(fc, 16),
            "f_WB_basal": arb_str(fb, 16),
            "f_WB_pI_12": arb_str(fp1, 16),
            "f_WB_pII_12": arb_str(fp2, 16),
            "f_WB_pI_hex6": arb_str(f_pI_hex6_arb(ca), 16),
            "f_WB_pII_hex6": arb_str(f_pII_hex6_arb(ca), 16),
            "ratio_basal_to_CNT": arb_str(fb / fc, 12),
            "ratio_pI_12_to_CNT": arb_str(fp1 / fc, 12),
            "ratio_pII_12_to_CNT": arb_str(fp2 / fc, 12),
            "diff_basal_minus_CNT": arb_str(fb - fc, 14),
        })

    # Exact coupled Wulff-Winterbottom + localized active-site energy shift on basal face (universal for any prism)
    Rt, a_site, dcs = sp.symbols("R_t a_s dc_s", real=True)
    Phi_basal = -Rt ** 3 * (1 - c) + sp.Rational(3, 2) * Rt ** 2 * (1 - c)
    assert sp.simplify(Phi_basal.subs(Rt, 1) - (1 - c) / 2) == 0
    assert sp.simplify(sp.diff(Phi_basal, Rt).subs(Rt, 1)) == 0
    Phi_basal_site = -Rt ** 3 * (1 - c) + sp.Rational(3, 2) * Rt ** 2 * (1 - c) - sp.Rational(1, 2) * a_site * dcs
    assert sp.simplify(Phi_basal_site.subs(Rt, 1) - ((1 - c) / 2 - a_site * dcs / 2)) == 0

    D_pI = arb(4) * rho_pI - s3a * (arb(1) + rho_pI ** 2)
    D_pII = arb(4) * rho_pII - s3a * (arb(1) + rho_pII ** 2)

    out = {
        "theorem": "T2_wulff_winterbottom_ice_ih",
        "precision_dps": 80,
        "sympy_verified": {
            "f_WB_basal": "(1 - c)/2 (universal for any uniform prism cross-section)",
            "basal_minus_CNT": "c*(1 - c^2)/4",
            "max_abs_basal_minus_CNT_exact": "1/(6*sqrt(3))",
            "max_abs_basal_minus_CNT_arb": arb_str(arb(1) / (arb(6) * s3a), 20),
            "max_at_cos_theta": "+/- 1/sqrt(3) (54.7356 deg and 125.2644 deg)",
            "dodec12_existence_condition": "sqrt(3)/2 < gamma_pII/gamma_pI < 2/sqrt(3) (equivalently both < 2/sqrt(3) times the other)",
            "dodec12_area": "A_12(d1, d2) = 6*[4*d1*d2 - sqrt(3)*(d1^2 + d2^2)]",
            "dodec12_f_seg1_x2_to_1": "(1 - c)*(4*rho - sqrt(3)*(1 + c)) / (6*D(rho))",
            "dodec12_f_seg2_x3_to_x2": "1/3 + sqrt(3)*(c^2 - 4*c + 1) / (18*D(rho))",
            "dodec12_f_seg3_0_to_x3": "1/2 - rho*c / (3*D(rho))",
            "dodec12_duality": "f_WB_pI(c) = f_12(c; gamma_pII/gamma_pI), f_WB_pII(c) = f_12(c; gamma_pI/gamma_pII), f_12(-c)=1-f_12(c)",
            "hex6_limit_pI_c_ge_0": "(1 - c)*(3 - c)/6 (limit rho >= 2/sqrt(3))",
            "hex6_limit_pI_c_lt_0": "1 - (1 + c)*(3 + c)/6 (limit rho >= 2/sqrt(3))",
            "hex6_limit_max_abs_pI_minus_CNT_at_c": arb_str(c_pI_hex6_exact, 20),
            "hex6_limit_max_abs_pI_minus_CNT_arb": arb_str(abs(d_pI_hex6_exact), 20),
            "hex6_limit_pII_top": "(2/3)*(1 - c)^2 (1/2 <= c <= 1; limit rho <= sqrt(3)/2)",
            "hex6_limit_pII_mid": "1/2 - (2/3)*c (-1/2 <= c <= 1/2; limit rho <= sqrt(3)/2)",
            "hex6_limit_pII_bot": "1 - (2/3)*(1 + c)^2 (-1 <= c <= -1/2; limit rho <= sqrt(3)/2)",
            "hex6_limit_max_abs_pII_minus_CNT_at_c": "1/3",
            "hex6_limit_max_abs_pII_minus_CNT_arb": arb_str(abs(d_pII_hex6_exact), 20),
            "basal_active_site_shift": "-(1/2)*a_site*Delta_c_site (for covered site, R_tilde=1 unchanged)",
        },
        "espinosa2016_tip4p_ice": {
            "gamma_basal_mJ_m2": 27.2,
            "gamma_pI_mJ_m2": 31.6,
            "gamma_pII_mJ_m2": 30.7,
            "gamma_avg_mJ_m2": 29.8,
            "uncertainty_mJ_m2": 0.8,
            "pII_over_pI_ratio": arb_str(rho_pI, 12),
            "pI_over_pII_ratio": arb_str(rho_pII, 12),
            "dodec12_lower_bound_sqrt3_over_2": arb_str(lo_bound, 12),
            "dodec12_upper_bound_2_over_sqrt3": arb_str(hi_bound, 12),
            "pII_truncation_ceiling_mJ_m2": arb_str(hi_bound * gp1, 10),
            "pI_truncation_ceiling_mJ_m2": arb_str(hi_bound * gp2, 10),
            "pII_present_on_equilibrium_wulff_prism": bool(lo_bound < rho_pI < hi_bound),
            "side_face_count": 12,
            "always_12_faces_within_0p8_uncertainty_box": always_12_faces_in_box,
            "rho_range_in_0p8_box": [arb_str(rho_min_box, 8), arb_str(rho_max_box, 8)],
            "pI_breakpoints_x3_x2": [arb_str(arb(2) - s3a * rho_pI, 12), arb_str(s3a * rho_pI - arb(1), 12)],
            "pII_breakpoints_x3_x2": [arb_str(arb(2) - s3a * rho_pII, 12), arb_str(s3a * rho_pII - arb(1), 12)],
            "zero_c_slope_pI": arb_str(-rho_pI / (arb(3) * D_pI), 10),
            "zero_c_slope_pII": arb_str(-rho_pII / (arb(3) * D_pII), 10),
            "max_abs_pI_12_minus_CNT": arb_str(max_pI_12, 16),
            "max_abs_pI_12_at_c": arb_str(c_pI_12, 16),
            "max_abs_pI_12_at_theta_deg": [arb_str(theta_pI_12_deg, 8), arb_str(arb(180) - theta_pI_12_deg, 8)],
            "max_abs_pI_12_segment": seg_pI_12,
            "max_abs_pII_12_minus_CNT": arb_str(max_pII_12, 16),
            "max_abs_pII_12_at_c": arb_str(c_pII_12, 16),
            "max_abs_pII_12_at_theta_deg": [arb_str(theta_pII_12_deg, 8), arb_str(arb(180) - theta_pII_12_deg, 8)],
            "max_abs_pII_12_segment": seg_pII_12,
            "wulff_12_to_iso_sphere_barrier_ratio": arb_str(wulff_to_iso_ratio, 12),
            "regular_12gon_prism_to_sphere_geom_factor": arb_str(geom_12_reg, 12),
            "hex6_pI_only_diagnostic_ratio_wrong_if_pII_omitted": arb_str(hex6_pI_to_iso_diagnostic, 12),
            "gamma_wulff_eff_mJ_m2": arb_str(gamma_wulff_eff, 12),
            "wulff_ratio_0p8_corner_range_fixed_gbar": [round(x, 6) for x in wulff_ratio_box_fixed_gbar],
            "wulff_ratio_0p8_corner_range_self_avg": [round(x, 6) for x in wulff_ratio_box_self_avg],
            "nonselective_switch_pII_to_pI_mJ_m2": arb_str(dg_pII_to_pI, 10),
            "nonselective_switch_pI_to_basal_mJ_m2": arb_str(dg_pI_to_basal, 10),
            "selectivity_eta_switch_15_vs_pII": arb_str(eta_switch_pII, 12),
            "selectivity_eta_switch_15_vs_pI": arb_str(eta_switch_pI, 12),
        },
        "angle_table": angle_table,
        "orientation_switching_nonselective": switching,
        "crosscheck_inputs": {
            "max_basal_diff": float(arb(1) / (arb(6) * s3a)),
            "max_pI_12_diff": float(max_pI_12),
            "max_pII_12_diff": float(max_pII_12),
            "max_pI_hex6_diff": float(abs(d_pI_hex6_exact)),
            "max_pII_hex6_diff": float(abs(d_pII_hex6_exact)),
            "wulff_to_iso_ratio": float(wulff_to_iso_ratio),
            "eta_switch_15_vs_pII": float(eta_switch_pII),
            "eta_switch_15_vs_pI": float(eta_switch_pI),
        },
    }
    os.makedirs("data", exist_ok=True)
    with open("data/results_t2.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print("T2 PASS: written data/results_t2.json")
    print(f"  12-sided prism: 0.8660 < pII/pI={arb_str(rho_pI, 8)} < 1.1547 (pII < {arb_str(hi_bound*gp1, 6)} mJ/m^2)")
    print(f"  max |basal - CNT| = {arb_str(arb(1)/(arb(6)*s3a), 12)} at 54.736/125.264 deg")
    print(f"  max |pI_12 - CNT| = {arb_str(max_pI_12, 12)} at c={arb_str(c_pI_12, 10)} ({seg_pI_12})")
    print(f"  max |pII_12 - CNT|= {arb_str(max_pII_12, 12)} at c={arb_str(c_pII_12, 10)} ({seg_pII_12})")
    print(f"  TIP4P/Ice Wulff-12/iso = {arb_str(wulff_to_iso_ratio, 10)}, switch pII->pI={arb_str(dg_pII_to_pI, 6)}, pI->basal={arb_str(dg_pI_to_basal, 6)} mJ/m^2")
    print(f"  eta*(dg=15): vs pII={arb_str(eta_switch_pII, 8)}, vs pI={arb_str(eta_switch_pI, 8)}")


if __name__ == "__main__":
    main()
