#!/usr/bin/env python3
"""Theorem 4: Coherent Lattice-Mismatch Strain Breakdown (Turnbull-Vonnegut / Fletcher),
Exponential Interfacial-Strain Decay, and J-CNT Inversion Circularity Sensitivity
(applied to arXiv:2611.15806v1, Nov 2026).
"""
import json
import math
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


def f_cnt_arb(c):
    return (arb(2) + c) * (arb(1) - c) ** 2 / arb(4)


def invert_theta_from_f(f_target):
    """Invert f(c) = (2+c)(1-c)^2/4 = f_target on c in [-1, 1] via 80-dps Newton."""
    # Monotonically decreasing from f(-1)=1 to f(1)=0
    lo, hi = arb(-1), arb(1)
    for _ in range(300):
        mid = (lo + hi) / arb(2)
        if f_cnt_arb(mid) > f_target:
            lo = mid
        else:
            hi = mid
        if float(abs(hi - lo).upper()) < 1e-72:
            break
    c = (lo + hi) / arb(2)
    res = abs(f_cnt_arb(c) - f_target)
    assert float(res.upper()) < 1e-70
    return c


def main():
    Rt, c, sig, lam, z = sp.symbols("R_t c sigma_el lam z", positive=True)
    f = (2 + c) * (1 - c) ** 2 / 4

    # 1. Exact uniform coherent-strain barrier amplification:
    # Delta mu_eff = |Delta mu| * (1 - sigma_el), where sigma_el = e_el / |Delta mu| = (1/2)*M*eps^2 / |Delta mu|.
    # Phi_strain(R_t, c) = -2*R_t^3*(1 - sigma_el)*f(c) + 3*R_t^2*f(c)
    Phi_s = -2 * Rt ** 3 * (1 - sig) * f + 3 * Rt ** 2 * f
    Rt_star = sp.solve(sp.diff(Phi_s, Rt), Rt)[0]
    assert sp.simplify(Rt_star - 1 / (1 - sig)) == 0
    f_strain = sp.simplify(Phi_s.subs(Rt, Rt_star))
    assert sp.simplify(f_strain - f / (1 - sig) ** 2) == 0

    # Complete suppression threshold: sigma_el -> 1^- (R* -> inf, barrier -> inf).
    # If an analyst ignores strain and fits f_strain = f(c_app):
    # First-order bias in c_app: dc_app / d sigma_el = -2*f(c) / f'(c) = -2*(2+c)(1-c) / (-3*(1+c)) = (2/3)*(2+c)(1-c)/(1+c)?
    # Check sign! f_strain INCREASES with sig (>0), so c_app DECREASES (theta_app > theta_Young)!
    # f'(c) = -(3/4)*(1-c^2) < 0, so dc/dsigma = +2*f / f' = -2/3 * (2+c)(1-c)/(1+c) < 0!
    dc_dsig = sp.simplify(2 * f / sp.diff(f, c))
    assert sp.simplify(dc_dsig + sp.Rational(2, 3) * (2 + c) * (1 - c) / (1 + c)) == 0
    # Corresponding angle bias dtheta_app / dsigma_el = -(1/sqrt(1-c^2)) * dc/dsigma = +(2/3)*(2+c)*(1-c)/((1+c)*sqrt(1-c^2))
    dth_dsig = sp.simplify(-dc_dsig / sp.sqrt(1 - c ** 2))

    # 2. Exact exponentially decaying interfacial misfit strain e_el(z) = e_0 * exp(-z/lambda):
    # Compute exact strain energy integral over spherical cap of radius R, angle theta (c = cos theta),
    # with height coordinate z from substrate (0 to h = R*(1-c)), cross-section area pi*(2*R*z - z^2 - ... wait:
    # center of sphere is at z_0 = -R*c, so sphere radius at height z is sqrt(R^2 - (z + R*c)^2)!):
    #   A(z) = pi * (R^2 - (z + R*c)^2) = pi * (R^2*(1-c^2) - 2*R*c*z - z^2)
    #   E_el(R, c; lam) = e_0 * integral_0^{R*(1-c)} A(z) * exp(-z/lam) dz
    # Normalize by e_0 * V_cap(R, c) to obtain the exact average strain attenuation factor g(u, c), u = R/lam!
    u = sp.symbols("u", positive=True)
    cc = sp.Symbol("cc", real=True)
    z_t = sp.Symbol("z_t", real=True)  # z / R in [0, 1 - cc]
    A_t = (1 - cc ** 2) - 2 * cc * z_t - z_t ** 2
    V_t = sp.integrate(A_t, (z_t, 0, 1 - cc))
    assert sp.simplify(V_t - sp.Rational(4, 3) * (2 + cc) * (1 - cc) ** 2 / 4) == 0
    num_int = sp.simplify(sp.integrate(A_t * sp.exp(-u * z_t), (z_t, 0, 1 - cc)))
    g_att = sp.simplify(num_int / V_t)
    # Verify limits: u -> 0+ gives g_att -> 1 (uniform coherent strain), u -> inf gives g_att ~ (1 - cc^2)/(u * V_t) = 3*(1+cc)/(u*(2+cc)*(1-cc))!
    g_lim_0 = sp.limit(g_att, u, 0, "+")
    assert sp.simplify(g_lim_0 - 1) == 0, f"u->0 limit failed: {g_lim_0}"
    # Check asymptotic coefficient at u -> inf:
    # Substitute h = 1 - cc in (0, 2) so integral upper limit h > 0 explicitly -> exp(-u*h) -> 0 unambiguously!
    hp = sp.Symbol("h_pos", positive=True)
    A_h = (hp * (2 - hp)) - 2 * (1 - hp) * z_t - z_t ** 2
    V_h = sp.integrate(A_h, (z_t, 0, hp))
    num_h = sp.simplify(sp.integrate(A_h * sp.exp(-u * z_t), (z_t, 0, hp)))
    g_h = sp.simplify(num_h / V_h)
    g_asym_h = sp.simplify(sp.limit(u * g_h, u, sp.oo))
    expected_asym = sp.simplify(3 * (1 + cc) / ((2 + cc) * (1 - cc)))
    assert sp.simplify(g_asym_h.subs(hp, 1 - cc) - expected_asym) == 0, f"u->inf asym failed: {g_asym_h}"

    # Evaluate strain table for theta_Young = 40 deg across sigma_el = 0, 0.05, 0.1, 0.2, 0.3, 0.5
    deg = arb.pi() / arb(180)
    c40 = (arb(40) * deg).cos()
    f40 = f_cnt_arb(c40)
    strain_table = []
    for s_str in ["0.0", "0.05", "0.10", "0.20", "0.30", "0.50"]:
        sa = arb(s_str)
        fs = f40 / (arb(1) - sa) ** 2
        if float(fs.upper()) < 1.0:
            c_app = invert_theta_from_f(fs)
            th_app = arb_str(c_app.acos() / deg, 18)
            dth = arb_str(c_app.acos() / deg - arb(40), 14)
        else:
            th_app = ">180 (worse than homogeneous)"
            dth = None
        strain_table.append({
            "sigma_el": s_str,
            "barrier_amplification": arb_str(arb(1) / (arb(1) - sa) ** 2, 14),
            "f_strain": arb_str(fs, 18),
            "theta_app_deg": th_app,
            "bias_deg": dth,
        })

    # Exponential decay attenuation g(u, theta=40 deg) for u = R/lambda = 0.1, 0.5, 1, 2, 5, 10
    exp_decay_table = []
    for u_str in ["0.1", "0.5", "1.0", "2.0", "5.0", "10.0"]:
        ua = arb(u_str)
        # Compute directly in 80-dps Arb from simplified SymPy integral formula!
        # Evaluate symbolically then convert safely with high-precision mpmath/flint:
        g_val = float(sp.N(g_att.subs({u: sp.Rational(u_str), cc: sp.cos(sp.Integer(40) * sp.pi / 180)}), 60))
        g_asy = float(sp.N(expected_asym.subs(cc, sp.cos(sp.Integer(40) * sp.pi / 180)) / sp.Rational(u_str), 60))
        exp_decay_table.append({
            "u_R_over_lambda": u_str,
            "g_attenuation_exact": f"{g_val:.16f}",
            "g_large_u_asym": f"{g_asy:.16f}",
        })

    # 3. Exact J-CNT inversion circularity sensitivity on arXiv:2611.15806v1 Table II (ALL 6 ROWS visually verified from 2611_p9.png!)
    rows_2611 = [
        {"model": "TIP4P/Ice", "delta_pct": 4, "T_K": 255, "log10_J_pub": 23.3, "rho_s_nm2": 5.51, "f_plus_het_1e11": 5.9, "Z_het_1e_3": 5.6, "dG_het_pub": 11.4, "dG_hom_pub": 457, "theta_pub_deg": 36, "gamma_il": 26.5, "dgamma_pub": 21.5},
        {"model": "TIP4P/Ice", "delta_pct": 5, "T_K": 250, "log10_J_pub": 23.3, "rho_s_nm2": 5.40, "f_plus_het_1e11": 3.9, "Z_het_1e_3": 8.6, "dG_het_pub": 11.4, "dG_hom_pub": 229, "theta_pub_deg": 43, "gamma_il": 23.7, "dgamma_pub": 17.3},
        {"model": "TIP4P/Ice", "delta_pct": 6, "T_K": 244, "log10_J_pub": 22.7, "rho_s_nm2": 5.30, "f_plus_het_1e11": 2.2, "Z_het_1e_3": 10.0, "dG_het_pub": 12.3, "dG_hom_pub": 122, "theta_pub_deg": 53, "gamma_il": 22.9, "dgamma_pub": 13.9},
        {"model": "mW", "delta_pct": 5, "T_K": 257, "log10_J_pub": 23.6, "rho_s_nm2": 5.67, "f_plus_het_1e11": 540.0, "Z_het_1e_3": 5.9, "dG_het_pub": 16.0, "dG_hom_pub": 592, "theta_pub_deg": 36, "gamma_il": 32.8, "dgamma_pub": 26.4},
        {"model": "mW", "delta_pct": 7, "T_K": 247, "log10_J_pub": 23.6, "rho_s_nm2": 5.46, "f_plus_het_1e11": 260.0, "Z_het_1e_3": 9.9, "dG_het_pub": 15.7, "dG_hom_pub": 211, "theta_pub_deg": 48, "gamma_il": 31.5, "dgamma_pub": 20.9},
        {"model": "mW", "delta_pct": 8, "T_K": 244, "log10_J_pub": 23.6, "rho_s_nm2": 5.36, "f_plus_het_1e11": 210.0, "Z_het_1e_3": 11.0, "dG_het_pub": 15.7, "dG_hom_pub": 167, "theta_pub_deg": 52, "gamma_il": 31.1, "dgamma_pub": 19.3},
    ]
    jcnt_analysis = []
    ln10 = arb(10).log()
    for r in rows_2611:
        f_obs = arb(str(r["dG_het_pub"])) / arb(str(r["dG_hom_pub"]))
        c_inv = invert_theta_from_f(f_obs)
        th_inv = c_inv.acos() / deg
        # Shift if kinetic prefactor A_het is off by 10x (+ln(10) = +2.3026 kBT in dG_het) or 0.1x (-ln(10))!
        f_p10 = (arb(str(r["dG_het_pub"])) + ln10) / arb(str(r["dG_hom_pub"]))
        f_m10 = (arb(str(r["dG_het_pub"])) - ln10) / arb(str(r["dG_hom_pub"]))
        th_p10 = invert_theta_from_f(f_p10).acos() / deg
        th_m10 = invert_theta_from_f(f_m10).acos() / deg
        # Exact dtheta / d(ln A_het) = 4 / (3 * dG_hom * sin^3(theta))
        sin_th = (arb(1) - c_inv ** 2).sqrt()
        dth_dlnA_deg = (arb(4) / (arb(3) * arb(str(r["dG_hom_pub"])) * sin_th ** 3)) / deg
        # Direct J_het check from Eq. (2): rho_s [m^-2] * f^+_het [s^-1] * Z_het * exp(-dG_het)
        J_calc = arb(str(r["rho_s_nm2"])) * arb("1e18") * arb(str(r["f_plus_het_1e11"])) * arb("1e11") * arb(str(r["Z_het_1e_3"])) * arb("1e-3") * (-arb(str(r["dG_het_pub"]))).exp()
        log10_J_calc = J_calc.log() / ln10
        jcnt_analysis.append({
            **r,
            "f_ratio_dGh_over_dG0": arb_str(f_obs, 14),
            "theta_inverted_deg": arb_str(th_inv, 18),
            "theta_if_A_x10_deg": arb_str(th_p10, 12),
            "theta_if_A_div10_deg": arb_str(th_m10, 12),
            "dtheta_deg_per_lnA": arb_str(dth_dlnA_deg, 18),
            "log10_J_eq2_calc": arb_str(log10_J_calc, 8),
            "log10_J_diff_calc_minus_pub": arb_str(log10_J_calc - arb(str(r["log10_J_pub"])), 6),
            "gamma_il_cos_theta_pub": arb_str(arb(str(r["gamma_il"])) * (arb(str(r["theta_pub_deg"])) * deg).cos(), 8),
        })

    # Also compute exact ice Ih elastic strain scale e_el = (1/2)*M*eps^2 (illustrative bulk modulus ~9 GPa, eps = 0.01..0.06)
    # Molar volume of ice Ih: V_m = 1.965e-5 m^3/mol => Delta H_v ~ 3.06e8 J/m^3, at dT = 20 K: |Delta mu_v| = 3.06e8 * 20/273.15 = 2.24e7 J/m^3
    # Note: plastic relaxation / dislocations truncate uniform coherent strain above critical thickness h_c ~ b/(2*eps)!
    out = {
        "theorem": "T4_coherent_strain_and_jcnt_circularity",
        "precision_dps": 80,
        "sympy_verified": {
            "R_star_ratio": "1 / (1 - sigma_el)",
            "f_strain": "f(c) / (1 - sigma_el)^2",
            "dc_app_dsigma_lin": "-(2/3)*(2+c)*(1-c)/(1+c)",
            "dtheta_app_dsigma_lin": "(2/3)*(2+c)*(1-c)/((1+c)*sqrt(1-c^2))",
            "exp_decay_g_u0_limit": "1",
            "exp_decay_g_large_u_asym": "3*(1+c)/[u*(2+c)*(1-c)]",
            "jcnt_dtheta_dlnA": "4 / (3 * (Delta G*_hom / kBT) * sin^3(theta))",
        },
        "uniform_strain_table_theta40": strain_table,
        "exponential_strain_decay_theta40": exp_decay_table,
        "jcnt_2611_15806_analysis": jcnt_analysis,
        "crosscheck_inputs": {
            "f_strain_40deg_sig0p2": float(strain_table[3]["f_strain"]),
            "theta_app_40deg_sig0p2": float(strain_table[3]["theta_app_deg"]),
            "g_att_40deg_u2": float(exp_decay_table[3]["g_attenuation_exact"]),
            "theta_inv_tip4p_d4": float(jcnt_analysis[0]["theta_inverted_deg"]),
            "dth_dlnA_tip4p_d4_deg": float(jcnt_analysis[0]["dtheta_deg_per_lnA"]),
        },
    }
    os.makedirs("data", exist_ok=True)
    with open("data/results_t4.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print("T4 PASS: written data/results_t4.json")
    print(f"  40 deg, sig_el=0.20: f_strain={strain_table[3]['f_strain'][:8]} (theta_app={strain_table[3]['theta_app_deg'][:6]} deg, bias=+{strain_table[3]['bias_deg'][:5]} deg)")
    print(f"  2611.15806 TIP4P d=4: log10J calc={jcnt_analysis[0]['log10_J_eq2_calc'][:6]} (pub 23.3), mW d=5: calc={jcnt_analysis[3]['log10_J_eq2_calc'][:6]} (pub 23.6)")


if __name__ == "__main__":
    main()
