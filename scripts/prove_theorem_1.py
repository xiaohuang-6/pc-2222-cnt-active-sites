#!/usr/bin/env python3
"""Theorem 1: Exact Line-Tension Generalized CNT, Modified Young Equation,
Fold/Zero-Barrier Breakdown, Finite-Drop Measurement Bias, and Edge-Pinned LT Audit.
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


def f_cnt_sym(c):
    return (2 + c) * (1 - c) ** 2 / 4


def f_cnt_arb(c):
    return (arb(2) + c) * (arb(1) - c) ** 2 / arb(4)


def arb_str(x, digits=25):
    return x.str(digits, radius=False)


def main():
    R, c, ci, tau = sp.symbols("R c c_i tau", real=True)
    # Dimensionless grand potential Phi(R, c; c_i, tau) = Delta G / Delta G*_hom
    # where Delta G*_hom = (4*pi/3)*gamma*(R*_hom)^2, R*_hom = 2*gamma/|Delta mu_vol|,
    # tau = line_tension / (gamma * R*_hom), c = cos(theta), c_i = cos(theta_inf).
    s = sp.sqrt(1 - c ** 2)
    f = f_cnt_sym(c)
    Phi = -2 * R ** 3 * f + sp.Rational(3, 2) * R ** 2 * (1 - c) - sp.Rational(3, 4) * R ** 2 * (1 - c ** 2) * ci + sp.Rational(3, 2) * tau * R * s

    # Check reduction at tau=0, c=ci
    Phi_cl = sp.simplify(Phi.subs({tau: 0, c: ci}) - (-2 * R ** 3 + 3 * R ** 2) * f_cnt_sym(ci))
    assert Phi_cl == 0, f"Classical limit mismatch: {Phi_cl}"

    # 1) Stationarity at FIXED VOLUME V = R^3 * f(c) gives the exact modified Young equation for ALL R!
    V_sym = sp.Symbol("V_t", positive=True)
    R_of_V = (V_sym / f) ** sp.Rational(1, 3)
    Phi_V = -2 * V_sym + sp.Rational(3, 2) * R_of_V ** 2 * (1 - c) - sp.Rational(3, 4) * R_of_V ** 2 * (1 - c ** 2) * ci + sp.Rational(3, 2) * tau * R_of_V * s
    dPhi_V_dc = sp.simplify(sp.diff(Phi_V, c))
    tau_V = sp.simplify(sp.solve(dPhi_V_dc, tau)[0].subs(V_sym, R ** 3 * f))
    R_pos = sp.Symbol("R_pos", positive=True)
    t_pos = sp.Symbol("t_pos", positive=True)
    # Bijective map c = (t - 1)/(t + 1) in (-1, 1) for t > 0 => 1 - c > 0, 1 + c > 0, 2 + c > 0!
    tau_V_check = sp.simplify(tau_V.subs({R: R_pos, c: (t_pos - 1) / (t_pos + 1)}) - (R_pos * s * (ci - c)).subs({c: (t_pos - 1) / (t_pos + 1)}))
    assert tau_V_check == 0, f"Fixed-V Mod Young mismatch: {tau_V_check}"

    # 2) Joint (R, c) saddle: dPhi/dc|_{R=1} gives tau = s*(ci - c) AND dPhi/dR = 0 gives R* == 1 identically!
    dPhi_dc = sp.simplify(sp.diff(Phi, c))
    mod_young_rhs = sp.simplify(sp.solve(dPhi_dc, tau)[0])
    assert sp.simplify(mod_young_rhs.subs(R, 1) - s * (ci - c)) == 0, f"Saddle Mod Young mismatch: {mod_young_rhs}"

    # Substitute tau = R * s * (ci - c) into dPhi/dR = 0 -> proves R* == 1 identically!
    dPhi_dR = sp.simplify(sp.diff(Phi, R))
    dPhi_dR_sub = sp.simplify(dPhi_dR.subs(tau, R * s * (ci - c)))
    dPhi_dR_expected = sp.simplify(-6 * R * (R - 1) * f)
    assert sp.simplify(dPhi_dR_sub - dPhi_dR_expected) == 0, f"R*=1 proof failed: {dPhi_dR_sub}"

    # Exact barrier ratio along saddle branch R*=1
    f_LT_expr = sp.simplify(Phi.subs({R: 1, tau: s * (ci - c)}))
    f_LT_expected = sp.simplify(f + sp.Rational(3, 4) * (1 - c ** 2) * (ci - c))
    assert sp.simplify(f_LT_expr - f_LT_expected) == 0, f"f_LT mismatch: {f_LT_expr}"

    # Derivative df_LT/dtau via chain rule (= 3/2 * sin(theta_inf) at tau=0, envelope theorem)
    tau_of_c = s * (ci - c)
    dtau_dc = sp.simplify(sp.diff(tau_of_c, c))
    df_dc = sp.simplify(sp.diff(f_LT_expr, c))
    df_dtau = sp.simplify(df_dc / dtau_dc)
    # Must equal (3/2) * sqrt(1 - c^2) EVERYWHERE along the saddle branch!
    assert sp.simplify(df_dtau - sp.Rational(3, 2) * s) == 0, f"Envelope theorem failed: {df_dtau}"

    # Exact second derivative d^2 f_LT / d tau^2 = -(3/2) * c / (1 + c*ci - 2*c^2)
    d2f_dtau2 = sp.simplify(sp.diff(df_dtau, c) / dtau_dc)
    d2f_dtau2_at0 = sp.simplify(d2f_dtau2.subs(c, ci))
    assert sp.simplify(d2f_dtau2_at0 - sp.Rational(3, 2) * ci / (1 - ci ** 2)) == 0

    # Fold bifurcation where dtau/dc = 0: 2*c^2 - ci*c - 1 = 0
    num_dtau = sp.simplify(sp.numer(sp.together(dtau_dc * s)))
    fold_roots = sp.solve(num_dtau, c)
    c_fold_expr = sp.simplify([r for r in fold_roots if float(r.subs(ci, 0)) > 0][0])
    assert sp.simplify(c_fold_expr - (ci + sp.sqrt(ci ** 2 + 8)) / 4) == 0

    # Also check Hessian determinant of Phi(R, c) at R=1, tau=s*(ci-c)
    H_RR = sp.simplify(sp.diff(Phi, R, 2).subs({R: 1, tau: s * (ci - c)}))
    H_Rc = sp.simplify(sp.diff(Phi, R, c).subs({R: 1, tau: s * (ci - c)}))
    H_cc = sp.simplify(sp.diff(Phi, c, 2).subs({R: 1, tau: s * (ci - c)}))
    # Since dPhi/dc = (3*R/(2*s))*[tau - R*s*(ci-c)], at saddle point H_Rc = -(3/2)*(ci - c)
    # Wait: compute explicitly:
    # Exact H_RR at R=1, tau=s*(ci-c): -12*f + 6*(f - (1/4)*(1-c^2)*(ci-c)) = -6*f - (3/2)*(1-c^2)*(ci-c)
    assert sp.simplify(H_RR + 6 * f + sp.Rational(3, 2) * (1 - c ** 2) * (ci - c)) == 0, f"H_RR={H_RR}"
    # Verify f_LT at ci=0 (90 deg) fold point c = 1/sqrt(2):
    tau_fold_90 = sp.simplify(tau_of_c.subs({ci: 0, c: c_fold_expr.subs(ci, 0)}))
    f_fold_90 = sp.simplify(f_LT_expr.subs({ci: 0, c: c_fold_expr.subs(ci, 0)}))
    assert tau_fold_90 == -sp.Rational(1, 2)
    # At ci=0, c=1/sqrt(2): f(c) = 1/2 - 3/(4*sqrt(2)) + 1/(8*sqrt(2)) = 1/2 - 5/(8*sqrt(2))
    # Check sign of f_fold_90!
    f_fold_90_val = float(f_fold_90)

    # Exact zero-barrier crossing f_LT(c_0; ci) = 0:
    # (2+c)(1-c)^2/4 + 3/4*(1-c^2)*(ci-c) = 0  => divide by (1-c)/4 > 0:
    # (2+c)(1-c) + 3*(1+c)*(ci-c) = 0  => -4*c^2 + (3*ci - 2)*c + (2 + 3*ci) = 0
    zero_poly = sp.simplify(sp.expand((2 + c) * (1 - c) + 3 * (1 + c) * (ci - c)))
    zero_roots = sp.solve(zero_poly, c)
    c_zero_expr = [r for r in zero_roots if float(r.subs(ci, 0)) > 0][0]

    # Verify finite-drop independent contact-angle bias:
    # If theta_drop is measured on a sessile nanodrop of base radius r_d = alpha * R*_hom,
    # then cos(theta_drop) = cos(theta_inf) - tau / alpha  (where alpha = r_d / R*_hom).
    # Naive CNT plugs theta_drop into f(cos(theta_drop))!
    # Compute exact first-order residual: f_LT - f(c_drop) at small tau!
    alpha = sp.symbols("alpha", positive=True)
    c_drop = ci - tau / alpha
    res_drop_series = sp.series(
        (f_cnt_sym(ci) + sp.Rational(3, 2) * s.subs(c, ci) * tau + sp.Rational(3, 4) * ci / (1 - ci ** 2) * tau ** 2) - f_cnt_sym(c_drop),
        tau, 0, 2
    ).removeO()
    res_drop_lin = sp.simplify(res_drop_series / tau)
    # Check: df/dc = -3/4 * sin^2(theta_inf), so f(ci - tau/alpha) = f(ci) + 3/(4*alpha)*sin^2(theta_inf)*tau
    # Thus f_LT - f(c_drop) = [3/2 * sin(theta_inf) - 3/(4*alpha)*sin^2(theta_inf)] * tau + O(tau^2)!
    expected_res_lin = sp.Rational(3, 2) * s.subs(c, ci) - sp.Rational(3, 4) * (1 - ci ** 2) / alpha
    assert sp.simplify(res_drop_lin - expected_res_lin) == 0, f"Finite drop bias mismatch: {res_drop_lin}"
    # Exact cancellation radius alpha_cancel = sin(theta_inf) / 2  (smaller than critical base radius sin(theta_inf)!)
    alpha_cancel = sp.simplify(sp.solve(res_drop_lin, alpha)[0])
    assert sp.simplify(alpha_cancel - s.subs(c, ci) / 2) == 0

    # Verify arXiv:2506.16978 (Wu, Bazant, Myerson & Braatz 2025) Eq. (5) edge-pinned line tension
    th, p1, p2 = sp.symbols("theta phi1 phi2", real=True)
    gamma_star_2506 = -sp.cos(th + p1) * (sp.cos(th + p1 + p2) - sp.cos(th)) / sp.sin(p2)
    # Evaluate with 80-dps Arb at phi1=0, phi2=30 deg, theta=125 deg
    pi_a = arb.pi()
    deg = pi_a / arb(180)
    th_a = arb(125) * deg
    p2_a = arb(30) * deg
    gstar_125 = -th_a.cos() * ((th_a + p2_a).cos() - th_a.cos()) / p2_a.sin()
    # Minimum over theta in (90, 165) deg for phi1=0, phi2=30 deg:
    best_th = None
    best_g = arb(10)
    for k in range(900, 1650):
        tk = arb(k) / arb(10) * deg
        gk = -tk.cos() * ((tk + p2_a).cos() - tk.cos()) / p2_a.sin()
        if gk < best_g:
            best_g = gk
            best_th = arb(k) / arb(10)
    # Check gamma = gstar * sigma * R_c at R_c = 50 nm, sigma = 0.07 N/m
    lt_2506_125 = gstar_125 * arb("0.07") * arb("50e-9")

    # 80-dps Arb numerical table across theta_inf = 30, 45, 60, 75, 90, 110, 130, 150 deg
    grid = []
    for deg_val in [30, 45, 60, 75, 90, 110, 130, 150]:
        ci_a = (arb(deg_val) * deg).cos()
        si_a = (arb(deg_val) * deg).sin()
        cf_a = (ci_a + (ci_a ** 2 + arb(8)).sqrt()) / arb(4)
        sf_a = (arb(1) - cf_a ** 2).sqrt()
        tf_a = sf_a * (ci_a - cf_a)
        ff_a = f_cnt_arb(cf_a) + arb(3) / arb(4) * (arb(1) - cf_a ** 2) * (ci_a - cf_a)
        # Zero barrier root: -4*c^2 + (3*ci - 4)*c + (2 + 3*ci) = 0
        b_coef = arb(3) * ci_a - arb(4)
        c_coef = arb(2) + arb(3) * ci_a
        c0_a = (b_coef + (b_coef ** 2 + arb(16) * c_coef).sqrt()) / arb(8)
        s0_a = (arb(1) - c0_a ** 2).sqrt()
        t0_a = s0_a * (ci_a - c0_a)
        # Check which happens first as tau goes negative from 0: zero barrier or fold!
        first_event = "zero_barrier" if (c0_a < cf_a and t0_a > tf_a) else "fold_bifurcation"
        # Wait: when c0_a < cf_a, as c increases from ci_a toward +1, we hit c0_a FIRST (zero barrier before fold)!
        # Check c0_a <= 1!
        valid_zero = (c0_a >= ci_a) and (c0_a <= arb(1)) and (t0_a < arb(0))
        if not valid_zero:
            first_event = "fold_bifurcation"
        # Verify Arb interval residual of zero_poly and f_LT at c0_a
        res_zero = abs(f_cnt_arb(c0_a) + arb(3) / arb(4) * (arb(1) - c0_a ** 2) * (ci_a - c0_a))
        assert float(res_zero.upper()) < 1e-75, f"Arb zero residual too large: {res_zero}"
        grid.append({
            "theta_inf_deg": deg_val,
            "cos_theta_inf": arb_str(ci_a, 20),
            "f_CNT": arb_str(f_cnt_arb(ci_a), 20),
            "df_dtau_lin": arb_str(arb(3) / arb(2) * si_a, 20),
            "c_fold": arb_str(cf_a, 20),
            "theta_fold_deg": arb_str(cf_a.acos() / deg, 16),
            "tau_fold": arb_str(tf_a, 20),
            "f_at_fold": arb_str(ff_a, 20),
            "c_zero": arb_str(c0_a, 20),
            "theta_zero_deg": arb_str(c0_a.acos() / deg, 16),
            "tau_zero": arb_str(t0_a, 20),
            "zero_arb_resid_upper": f"{float(res_zero.upper()):.3e}",
            "first_negative_tau_event": first_event,
        })

    # Verify Winter-Virnau-Binder (2009) 3D Ising theta=90 deg quantitative line-tension prediction
    # gamma_vl / kBT = 0.434, tau / kBT = -0.26 (arXiv:1001.3336 Fig. 4b & Fig. 5 slope)
    wvb_pred = []
    gamma_wvb = arb("0.434")
    tau_wvb = arb("-0.26")
    for R_star in [4, 5, 6, 8, 10, 15]:
        t_tilde = tau_wvb / (gamma_wvb * arb(R_star))
        # Exact solution of sqrt(1-c^2) * (-c) = t_tilde => c^2*(1-c^2) = t_tilde^2
        # Pick smaller root c^2 = (1 - sqrt(1 - 4*t_tilde^2))/2 (connected to c=0 at t_tilde=0)
        disc = arb(1) - arb(4) * t_tilde ** 2
        c_sol = ((arb(1) - disc.sqrt()) / arb(2)).sqrt()
        f_exact = f_cnt_arb(c_sol) - arb(3) / arb(4) * (arb(1) - c_sol ** 2) * c_sol
        f_lin = arb("0.5") + arb(3) / arb(2) * t_tilde
        # Residual check
        res_eq = abs(-c_sol * (arb(1) - c_sol ** 2).sqrt() - t_tilde)
        assert float(res_eq.upper()) < 1e-75
        wvb_pred.append({
            "R_star": R_star,
            "tau_tilde": arb_str(t_tilde, 16),
            "theta_star_deg": arb_str(c_sol.acos() / deg, 12),
            "f_CNT": "0.5",
            "f_LT_exact": arb_str(f_exact, 16),
            "f_LT_linear": arb_str(f_lin, 16),
            "rel_shift_pct": arb_str((f_exact - arb("0.5")) / arb("0.5") * arb(100), 10),
        })

    # Exact atmospheric ice-nucleation line-tension scaling with supercooling Delta T
    # R*_hom = 2*gamma_iw / (rho_s * Delta s_f * Delta T)
    # Using representative water/ice scales (explicitly labeled illustrative physical scales, not fitted pairs!):
    # gamma_iw = 0.0298 J/m^2 (Espinosa 2016 TIP4P/Ice avg), Delta H_v = rho_s*L_f = 3.07e8 J/m^3, T_m = 273.15 K
    # |tau| = 1e-11, 5e-11, 1e-10 N
    gamma_ice = arb("0.0298")
    dHv_ice = arb("3.07e8")
    Tm_ice = arb("273.15")
    atm_scaling = []
    for dT in [5, 10, 20, 30, 40]:
        R_nm = arb(2) * gamma_ice * Tm_ice / (dHv_ice * arb(dT)) * arb("1e9")
        row = {"DeltaT_K": dT, "R_star_nm": arb_str(R_nm, 10)}
        for label, tau_val in [("1e-11N", "1e-11"), ("5e-11N", "5e-11"), ("1e-10N", "1e-10")]:
            tt = arb(tau_val) / (gamma_ice * R_nm * arb("1e-9"))
            row[f"tau_tilde_{label}"] = arb_str(tt, 10)
            row[f"lin_shift_90deg_{label}"] = arb_str(arb(3) / arb(2) * tt, 10)
        atm_scaling.append(row)

    # Exact Arb verification of 90-deg fold point
    f_fold_90_arb = f_cnt_arb(arb(2).sqrt() / arb(2)) - arb(3) / arb(8) * (arb(2).sqrt() / arb(2))
    assert float(f_fold_90_arb.upper()) < 0.0, "At 90 deg, barrier hits zero BEFORE fold!"

    # Exact 80-dps rational/algebraic identities check list
    tau_tilde_2506 = arb_str(gstar_125, 20)
    out = {
        "theorem": "T1_line_tension_generalized_cnt",
        "precision_dps": 80,
        "sympy_verified": {
            "classical_limit_residual": "0",
            "modified_young_equation": "tau_tilde = R_tilde * sqrt(1 - c^2) * (c_inf - c)",
            "exact_critical_radius": "R_tilde_star = 1 (identically for all c_inf, tau_tilde)",
            "exact_barrier_ratio": "f_LT(c; c_inf) = (2+c)(1-c)^2/4 + (3/4)(1-c^2)(c_inf - c)",
            "envelope_theorem_df_dtau": "(3/2)*sqrt(1 - c^2) = (3/2)*sin(theta_star)",
            "second_deriv_at_zero": "+(3/2)*c_inf/(1 - c_inf^2)",
            "fold_locus": "c_fold = (c_inf + sqrt(c_inf^2 + 8))/4",
            "zero_barrier_locus": "4*c^2 - (3*c_inf - 4)*c - (2 + 3*c_inf) = 0",
            "finite_drop_linear_residual": "(3/2*sin(theta_inf) - 3/(4*alpha)*sin^2(theta_inf))*tau_tilde",
            "finite_drop_cancellation_alpha": "sin(theta_inf)/2",
            "tau_fold_at_90deg": "-1/2",
            "f_at_fold_90deg_exact": str(f_fold_90),
            "f_at_fold_90deg_arb": arb_str(f_fold_90_arb, 20),
            "note_90deg": "At theta_inf=90 deg, f_LT hits 0 at tau_zero before fold at tau=-1/2 (negative f at fold).",
        },
        "theta_grid_80dps": grid,
        "wvb2009_90deg_predictions": wvb_pred,
        "atmospheric_ice_scaling_illustrative": atm_scaling,
        "edge_pinned_2506_16978_check": {
            "formula": "gamma* = -cos(theta+phi1)*[cos(theta+phi1+phi2)-cos(theta)]/sin(phi2)",
            "phi1_deg": 0,
            "phi2_deg": 30,
            "theta_eval_deg": 125,
            "gamma_star_at_125deg": tau_tilde_2506,
            "gamma_N_at_Rc50nm_sigma0p07": arb_str(lt_2506_125, 16),
            "scan_min_theta_deg": arb_str(best_th, 8),
            "scan_min_gamma_star": arb_str(best_g, 16),
        },
        "crosscheck_inputs": {
            "theta_inf_deg": 90,
            "R_star": 5,
            "gamma_wvb": 0.434,
            "tau_wvb": -0.26,
            "f_LT_exact_float": float(wvb_pred[1]["f_LT_exact"]),
            "tau_fold_90_float": -0.5,
            "f_fold_90_float": f_fold_90_val,
            "gstar_2506_125_float": float(gstar_125),
        },
    }
    os.makedirs("data", exist_ok=True)
    with open("data/results_t1.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print("T1 PASS: written data/results_t1.json")
    print(f"  90 deg: tau_zero={grid[4]['tau_zero'][:12]}, tau_fold=-0.5, f_fold={f_fold_90_val:.6f}")
    print(f"  WVB R*=5: tau_tilde={wvb_pred[1]['tau_tilde'][:10]}, f_LT={wvb_pred[1]['f_LT_exact'][:10]} ({wvb_pred[1]['rel_shift_pct'][:8]}%)")
    print(f"  2506.16978 (0,30,125): gamma*={tau_tilde_2506[:12]}, gamma={arb_str(lt_2506_125, 10)} N")


if __name__ == "__main__":
    main()
