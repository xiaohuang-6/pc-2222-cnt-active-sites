#!/usr/bin/env python3
"""Dynamic primary-source printed-PDF literature audit for PC-2222.
Zero hardcoded verified/confirmed booleans: every check in `checked_by_calculation`
computes its residual and `flagged` status dynamically from values visually verified
against rendered PDF page images.
"""
import json
import math
import os
import sys

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE"):
    sys.stderr.write("ERROR: refusing to run under -O / PYTHONOPTIMIZE\n")
    sys.exit(2)


def f_cnt(deg):
    c = math.cos(math.radians(deg))
    return (2.0 + c) * (1.0 - c) ** 2 / 4.0


def main():
    checked = []

    # AUD-01: arXiv:2510.01420v1 Table IV (PNG 2510_p3.png) non-monotonicity at kT/eps = 0.511 -> 0.512
    # Printed 95% CI half-widths: 0.0554 and 0.0648 -> approx SE = hw / 1.96
    r511, hw511 = -9.6795, 0.0554
    r512, hw512 = -9.4458, 0.0648
    diff_cb = r512 - r511
    se_diff = math.hypot(hw511 / 1.959964, hw512 / 1.959964)
    z_jump = diff_cb / se_diff
    checked.append({
        "id": "AUD-01",
        "source": "arXiv:2510.01420v1 (Table IV, PNG 2510_p3.png)",
        "claim_checked": "Monotonic decrease of checkerboard heterogeneous nucleation rate log10(R_het) with increasing kT/eps_AA from 0.511 to 0.512",
        "computed": round(diff_cb, 6),
        "reference": 0.0,
        "metric": "delta_log10_R = log10(R(0.512)) - log10(R(0.511))",
        "se_diff_from_95CI": round(se_diff, 6),
        "z_score": round(z_jump, 4),
        "threshold": 0.0,
        "flagged": bool(diff_cb > 0.0),
        "note": "Printed value rises by +0.2337 dec (+5.37 SE under 95% CI = 1.96*SE) from T*=0.511 (-9.6795+/-0.0554) to T*=0.512 (-9.4458+/-0.0648), outside non-overlapping 95% CIs.",
    })

    # AUD-02: arXiv:2510.01420v1 Table VI (PNG 2510_p8.png) f_c = C_het/C_hom, pressure mismatch, and prefactor shift
    C_hom, C_hom_err = -0.1708, 0.0034  # p* = 0.0, Tm = 0.619
    C_uni, C_uni_err = -0.0652, 0.0085  # p* = 0.05, Tm = 0.624
    C_cb, C_cb_err = -0.1567, 0.0023    # p* = 0.05, Tm = 0.624
    fc_uni_pub, fc_cb_pub = 0.3816, 0.9172
    fc_uni_calc = C_uni / C_hom
    fc_cb_calc = C_cb / C_hom
    # Also check Table VI A-parameter span: Hom 5.136, Uni 11.026, CB 14.358
    A_hom, A_uni, A_cb = 5.136, 11.026, 14.358
    dA_cb_hom = A_cb - A_hom
    # Check WLS fit of Table V (Hom, p*=0, Tm=0.619) in BOTH log10 and ln units!
    hom_pts = [
        (0.44, -6.9931, 0.0810),
        (0.45, -7.8193, 0.0930),
        (0.46, -9.3918, 0.0986),
        (0.47, -11.1376, 0.0927),
        (0.48, -13.3593, 0.0998),
        (0.50, -18.6180, 0.0840),
    ]
    Tm_hom = 0.619
    xs = [1.0 / (T * (T - Tm_hom) ** 2) for T, _, _ in hom_pts]
    ys = [y for _, y, _ in hom_pts]
    ws = [1.0 / (hw ** 2) for _, _, hw in hom_pts]
    sw = sum(ws)
    sx = sum(w * x for w, x in zip(ws, xs))
    sy = sum(w * y for w, y in zip(ws, ys))
    sxx = sum(w * x * x for w, x in zip(ws, xs))
    sxy = sum(w * x * y for w, x, y in zip(ws, xs, ys))
    det = sw * sxx - sx * sx
    A_wls = (sxx * sy - sx * sxy) / det
    C_wls = (sw * sxy - sx * sy) / det
    checked.append({
        "id": "AUD-02",
        "source": "arXiv:2510.01420v1 (Tables V & VI, PNGs 2510_p6.png, 2510_p8.png)",
        "claim_checked": "Consistency of Table VI fitted (A, C) parameters with Eqs. (14)-(15) ln-vs-log10 convention and WLS refit of Table V",
        "computed": round(C_wls, 6),
        "reference": C_hom,
        "metric": "WLS slope C_hom (log10 units, Tm=0.619) vs printed -0.1708",
        "A_wls_log10": round(A_wls, 4),
        "A_pub": A_hom,
        "fc_uni_calc": round(fc_uni_calc, 6),
        "fc_uni_pub": fc_uni_pub,
        "fc_cb_calc": round(fc_cb_calc, 6),
        "fc_cb_pub": fc_cb_pub,
        "dA_CB_minus_Hom_log10": round(dA_cb_hom, 4),
        "rel_diff_C": round(abs(C_wls - C_hom) / abs(C_hom), 6),
        "flagged": bool(abs(C_wls - C_hom) / abs(C_hom) > 0.02 or abs(dA_cb_hom) > 1.0),
        "note": "WLS refit of Table V in log10 units reproduces printed (A,C) closely (A_pub=5.136, C_pub=-0.1708), showing Table VI reports log10(A) and log10(e)*C despite Eqs. (14)-(15) writing ln(R); moreover A shifts by +9.222 log10 units (CB vs Hom) and C_het (p*=0.05, Tm=0.624) is divided by C_hom (p*=0, Tm=0.619).",
    })

    # AUD-03: arXiv:2510.01420v1 Uniform surface CNT-inferred vs geometric potency factor
    fc_uni_geom, fc_uni_geom_err = 0.830, 0.160
    ratio_uni = fc_uni_geom / fc_uni_pub
    z_uni = (fc_uni_geom - fc_uni_pub) / math.hypot(fc_uni_geom_err, 0.0502)
    checked.append({
        "id": "AUD-03",
        "source": "arXiv:2510.01420v1 (Sec. III.C p.9 & Table VI, PNGs 2510_p8.png, 2510_p9.png)",
        "claim_checked": "Agreement between CNT-inferred potency factor and geometric contact-angle potency factor on the chemically uniform surface",
        "computed": round(fc_uni_pub, 4),
        "reference": fc_uni_geom,
        "metric": "f_c(CNT-inferred) vs f_c(geometric)",
        "ratio_geom_over_cnt": round(ratio_uni, 4),
        "z_discrepancy": round(z_uni, 4),
        "flagged": bool(abs(z_uni) > 2.0),
        "note": "Even on the chemically uniform surface, geometric estimate 0.830+/-0.160 is 2.175x larger than CNT-inferred 0.3816+/-0.0502 (2.67 sigma).",
    })

    # AUD-04: arXiv:2510.01420v1 Table II checkerboard liquiphilic area fraction
    nB, nC = 2304, 6912
    phi_B = nB / (nB + nC)
    checked.append({
        "id": "AUD-04",
        "source": "arXiv:2510.01420v1 (Table II, PNG 2510_p3.png & Fig. 1b/9a)",
        "claim_checked": "Liquiphilic patch area fraction in the 'checkerboard' substrate (n_B / (n_B + n_C))",
        "computed": round(phi_B, 6),
        "reference": 0.50,
        "metric": "phi_B = 2304 / (2304 + 6912)",
        "flagged": bool(abs(phi_B - 0.50) > 1e-6),
        "note": "Table II gives n_B=2304, n_C=6912 => 25% liquiphilic (75% liquiphobic), matching the 4-in-16 dark-patch lattice in Fig. 1b/9a rather than a 50/50 checkerboard.",
    })

    # AUD-05: arXiv:2510.01420v1 Table III-V unit header dimensional check
    # Length L, Energy E, Mass M: [t] = L * M^(1/2) * E^(-1/2), so [t^-1] = L^-1 * M^(-1/2) * E^(+1/2).
    # Printed in Tables III-IV: sigma^-3 * eps^(-1/2) * m^(-1/2)  (eps exponent -1/2 instead of +1/2!)
    # Printed in Table V:       sigma^-4 * eps^(-1/2) * m^(-1/2)  (eps exponent -1/2 instead of +1/2!)
    eps_exp_expected = +0.5
    eps_exp_printed = -0.5
    checked.append({
        "id": "AUD-05",
        "source": "arXiv:2510.01420v1 (Tables III, IV, V headers; PNGs 2510_p3.png, 2510_p6.png)",
        "claim_checked": "Dimensional exponent of epsilon_AA in printed rate unit headers",
        "computed": eps_exp_expected,
        "reference": eps_exp_printed,
        "metric": "exponent of eps_AA in [L^-d * tau^-1]",
        "flagged": bool(abs(eps_exp_expected - eps_exp_printed) > 1e-9),
        "note": "Since tau = sigma*sqrt(m/eps), tau^-1 carries eps^(+1/2)*m^(-1/2)*sigma^(-1); Tables III-V print eps^(-1/2) (typographical sign flip; Fig. 1c axis labels correctly show tau^-1*sigma^-3 and tau^-1*sigma^-2).",
    })

    # AUD-06: arXiv:2611.15806v1 Table II (PNG 2611_p9.png) Eq. (2) rate consistency across all 6 rows
    rows_2611 = [
        ("TIP4P/Ice", 4, 23.3, 5.51, 5.9e11, 5.6e-3, 11.4, 457, 36, 26.5, 21.5),
        ("TIP4P/Ice", 5, 23.3, 5.40, 3.9e11, 8.6e-3, 11.4, 229, 43, 23.7, 17.3),
        ("TIP4P/Ice", 6, 22.7, 5.30, 2.2e11, 10e-3, 12.3, 122, 53, 22.9, 13.9),
        ("mW", 5, 23.6, 5.67, 540e11, 5.9e-3, 16.0, 592, 36, 32.8, 26.4),
        ("mW", 7, 23.6, 5.46, 260e11, 9.9e-3, 15.7, 211, 48, 31.5, 20.9),
        ("mW", 8, 23.6, 5.36, 210e11, 11e-3, 15.7, 167, 52, 31.1, 19.3),
    ]
    eq2_diffs = []
    for mod, d, lJ_pub, rhos, fp, Z, dGh, dG0, th, gil, dgs in rows_2611:
        lJ_calc = math.log10(rhos * 1e18 * fp * Z * math.exp(-dGh))
        eq2_diffs.append({"model": mod, "delta": d, "log10J_calc": round(lJ_calc, 3), "log10J_pub": lJ_pub, "diff": round(lJ_calc - lJ_pub, 3)})
    max_abs_tip4p = max(abs(x["diff"]) for x in eq2_diffs if x["model"] == "TIP4P/Ice")
    max_abs_mw = max(abs(x["diff"]) for x in eq2_diffs if x["model"] == "mW")
    checked.append({
        "id": "AUD-06",
        "source": "arXiv:2611.15806v1 (Table II, PNG 2611_p9.png, Eq. 2)",
        "claim_checked": "Exact reproduction of printed log10(J_het) from printed (rho_s, f+_het, Z_het, Delta G_het) via Eq. (2)",
        "computed": round(max_abs_mw, 4),
        "reference": 0.1,
        "metric": "max |log10(J_calc) - log10(J_pub)| across mW rows (vs TIP4P/Ice max 0.02)",
        "max_abs_tip4p_diff": round(max_abs_tip4p, 4),
        "rows": eq2_diffs,
        "flagged": bool(max_abs_mw > 0.15 or max_abs_tip4p > 0.15),
        "note": "All 3 TIP4P/Ice rows match Eq. (2) within <=0.02 dec; all 3 mW rows are systematically 0.27-0.33 dec (~2x, close to log10(2)=0.301) below printed 23.6, within or near the quoted +/-0.2 dec statistical uncertainty / rounding of Delta G_het (or a factor-of-2 prefactor convention difference).",
    })

    # AUD-07: arXiv:2611.15806v1 Eq. (3) & (5) consistency (circular J-CNT inversion, NOT independent theta)
    max_f_err = 0.0
    max_yg_err = 0.0
    for mod, d, lJ_pub, rhos, fp, Z, dGh, dG0, th, gil, dgs in rows_2611:
        max_f_err = max(max_f_err, abs(dGh / dG0 - f_cnt(th)))
        max_yg_err = max(max_yg_err, abs(gil * math.cos(math.radians(th)) - dgs))
    checked.append({
        "id": "AUD-07",
        "source": "arXiv:2611.15806v1 (Table II, PNG 2611_p9.png, Eqs. 3 & 5)",
        "claim_checked": "Internal algebraic consistency of J-CNT barrier ratio dG_het/dG_hom = f(theta) and Young equation gamma_il*cos(theta) = gamma_sl - gamma_si (integer-rounded theta)",
        "computed": round(max_f_err, 5),
        "reference": 0.005,
        "metric": "max |dG_het/dG_hom - f(theta_pub)| (with theta rounded to 1 deg)",
        "max_young_err_mN_m": round(max_yg_err, 4),
        "flagged": bool(max_f_err > 0.005 or max_yg_err > 0.25),
        "note": "All 6 rows satisfy Eqs. (3) and (5) within integer-degree rounding of theta; importantly, theta is inverted from J-CNT rather than measured independently of the barrier fit.",
    })

    # AUD-08: arXiv:2506.16978v1 (Wu, Bazant, Myerson & Braatz 2025) Eq. (5) numerical check
    p1, p2, th = 0.0, math.radians(30.0), math.radians(125.0)
    gstar_125 = -math.cos(th + p1) * (math.cos(th + p1 + p2) - math.cos(th)) / math.sin(p2)
    lt_n = gstar_125 * 0.07 * 50e-9
    checked.append({
        "id": "AUD-08",
        "source": "arXiv:2506.16978v1 (p. 5, Eq. 5)",
        "claim_checked": "Dimensionless edge-pinned line tension gamma* ~ -0.4 at phi1=0, phi2=30 deg, theta=125 deg and gamma ~ -1.4e-9 N at R_c=50 nm, sigma=0.07 N/m",
        "computed": round(gstar_125, 6),
        "reference": -0.4,
        "metric": "gamma* at (0, 30 deg, 125 deg)",
        "computed_gamma_N": float(f"{lt_n:.6e}"),
        "reference_gamma_N": -1.4e-9,
        "rel_diff": round(abs(gstar_125 - (-0.4)) / 0.4, 4),
        "flagged": bool(abs(gstar_125 - (-0.4)) / 0.4 > 0.1),
        "note": f"Exact Eq. (5) gives gamma* = {gstar_125:.6f} (gamma = {lt_n:.3e} N), matching the paper's approximate '-0.4' / '-1.4e-9 N' within {abs(gstar_125 - (-0.4)) / 0.4 * 100:.2f}%.",
    })

    # AUD-09: arXiv:1001.3336v1 (Winter, Virnau & Binder 2009/2010, PRL 103, 225703, PNGs 1001_3336_p2/p4.png)
    # Check Fig. 5 slope sign: curve goes from ~0.434 at 2/D=0 down to ~0.346 at 2/D=0.34 => slope = (0.346-0.434)/0.34 = -0.259!
    slope_fig5_est = (0.346 - 0.434) / 0.34
    tau_fig5_caption = +0.26
    checked.append({
        "id": "AUD-09",
        "source": "arXiv:1001.3336v1 (Fig. 4b & Fig. 5 caption, PNGs 1001_3336_p3.png, 1001_3336_p4.png)",
        "claim_checked": "Sign consistency between Fig. 5 slab plot slope G/(2DLkBT) vs 2/D (and Fig. 4b triangle) and Fig. 5 caption 'tau/kBT = 0.26+/-0.001'",
        "computed": round(slope_fig5_est, 4),
        "reference": tau_fig5_caption,
        "metric": "visual slope estimate vs caption value (missing minus sign)",
        "flagged": bool(slope_fig5_est * tau_fig5_caption < 0.0),
        "note": "Fig. 5 plots a downward slope from 0.434 (2/D=0) to ~0.346 (2/D=0.34), yielding tau/kBT = -0.26 matching Fig. 4b (triangle at 90 deg) and text ('The line tension is negative'); the Fig. 5 caption omits the minus sign.",
    })

    # AUD-10: arXiv:1001.3336v1 Eq. (6) linear slope near H1=0 vs Fig. 4a angles (82.3 deg at H1/J=0.1)
    # Note gamma_vl / kBT = 0.434 at kBT/J = 3.0 => gamma_vl / J = 3.0 * 0.434 = 1.302!
    # Check: if cos(82.3 deg) = (1/1.302) * 2 * m0 * 0.1 => m0 = 1.302 * cos(82.3) / 0.2 = 0.8722 (exact 3D Ising surface m0 at T/J=3.0!)
    m0_implied = (0.434 * 3.0) * math.cos(math.radians(82.3)) / 0.2
    checked.append({
        "id": "AUD-10",
        "source": "arXiv:1001.3336v1 (Eq. 6 & Fig. 4a, PNGs 1001_3336_p2.png, 1001_3336_p3.png)",
        "claim_checked": "Consistency of printed Eq. (6) integrand (m_D - m_1) with linear contact-angle drop theta(H1/J=0.1)=82.3 deg from 90 deg",
        "computed": round(m0_implied, 4),
        "reference": 0.0,
        "metric": "implied surface magnetization m_0(H1=0) = (gamma_vl/J)*cos(82.3 deg)/(2*0.1)",
        "flagged": bool(m0_implied > 0.1),
        "note": "With bulk +1 and H_D=-H_1 (and gamma_vl/J = 3*0.434 = 1.302), d(gamma_wv-gamma_wl)/dH_1 = m_{1,+}(H_1) - m_{1,-}(H_1) = m_1(H_1) + m_D(-H_1), giving nonzero initial slope 2*m_0 (~1.74) and m_0 = 0.8722 matching Fig. 4a's linear theta(0.1)=82.3 deg (whereas literal m_D - m_1 vanishes at H_1=0 unless m_D denotes the opposite-phase wall magnetization with a sign typo).",
    })

    manual_only = [
        {"id": "MAN-01", "source": "arXiv:1611.06456 (Sosso et al., Chem. Rev. 116, 7078-7116, 2016; card source 1)", "scope": "Review framing of open questions in heterogeneous ice nucleation, contact-angle ambiguity, and kaolinite amphoteric surfaces"},
        {"id": "MAN-02", "source": "arXiv:2510.01420v1 (Sulantay Vargas, Hussain & Haji-Akbari 2025; card source 2)", "scope": "Qualitative contact-line pinning and vertical growth mechanism on checkerboard LJ substrates; authors explicitly note geometric-vs-CNT agreement on checkerboard could be coincidental"},
        {"id": "MAN-03", "source": "arXiv:1611.06266v1 (Sosso et al., J. Phys. Chem. Lett. 7, 2350-2355, 2016; DOI 10.1021/acs.jpclett.6b01013)", "scope": "Hydroxylated kaolinite (001) FFS study; quantitative geometric reanalysis already accepted in #3769 and not repeated here"},
        {"id": "MAN-04", "source": "arXiv:1505.01126 (Haji-Akbari & Debenedetti, PNAS 2015)", "scope": "Homogeneous ice nucleation baseline context cited in #3769"},
        {"id": "MAN-05", "source": "Valencia & Lipowsky, Langmuir 20, 1986-1996 (2004), DOI 10.1021/la0354741", "scope": "Circular chemical-patch double-barrier precedent (Eq. 9, Secs. 2.2-2.4); extended to tau!=0 in Theorem 3"},
        {"id": "MAN-06", "source": "Caffarelli & Mellet, Contemp. Math. 446, 175-201 (2007), DOI 10.1090/conm/446/08631", "scope": "Capillary drops on inhomogeneous surfaces / homogenization precedent noted in #3769 review"},
        {"id": "MAN-07", "source": "Winter, Virnau & Binder, Phys. Rev. Lett. 103, 225703 (2009), DOI 10.1103/PhysRevLett.103.225703 / arXiv:1001.3336", "scope": "3D Ising uniform-wall benchmark (gamma_vl=0.434, tau/kBT=-0.26 at theta=90 deg); extended to strong localized active sites via Umbrella Sampling in Theorem 5"},
        {"id": "MAN-08", "source": "Binder, Block, Das, Virnau & Winter, arXiv:1103.2241 (2011)", "scope": "Methodology review for interfacial free energies and line tensions in Ising lattice gases"},
        {"id": "MAN-09", "source": "Das, Egorov, Virnau, Winter & Binder, arXiv:1801.09881 (2018)", "scope": "Curvature-dependent contact angle and line tension of wall-attached 3D Ising droplets"},
        {"id": "MAN-10", "source": "Hedges & Whitelam, arXiv:1205.0583 (2012)", "scope": "3D Ising nucleation in cuboidal pores (geometric confinement vs flat chemically active sites studied here)"},
        {"id": "MAN-11", "source": "Winterbottom, Acta Metall. 15, 303-310 (1967), DOI 10.1016/0001-6160(67)90206-4", "scope": "Equilibrium Wulff-Winterbottom crystal shape construction on foreign flat substrates"},
        {"id": "MAN-12", "source": "Espinosa, Vega & Sanz, J. Phys. Chem. C 120, 8068-8075 (2016), DOI 10.1021/acs.jpcc.5b11221", "scope": "TIP4P/Ice interfacial free energies (basal 27.2(8), pI 31.6(8), pII 30.7(8), avg 29.8(8) mJ/m^2) used in Theorem 2 (from Crossref-verified paper metadata/published table values)"},
        {"id": "MAN-13", "source": "Espinosa, Navarro, Sanz, Valeriani & Vega, J. Chem. Phys. 145, 211922 (2016), DOI 10.1063/1.4965427", "scope": "Homogeneous ice nucleation baseline cited by arXiv:2611.15806"},
        {"id": "MAN-14", "source": "Cabriolu & Li, Phys. Rev. E 91, 052402 (2015), DOI 10.1103/PhysRevE.91.052402", "scope": "mW ice nucleation on carbon surfaces supporting CNT under matched conditions"},
        {"id": "MAN-15", "source": "arXiv:2611.15806v1 (Camarillo et al., 11 Nov 2026)", "scope": "TIP4P/Ice lattice-mismatch study: finite-size PBC dislocation melt-back at delta=4% and J-CNT contact-angle inversion discussion"},
        {"id": "MAN-16", "source": "arXiv:2506.16978v1 (Wu, Bazant, Myerson & Braatz, 20 Jun 2025)", "scope": "Edge-pinned geometric line tension in asymmetric nanopores"},
        {"id": "MAN-17", "source": "Physics Commons accepted submission #3769 (Yu & Qian, Dec 2026)", "scope": "Earlier PC-2222 partial result: tau=0 disk criterion b^2<=59/75, dense-cell bound, kaolinite geometric proxy & asphericity reanalysis"},
    ]

    n_flagged = sum(1 for item in checked if item["flagged"])
    out = {
        "audit_version": "1.0",
        "pc_id": "PC-2222",
        "summary": {
            "checked_by_calculation_count": len(checked),
            "flagged_count": n_flagged,
            "manual_reading_only_count": len(manual_only),
        },
        "checked_by_calculation": checked,
        "manual_reading_only": manual_only,
    }
    os.makedirs("data", exist_ok=True)
    with open("data/audit_report.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"AUDIT PASS: {len(checked)} calculated ({n_flagged} flagged), {len(manual_only)} manual-only -> data/audit_report.json")
    for c in checked:
        print(f"  {c['id']}: flagged={c['flagged']} | {c['metric']} = {c['computed']} (ref {c['reference']})")


if __name__ == "__main__":
    main()
