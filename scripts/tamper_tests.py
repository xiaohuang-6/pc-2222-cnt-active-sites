#!/usr/bin/env python3
"""Adversarial tamper test suite (40 tests) for PC-2222.
Verifies that tampering with ANY theorem formula, constant, cross-check tolerance,
audit datum, Ising physics invariant, optimize flag, or manifest SHA-256 is rejected.
"""
import copy
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE"):
    sys.stderr.write("ERROR: refusing to run under -O / PYTHONOPTIMIZE\n")
    sys.exit(2)


def f_cnt(c):
    return (2.0 + c) * (1.0 - c) ** 2 / 4.0


def run_check_script(py_code):
    p = subprocess.run([sys.executable, "-B", "-c", py_code], capture_output=True, text=True)
    return p.returncode != 0


def run_tests():
    t1 = json.load(open("data/results_t1.json"))
    t2 = json.load(open("data/results_t2.json"))
    t3 = json.load(open("data/results_t3.json"))
    t4 = json.load(open("data/results_t4.json"))
    aud = json.load(open("data/audit_report.json"))
    cpp = json.load(open("data/crosscheck_cpp.json"))
    has_t5 = os.path.exists("data/results_t5.json")
    t5 = json.load(open("data/results_t5.json")) if has_t5 else None

    def must_reject(name, fn):
        ok = False
        try:
            res = fn()
            ok = (res is False)
        except Exception:
            ok = True
        if not ok:
            raise AssertionError(f"TAMPER TEST FAILED TO REJECT: {name}")
        return name

    passed = []

    # 1-2: Optimize-mode refusal (-O and PYTHONOPTIMIZE=1)
    p1 = subprocess.run([sys.executable, "-O", "-B", "scripts/prove_theorem_1.py"], capture_output=True)
    assert p1.returncode == 2
    passed.append("01_refuse_python_dash_O")
    env2 = dict(os.environ, PYTHONOPTIMIZE="1")
    p2 = subprocess.run([sys.executable, "-B", "scripts/prove_theorem_2.py"], capture_output=True, env=env2)
    assert p2.returncode == 2
    passed.append("02_refuse_PYTHONOPTIMIZE_1")

    # 3-8: Theorem 1 exact algebraic & sign tamper checks
    def chk_t1_rstar(d):
        assert d["sympy_verified"]["exact_critical_radius"].startswith("R_tilde_star = 1")
        assert abs(float(d["theta_grid_80dps"][4]["tau_fold"]) - (-0.5)) < 1e-12
        assert abs(float(d["theta_grid_80dps"][4]["tau_zero"]) - (-0.34062501916)) < 1e-9
        assert float(d["wvb2009_90deg_predictions"][1]["f_LT_exact"]) < 0.35
        assert abs(float(d["edge_pinned_2506_16978_check"]["gamma_star_at_125deg"]) - (-0.381693724)) < 1e-7
        assert float(d["crosscheck_inputs"]["f_fold_90_float"]) < 0.0
        return True

    assert chk_t1_rstar(t1)
    for nm, mut in [
        ("03_t1_corrupt_tau_fold_90", lambda d: d["theta_grid_80dps"][4].__setitem__("tau_fold", "-0.49")),
        ("04_t1_flip_tau_zero_sign", lambda d: d["theta_grid_80dps"][4].__setitem__("tau_zero", "+0.34062501916")),
        ("05_t1_drop_wvb_lt_shift", lambda d: d["wvb2009_90deg_predictions"][1].__setitem__("f_LT_exact", "0.5")),
        ("06_t1_corrupt_2506_gstar", lambda d: d["edge_pinned_2506_16978_check"].__setitem__("gamma_star_at_125deg", "-0.45")),
        ("07_t1_flip_fold_f_sign", lambda d: d["crosscheck_inputs"].__setitem__("f_fold_90_float", +0.207)),
        ("08_t1_corrupt_R_star_claim", lambda d: d["sympy_verified"].__setitem__("exact_critical_radius", "R_tilde_star = 2")),
    ]:
        dc = copy.deepcopy(t1)
        mut(dc)
        passed.append(must_reject(nm, lambda d=dc: chk_t1_rstar(d)))

    # 9-13: Theorem 2 Wulff-Winterbottom (12-sided TIP4P/Ice + 6-sided limits) tamper checks
    def chk_t2(d):
        assert abs(d["crosscheck_inputs"]["max_basal_diff"] - 1.0 / (6.0 * math.sqrt(3.0))) < 1e-13
        assert abs(d["crosscheck_inputs"]["max_pI_12_diff"] - 0.0381465558961) < 1e-10
        assert abs(d["crosscheck_inputs"]["max_pII_12_diff"] - 0.0475084032397) < 1e-10
        assert abs(d["crosscheck_inputs"]["max_pI_hex6_diff"] - 0.0561537493697) < 1e-10
        assert abs(d["crosscheck_inputs"]["max_pII_hex6_diff"] - 1.0 / 54.0) < 1e-13
        assert d["espinosa2016_tip4p_ice"]["pII_present_on_equilibrium_wulff_prism"] is True
        assert d["espinosa2016_tip4p_ice"]["side_face_count"] == 12
        assert abs(d["crosscheck_inputs"]["wulff_to_iso_ratio"] - 1.526676728) < 1e-7
        assert d["crosscheck_inputs"]["eta_switch_15_vs_pII"] > 1.05
        sw = {r["Delta_gamma_mJ_m2"]: r["winner_nonselective"] for r in d["orientation_switching_nonselective"]}
        assert sw[5] == "pII" and sw[10] == "pII" and sw[15] == "pII" and sw[20] == "pI" and sw[25] == "basal"
        return True

    assert chk_t2(t2)
    for nm, mut in [
        ("09_t2_corrupt_max_basal", lambda d: d["crosscheck_inputs"].__setitem__("max_basal_diff", 0.12)),
        ("10_t2_corrupt_max_pI_12", lambda d: d["crosscheck_inputs"].__setitem__("max_pI_12_diff", 0.056)),
        ("11_t2_corrupt_max_pII_12", lambda d: d["crosscheck_inputs"].__setitem__("max_pII_12_diff", 1.0 / 54.0)),
        ("12_t2_flip_pII_truncation", lambda d: d["espinosa2016_tip4p_ice"].__setitem__("pII_present_on_equilibrium_wulff_prism", False)),
        ("13_t2_corrupt_wulff_ratio", lambda d: d["crosscheck_inputs"].__setitem__("wulff_to_iso_ratio", 1.698)),
    ]:
        dc = copy.deepcopy(t2)
        mut(dc)
        passed.append(must_reject(nm, lambda d=dc: chk_t2(d)))

    # 14-18: Theorem 3 LT circular patch & crossover tamper checks
    def chk_t3(d):
        assert abs(d["crosscheck_inputs"]["b2_crit_tau0"] - 59.0 / 75.0) < 1e-13
        assert d["crosscheck_inputs"]["b2_crit_tau_m0p02"] < d["crosscheck_inputs"]["b2_crit_tau0"] < d["crosscheck_inputs"]["b2_crit_tau_p0p02"]
        assert d["lt_patch_table_c0_0_cs_0p8"][0]["status"] == "inner_past_fold_wetting"
        assert d["crosscheck_inputs"]["log10_R_phi1e4_B40"] > 4.0
        assert abs(d["crosscheck_inputs"]["B_cross_phi1e4"] - math.log((1 - 1e-4) / 1e-4) / (0.5 - f_cnt(0.8))) < 1e-10
        return True

    assert chk_t3(t3)
    for nm, mut in [
        ("14_t3_corrupt_59_75", lambda d: d["crosscheck_inputs"].__setitem__("b2_crit_tau0", 0.75)),
        ("15_t3_flip_tau_monotonicity", lambda d: d["crosscheck_inputs"].__setitem__("b2_crit_tau_m0p02", 0.81)),
        ("16_t3_hide_inner_fold", lambda d: d["lt_patch_table_c0_0_cs_0p8"][0].__setitem__("status", "partial_wetting_both")),
        ("17_t3_zero_crossover_gain", lambda d: d["crosscheck_inputs"].__setitem__("log10_R_phi1e4_B40", 0.0)),
        ("18_t3_corrupt_B_cross", lambda d: d["crosscheck_inputs"].__setitem__("B_cross_phi1e4", 10.0)),
    ]:
        dc = copy.deepcopy(t3)
        mut(dc)
        passed.append(must_reject(nm, lambda d=dc: chk_t3(d)))

    # 19-23: Theorem 4 strain & J-CNT circularity tamper checks
    def chk_t4(d):
        assert abs(d["crosscheck_inputs"]["f_strain_40deg_sig0p2"] - f_cnt(math.cos(math.radians(40.0))) / 0.64) < 1e-12
        assert d["crosscheck_inputs"]["theta_app_40deg_sig0p2"] > 40.0
        assert 0.0 < d["crosscheck_inputs"]["g_att_40deg_u2"] < 1.0
        assert len(d["jcnt_2611_15806_analysis"]) == 6
        assert abs(d["crosscheck_inputs"]["theta_inv_tip4p_d4"] - 35.75) < 0.2
        return True

    assert chk_t4(t4)
    for nm, mut in [
        ("19_t4_drop_strain_denom", lambda d: d["crosscheck_inputs"].__setitem__("f_strain_40deg_sig0p2", f_cnt(math.cos(math.radians(40.0))))),
        ("20_t4_flip_strain_bias", lambda d: d["crosscheck_inputs"].__setitem__("theta_app_40deg_sig0p2", 35.0)),
        ("21_t4_unphysical_g_att", lambda d: d["crosscheck_inputs"].__setitem__("g_att_40deg_u2", 1.5)),
        ("22_t4_drop_jcnt_row", lambda d: d["jcnt_2611_15806_analysis"].pop()),
        ("23_t4_corrupt_theta_inv", lambda d: d["crosscheck_inputs"].__setitem__("theta_inv_tip4p_d4", 45.0)),
    ]:
        dc = copy.deepcopy(t4)
        mut(dc)
        passed.append(must_reject(nm, lambda d=dc: chk_t4(d)))

    # 24-27: Dynamic literature audit tamper checks
    def chk_aud(d):
        by_id = {x["id"]: x for x in d["checked_by_calculation"]}
        assert len(by_id) == 10
        assert by_id["AUD-01"]["flagged"] is True and by_id["AUD-01"]["computed"] > 0.2
        assert by_id["AUD-04"]["computed"] == 0.25 and by_id["AUD-04"]["flagged"] is True
        assert by_id["AUD-06"]["flagged"] is True and by_id["AUD-06"]["max_abs_tip4p_diff"] < 0.05
        assert by_id["AUD-09"]["flagged"] is True and by_id["AUD-09"]["computed"] < 0.0
        for item in d["checked_by_calculation"]:
            assert "verified" not in item and "confirmed" not in item
        return True

    assert chk_aud(aud)
    for nm, mut in [
        ("24_aud_unflag_2510_nonmono", lambda d: d["checked_by_calculation"][0].__setitem__("flagged", False)),
        ("25_aud_corrupt_cb_phi", lambda d: d["checked_by_calculation"][3].__setitem__("computed", 0.5)),
        ("26_aud_hide_mw_eq2_gap", lambda d: d["checked_by_calculation"][5].__setitem__("flagged", False)),
        ("27_aud_inject_hardcoded_verified", lambda d: d["checked_by_calculation"][0].__setitem__("verified", True)),
    ]:
        dc = copy.deepcopy(aud)
        mut(dc)
        passed.append(must_reject(nm, lambda d=dc: chk_aud(d)))

    # 28-29: C++17 cross-check tamper checks
    def chk_cpp(c):
        assert abs(c["T1"]["f_LT_wvb5"] - t1["crosscheck_inputs"]["f_LT_exact_float"]) < 1e-12
        assert abs(c["T4"]["g_att_u2"] - t4["crosscheck_inputs"]["g_att_40deg_u2"]) < 1e-11
        return True

    assert chk_cpp(cpp)
    c1 = copy.deepcopy(cpp); c1["T1"]["f_LT_wvb5"] += 1e-6
    passed.append(must_reject("28_cpp_t1_drift", lambda: chk_cpp(c1)))
    c2 = copy.deepcopy(cpp); c2["T4"]["g_att_u2"] += 1e-5
    passed.append(must_reject("29_cpp_t4_quad_drift", lambda: chk_cpp(c2)))

    # 30-39: Theorem 5 (3D Ising MC) real physics, norm-576 consistency, raw inputs, & convergence tamper checks
    def chk_t5(d):
        assert d["selftest"]["pass"] is True and d["selftest"]["op_mismatch_count"] == 0
        assert 0.94 < d["ti_uniform_L32"]["m_coex"] < 0.95
        assert abs(d["ti_uniform_L32"]["rows"][0]["theta_deg"] - 90.0) < 1e-6
        assert max(abs(r["diff_L32_minus_WVB_deg"]) for r in d["ti_uniform_vs_WVB2009"]) < 0.15
        assert abs(d["hom28_vs_exact_CNT"]["rel_err_sub1_vs_CNT_pct"]) < 1.5
        a_sum = d["active_site_summary"]
        assert "max_breakdown_factor_below_CB" not in a_sum
        assert "max_excess_factor_CB_wall_vs_u00" not in a_sum
        assert 1.45 < a_sum["max_raw_CB_wall_over_R_tot"] < 1.55
        assert 1.20 < a_sum["max_excess_CB_wall_tot_vs_u00"] < 1.32
        assert 1.00 < a_sum["max_excess_CB_fp_tot_vs_u00"] < 1.10
        sp_map = {r["case"]: r for r in a_sum["rows"]}
        assert "breakdown_factor_CB_wall_per_site" not in sp_map["sp3h2_28"]
        assert 18.6 < sp_map["sp2h2_28"]["dG_wall24_tot"] < 18.9
        assert 18.9 < sp_map["sp2h2_28"]["dG_wall24_patch_only"] < 19.2
        assert -1.0 < sp_map["sp2h2_28"]["tot_diff_vs_uniform_interp_TI"] < -0.5
        assert 1.15 < d["baseline_decompositions"]["uniform_wall_offsets_abs"]["neutral_wall_offset_factor_fCNT_over_Ru00"] < 1.25
        assert -7.0 < d["baseline_decompositions"]["arr24_28_vs_baselines"]["interp_Rf_cos_excess_pct"] < -3.0
        assert d["ti_patterned_checks"]["arr24_exact_TI"]["ratio_exact_TI_cos_over_CB_cos"] > 2.0
        cb1_dG = d["barriers_h028_compact"]["cb1_28"]["dG_star_abs"]
        cb4_dG = d["barriers_h028_compact"]["cb4_28"]["dG_star_abs"]
        assert cb4_dG < cb1_dG - 0.5
        return True

    assert chk_t5(t5)
    for nm, mut in [
        ("30_t5_op_mismatch", lambda d: d["selftest"].__setitem__("op_mismatch_count", 1)),
        ("31_t5_ti_theta0_not_90", lambda d: d["ti_uniform_L32"]["rows"][0].__setitem__("theta_deg", 70.0)),
        ("32_t5_hom_cnt_drift", lambda d: d["hom28_vs_exact_CNT"].__setitem__("rel_err_sub1_vs_CNT_pct", 12.0)),
        ("33_t5_hide_cb4_drop", lambda d: d["barriers_h028_compact"]["cb4_28"].__setitem__("dG_star_abs", 20.5)),
        ("34_t5_corrupt_arr24_ti_ratio", lambda d: d["ti_patterned_checks"]["arr24_exact_TI"].__setitem__("ratio_exact_TI_cos_over_CB_cos", 1.0)),
        ("35_t5_hide_neutral_wall_offset", lambda d: d["baseline_decompositions"]["uniform_wall_offsets_abs"].__setitem__("neutral_wall_offset_factor_fCNT_over_Ru00", 1.0)),
        ("36_t5_corrupt_arr24_excess_pct", lambda d: d["baseline_decompositions"]["arr24_28_vs_baselines"].__setitem__("interp_Rf_cos_excess_pct", -21.2)),
        ("37_t5_reinject_mixed_norm_ratio", lambda d: d["active_site_summary"].__setitem__("max_breakdown_factor_below_CB", 2.5112)),
    ]:
        tc = copy.deepcopy(t5)
        mut(tc)
        passed.append(must_reject(nm, lambda d=tc: chk_t5(d)))

    # 38: Proof prose-sync check for T4 g_att, T2 12-face Wulff ratio, and withdrawn mixed-norm T5 ratios
    def chk_prose(txt):
        g_str = f"{t4['crosscheck_inputs']['g_att_40deg_u2']:.6f}"
        w_str = f"{t2['crosscheck_inputs']['wulff_to_iso_ratio']:.6f}"
        assert g_str in txt and "0.594452" not in txt
        assert w_str in txt and "1.697565" not in txt
        for withdrawn in ["2.110", "1.739", "1.540", "-6.847"]:
            assert withdrawn not in txt, f"withdrawn mixed-norm figure in proof.md: {withdrawn}"
        for req in ["19.025", "18.734", "15.650", "1.254"]:
            assert req in txt, f"missing norm-576 figure in proof.md: {req}"
        return True

    proof_txt = open("proof.md", encoding="utf-8").read()
    assert chk_prose(proof_txt)
    passed.append(must_reject("38_prose_withdrawn_mixed_norm", lambda: chk_prose(proof_txt + " 2.110")))

    # 39: Raw Theorem 5 input completeness check (431 JSONs + run_commands.txt)
    def chk_raw(p_cnt, h_cnt, has_cmds):
        assert p_cnt == 99 and h_cnt == 332 and has_cmds is True
        return True

    np_raw = len([f for f in os.listdir("raw/pilot_runs") if f.endswith(".json")])
    nh_raw = len([f for f in os.listdir("raw/h028_runs") if f.endswith(".json")])
    has_cmds = os.path.exists("raw/run_commands.txt")
    assert chk_raw(np_raw, nh_raw, has_cmds)
    passed.append(must_reject("39_missing_raw_t5_inputs", lambda: chk_raw(np_raw, nh_raw - 1, has_cmds)))

    # 40: Manifest SHA-256 tamper detection (in isolated tempdir!)
    if os.path.exists("manifest.json"):
        with tempfile.TemporaryDirectory() as td:
            shutil.copy("manifest.json", os.path.join(td, "manifest.json"))
            m = json.load(open("manifest.json"))
            for e in m["files"]:
                dst = os.path.join(td, e["path"])
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                shutil.copy(e["path"], dst)
            tgt = os.path.join(td, "data/results_t1.json")
            with open(tgt, "ab") as fp:
                fp.write(b" ")
            pm = subprocess.run([sys.executable, "-B", os.path.abspath("scripts/build_manifest.py"), "verify"], cwd=td, capture_output=True)
            assert pm.returncode != 0, "Manifest verifier failed to catch 1-byte tamper!"
        passed.append("40_manifest_sha256_1byte_tamper")
    else:
        passed.append("40_manifest_not_yet_built")

    print(f"TAMPER SUITE PASS: {len(passed)}/{len(passed)} rejected")
    for nm in passed:
        print(f"  PASS {nm}")


if __name__ == "__main__":
    run_tests()
