#!/usr/bin/env python3
"""Build compact, reproducible, self-contained data/results_t5.json for Theorem 5
from our Slurm 3D Simple-Cubic Ising Monte Carlo runs (TI + Umbrella Sampling).
"""
import glob
import json
import math
import os
import sys

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE"):
    sys.stderr.write("ERROR: refusing to run under -O / PYTHONOPTIMIZE\n")
    sys.exit(2)

import numpy as np

# Reuse WHAM/TI functions from scripts/analyze_ising.py
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze_ising import GAMMA_VL_HP, extract_barrier, f_cnt, integrate_ti


def load_ti_parts(run_dir, prefix):
    parts = sorted(glob.glob(os.path.join(run_dir, f"{prefix}_p*.json")))
    d0 = json.load(open(parts[0]))
    m_coex, m_coex_se = 0.0, 0.0
    rows = []
    for pf in parts:
        dj = json.load(open(pf))
        if dj.get("m_coex", 0.0) > 0.0:
            m_coex = dj["m_coex"]
            m_coex_se = dj["m_coex_se"]
        rows.extend(dj["rows"])
    return {
        "L": d0["L"], "D": d0["D"], "T_over_J": d0["T_over_J"],
        "pattern": d0["pattern"], "m_coex": m_coex, "m_coex_se": m_coex_se,
        "rows": rows,
    }


def get_F1(run_dir, pref):
    j = json.load(open(os.path.join(run_dir, f"{pref}_w0.json")))
    norm = j["L"] * j["L"] * j["D"] if j["op_mode"] == 0 else (j["L"] * j["L"] if j["op_mode"] == 1 else 1.0)
    cnt = j["hist_all"][1]
    return -math.log(cnt / (j["n_all_samples"] * norm))


def get_F1_poisson_se(run_dir, pref):
    j = json.load(open(os.path.join(run_dir, f"{pref}_w0.json")))
    return 1.0 / math.sqrt(j["hist_all"][1])


def f_lt_exact(ci, tau_tilde):
    """Exact Theorem 1 line-tension barrier ratio f_LT(c*; c_inf) at given tau_tilde."""
    c = ci
    for _ in range(80):
        s = math.sqrt(1.0 - c * c)
        g = s * (ci - c) - tau_tilde
        dg = (-c * (ci - c) - (1.0 - c * c)) / s
        step = g / dg
        c -= step
        if abs(step) < 1e-15:
            break
    return f_cnt(c) + 0.75 * (1.0 - c * c) * (ci - c)


def ratio_se(x, sx, y, sy):
    r = x / y
    return r, abs(r) * math.hypot(sx / x, sy / y)


def get_Fbasin_sp(b):
    cap = max(b["n_pre"] + 6, 15)
    vals = [-f for n, f in b["profile_full"] if n <= cap]
    mx = max(vals)
    return -(mx + math.log(sum(math.exp(v - mx) for v in vals)))


def compact_barrier(b, f1=None, f_basin=None):
    keep = {
        "label": b["label"],
        "n_windows": b["n_windows"],
        "n_range": b["n_range"],
        "max_overlap_rmse": b["max_overlap_rmse"],
        "anchor_note": b["anchor_note"],
        "n_pre": b["n_pre"],
        "F_pre": b["F_pre"],
        "n_star": b["n_star"],
        "dG_star_abs": b["dG_star_abs"],
        "dG_star_abs_se": b["dG_star_abs_se"],
        "dG_star_minus_pre": b["dG_star_minus_pre"],
        "dG_star_minus_pre_se": b["dG_star_minus_pre_se"],
        "n_blocks_used": b["n_blocks_used"],
        "shape_at_nstar": b["shape_at_nstar"],
        "meta": b["meta"],
    }
    if f1 is not None:
        keep["F_1"] = round(f1, 5)
        keep["dG_minus_F1"] = round(b["dG_star_abs"] - f1, 5)
    if f_basin is not None:
        keep["F_basin"] = round(f_basin, 5)
        keep["dG_basin"] = round(b["dG_star_abs"] - f_basin, 5)
    return keep


def logsumexp(a, b):
    m = max(a, b)
    return m + math.log(math.exp(a - m) + math.exp(b - m))


def main():
    base = sys.argv[1] if len(sys.argv) > 1 else os.path.abspath(os.path.join(os.path.dirname(__file__), "../raw"))
    pilot = os.path.join(base, "pilot_runs")
    h028 = os.path.join(base, "h028_runs")

    selftest = json.load(open(os.path.join(pilot, "selftest.json")))
    ti32 = integrate_ti(load_ti_parts(pilot, "ti32"))
    ti24 = integrate_ti(load_ti_parts(pilot, "ti24"))

    # Winter-Virnau-Binder (2009) Fig. 4a visually read reference points
    wvb_ref = {0.0: 90.0, 0.1: 82.3, 0.2: 74.6, 0.3: 66.6, 0.4: 58.2, 0.5: 49.1}
    ti_wvb_comp = []
    for r32 in ti32["rows"]:
        h = round(r32["H1_over_J"], 2)
        if h in wvb_ref:
            r24 = [x for x in ti24["rows"] if round(x["H1_over_J"], 2) == h][0]
            ti_wvb_comp.append({
                "H1_over_J": h,
                "theta_L32_deg": round(r32["theta_deg"], 3),
                "theta_L32_se_deg": r32["theta_se_deg"],
                "theta_L24_deg": round(r24["theta_deg"], 3),
                "theta_WVB2009_Fig4a_deg": wvb_ref[h],
                "diff_L32_minus_WVB_deg": round(r32["theta_deg"] - wvb_ref[h], 3),
            })

    # Exact patterned-wall TI checks
    ticb1_raw = load_ti_parts(pilot, "ticb1")
    ticb1_1 = [r for r in ticb1_raw["rows"] if abs(r["lambda"] - 1.0) < 1e-6][0]
    tiarr24_raw = load_ti_parts(pilot, "tiarr24")
    arr_rows = sorted(tiarr24_raw["rows"], key=lambda r: r["lambda"])
    phi_arr = 4.0 / 144.0
    Hmax_arr = 2.0
    int_arr = 0.0
    var_arr = 0.0
    for k in range(len(arr_rows) - 1):
        dl = arr_rows[k + 1]["lambda"] - arr_rows[k]["lambda"]
        w = 0.5 * dl * phi_arr * Hmax_arr
        dm0 = arr_rows[k]["ms_liq"] - arr_rows[k]["ms_vap"]
        dm1 = arr_rows[k + 1]["ms_liq"] - arr_rows[k + 1]["ms_vap"]
        int_arr += w * (dm0 + dm1)
    cos_arr = int_arr / (GAMMA_VL_HP * 3.0)
    theta_arr = math.degrees(math.acos(cos_arr))
    f_arr_exact = f_cnt(cos_arr)

    # Analyze H/J = 0.28 suite
    cases = [
        ("hom28", 13824, 1, 10),
        ("u00_28", 576, 5, 10),
        ("u00L32_28", 1024, 5, 10),
        ("u00n18_28", 576, 5, 10),
        ("u02_28", 576, 5, 10),
        ("cb1_28", 576, 5, 10),
        ("cb4_28", 576, 5, 10),
        ("arr12_28", 144, 5, 10),
        ("arr24_28", 576, 5, 10),
        ("sp1h2_28", 1.0, 5, 7),
        ("sp2h2_28", 1.0, 8, 10),
        ("sp2h4_28", 1.0, 14, 16),
        ("sp3h1_28", 1.0, 13, 15),
        ("sp3h2_28", 1.0, 16, 18),
    ]
    barriers_full = {}
    barriers_compact = {}
    for pref, norm, pre_max, min_pk in cases:
        ws = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(h028, f"{pref}_w*.json")))]
        b = extract_barrier(ws, norm, label=pref, pre_max_n=pre_max, min_peak_n=min_pk)
        w0 = ws[0]
        b["meta"] = {
            "L": w0["L"], "D": w0["D"], "T_over_J": w0["T_over_J"], "H_over_J": w0["H_over_J"],
            "pattern": w0["pattern"], "h_bg": w0["h_bg"], "h_site": w0["h_site"],
            "patch_w": w0["patch_w"], "period": w0["period"], "op_mode": w0["op_mode"],
            "use_18nbr": w0["use_18nbr"],
        }
        barriers_full[pref] = b
        if pref.startswith("sp"):
            fb = get_Fbasin_sp(b)
            barriers_compact[pref] = compact_barrier(b, f1=None, f_basin=fb)
        else:
            f1 = get_F1(h028, pref)
            barriers_compact[pref] = compact_barrier(b, f1=f1, f_basin=None)

    # Exact CNT check for hom28
    m_coex = ti32["m_coex"]
    beta_dmu = 2.0 * 0.28 * m_coex / 3.0
    dG_cnt_hom = (16.0 * math.pi / 3.0) * (GAMMA_VL_HP ** 3) / (beta_dmu ** 2)
    R_cnt_hom = 2.0 * GAMMA_VL_HP / beta_dmu
    n_cnt_hom = (4.0 * math.pi / 3.0) * (R_cnt_hom ** 3) * (1.0 + m_coex) / 2.0

    dG_hom_abs = barriers_compact["hom28"]["dG_star_abs"]
    sG_hom_abs = barriers_compact["hom28"]["dG_star_abs_se"]
    dG_hom_sub1 = barriers_compact["hom28"]["dG_minus_F1"]
    sF1_hom = get_F1_poisson_se(h028, "hom28")
    sG_hom_sub1 = math.hypot(sG_hom_abs, sF1_hom)
    dG_u00 = barriers_compact["u00_28"]["dG_star_abs"]
    sG_u00 = barriers_compact["u00_28"]["dG_star_abs_se"]
    dG_u02 = barriers_compact["u02_28"]["dG_star_abs"]
    sG_u02 = barriers_compact["u02_28"]["dG_star_abs_se"]
    dG_arr = barriers_compact["arr24_28"]["dG_star_abs"]
    sG_arr = barriers_compact["arr24_28"]["dG_star_abs_se"]
    dG_u00_s = barriers_compact["u00_28"]["dG_minus_F1"]
    dG_u02_s = barriers_compact["u02_28"]["dG_minus_F1"]
    dG_arr_s = barriers_compact["arr24_28"]["dG_minus_F1"]
    sG_u00_s = math.hypot(sG_u00, get_F1_poisson_se(h028, "u00_28"))
    sG_u02_s = math.hypot(sG_u02, get_F1_poisson_se(h028, "u02_28"))
    sG_arr_s = math.hypot(sG_arr, get_F1_poisson_se(h028, "arr24_28"))

    # Build direct active-site breakdown summary table
    ti_map = {round(r["H1_over_J"], 2): r for r in ti32["rows"]}
    summary_rows = []
    for pref in ["u00_28", "u00L32_28", "u00n18_28", "u02_28", "cb1_28", "cb4_28", "arr24_28", "arr12_28"]:
        c = barriers_compact[pref]
        m = c["meta"]
        row = {
            "case": pref, "n_star": c["n_star"],
            "dG_abs": c["dG_star_abs"], "dG_abs_se": c["dG_star_abs_se"],
            "dG_minus_F1": c["dG_minus_F1"],
            "R_abs_over_hom": round(c["dG_star_abs"] / dG_hom_abs, 4),
            "R_sub1_over_hom": round(c["dG_minus_F1"] / dG_hom_sub1, 4),
        }
        if pref.startswith("u0"):
            tr = ti_map[round(m["h_bg"], 2)]
            row["theta_indep_deg"] = round(tr["theta_deg"], 3)
            row["f_CNT_indep"] = round(tr["f_CNT_Young"], 4)
            # Implied line tension tau / kBT from R_sub1 - f_CNT = (3/2)*sin(theta)*tau/(gamma*R*)
            sin_th = math.sin(math.radians(tr["theta_deg"]))
            row["tau_eff_over_kBT_from_sub1"] = round((row["R_sub1_over_hom"] - tr["f_CNT_Young"]) / (1.5 * sin_th) * GAMMA_VL_HP * R_cnt_hom, 4)
        elif pref.startswith("cb"):
            row["theta_indep_deg"] = 90.0  # exact Z2 + translation symmetry!
            row["f_CNT_indep"] = 0.5
        elif pref.startswith("arr"):
            row["theta_indep_deg"] = round(theta_arr, 3)
            row["f_CNT_indep"] = round(f_arr_exact, 4)
            row["f_CB_capped"] = round(f_cnt(phi_arr), 4)
            row["ratio_R_abs_over_f_Young_exact"] = round(row["R_abs_over_hom"] / f_arr_exact, 4)
            if pref == "arr12_28":
                row["finite_size_flag"] = "periodic_image_bridging_above_n160"
        summary_rows.append(row)

    # Uniform-wall and Theorem-1 LT-corrected baseline decompositions (addressing uniform-wall offset cleanly)
    c_u00 = 0.0
    c_u02 = ti_map[0.2]["cos_theta"]
    th_u02 = ti_map[0.2]["theta_deg"]
    f_u00 = 0.5
    f_u02 = f_cnt(c_u02)
    R_u00_abs, sR_u00_abs = ratio_se(dG_u00, sG_u00, dG_hom_abs, sG_hom_abs)
    R_u02_abs, sR_u02_abs = ratio_se(dG_u02, sG_u02, dG_hom_abs, sG_hom_abs)
    R_arr_abs, sR_arr_abs = ratio_se(dG_arr, sG_arr, dG_hom_abs, sG_hom_abs)
    nw_off_abs, nw_off_abs_se = ratio_se(f_u00, 0.0, R_u00_abs, sR_u00_abs)
    u02_off_abs, u02_off_abs_se = ratio_se(f_u02, 0.0, R_u02_abs, sR_u02_abs)
    R_u00_sub1, sR_u00_sub1 = ratio_se(dG_u00_s, sG_u00_s, dG_hom_sub1, sG_hom_sub1)
    nw_off_sub1, nw_off_sub1_se = ratio_se(f_u00, 0.0, R_u00_sub1, sR_u00_sub1)

    # Linear interpolation of dG_abs / f_CNT (cancels dG_hom covariance completely!)
    q_u00, sq_u00 = dG_u00 / f_u00, sG_u00 / f_u00
    q_u02, sq_u02 = dG_u02 / f_u02, sG_u02 / f_u02
    w_arr_cos = (cos_arr - c_u00) / (c_u02 - c_u00)
    w_arr_th = (90.0 - theta_arr) / (90.0 - th_u02)
    dG_arr_base_cos = f_arr_exact * ((1.0 - w_arr_cos) * q_u00 + w_arr_cos * q_u02)
    sG_arr_base_cos = f_arr_exact * math.hypot((1.0 - w_arr_cos) * sq_u00, w_arr_cos * sq_u02)
    dG_arr_diff_cos = dG_arr - dG_arr_base_cos
    sG_arr_diff_cos = math.hypot(sG_arr, sG_arr_base_cos)
    dG_arr_base_th = f_arr_exact * ((1.0 - w_arr_th) * q_u00 + w_arr_th * q_u02)
    sG_arr_base_th = f_arr_exact * math.hypot((1.0 - w_arr_th) * sq_u00, w_arr_th * sq_u02)
    dG_arr_base_lin = (1.0 - w_arr_cos) * dG_u00 + w_arr_cos * dG_u02
    sG_arr_base_lin = math.hypot((1.0 - w_arr_cos) * sG_u00, w_arr_cos * sG_u02)

    # Theorem-1 LT-corrected CNT baselines (both F1-subtracted and absolute-barrier calibrations)
    tau_u00_sub1 = (dG_u00_s / dG_hom_sub1 - f_u00) / 1.5 * GAMMA_VL_HP * R_cnt_hom
    tau_u02_sub1 = (dG_u02_s / dG_hom_sub1 - f_u02) / (1.5 * math.sqrt(1.0 - c_u02 ** 2)) * GAMMA_VL_HP * R_cnt_hom
    tau_avg_sub1 = 0.5 * (tau_u00_sub1 + tau_u02_sub1)
    f_lt_arr_sub1 = f_lt_exact(cos_arr, tau_avg_sub1 / (GAMMA_VL_HP * R_cnt_hom))
    dG_lt_arr_sub1 = f_lt_arr_sub1 * dG_hom_sub1

    tau_u00_abs = (R_u00_abs - f_u00) / 1.5 * GAMMA_VL_HP * R_cnt_hom
    tau_u02_abs = (R_u02_abs - f_u02) / (1.5 * math.sqrt(1.0 - c_u02 ** 2)) * GAMMA_VL_HP * R_cnt_hom
    tau_avg_abs = 0.5 * (tau_u00_abs + tau_u02_abs)
    f_lt_arr_abs = f_lt_exact(cos_arr, tau_avg_abs / (GAMMA_VL_HP * R_cnt_hom))
    dG_lt_arr_abs = f_lt_arr_abs * dG_hom_abs
    f_lt_arr_abs_u00 = f_lt_exact(cos_arr, tau_u00_abs / (GAMMA_VL_HP * R_cnt_hom))
    dG_lt_arr_abs_u00 = f_lt_arr_abs_u00 * dG_hom_abs

    baseline_decompositions = {
        "uniform_wall_offsets_abs": {
            "u00_28_R_abs": round(R_u00_abs, 5),
            "u00_28_R_abs_se": round(sR_u00_abs, 5),
            "u00_28_R_over_f_CNT": round(R_u00_abs / f_u00, 5),
            "u00_28_R_over_f_CNT_se": round(sR_u00_abs / f_u00, 5),
            "u00_28_pct_below_CNT": round((R_u00_abs / f_u00 - 1.0) * 100.0, 2),
            "neutral_wall_offset_factor_fCNT_over_Ru00": round(nw_off_abs, 4),
            "neutral_wall_offset_factor_se": round(nw_off_abs_se, 4),
            "u02_28_R_abs": round(R_u02_abs, 5),
            "u02_28_R_abs_se": round(sR_u02_abs, 5),
            "u02_28_R_over_f_CNT": round(R_u02_abs / f_u02, 5),
            "u02_28_R_over_f_CNT_se": round(sR_u02_abs / f_u02, 5),
            "u02_28_pct_below_CNT": round((R_u02_abs / f_u02 - 1.0) * 100.0, 2),
            "u02_28_offset_factor_fCNT_over_Ru02": round(u02_off_abs, 4),
            "u02_28_offset_factor_se": round(u02_off_abs_se, 4),
            "neutral_wall_offset_sub1_fCNT_over_Ru00": round(nw_off_sub1, 4),
            "neutral_wall_offset_sub1_se": round(nw_off_sub1_se, 4),
        },
        "arr24_28_vs_baselines": {
            "raw_R_abs": round(R_arr_abs, 5),
            "raw_R_abs_se": round(sR_arr_abs, 5),
            "raw_pct_below_Young_CNT": round((R_arr_abs / f_arr_exact - 1.0) * 100.0, 2),
            "raw_pct_below_Young_CNT_se": round(sR_arr_abs / f_arr_exact * 100.0, 2),
            "interp_weight_cos_theta": round(w_arr_cos, 4),
            "interp_weight_theta": round(w_arr_th, 4),
            "interp_Rf_cos_dG_base": round(dG_arr_base_cos, 3),
            "interp_Rf_cos_dG_base_se": round(sG_arr_base_cos, 3),
            "interp_Rf_cos_excess_dG": round(dG_arr_diff_cos, 3),
            "interp_Rf_cos_excess_dG_se": round(sG_arr_diff_cos, 3),
            "interp_Rf_cos_excess_pct": round((dG_arr / dG_arr_base_cos - 1.0) * 100.0, 2),
            "interp_Rf_cos_excess_pct_se": round(sG_arr_diff_cos / dG_arr_base_cos * 100.0, 2),
            "interp_Rf_cos_z_score": round(dG_arr_diff_cos / sG_arr_diff_cos, 2),
            "interp_Rf_theta_dG_base": round(dG_arr_base_th, 3),
            "interp_Rf_theta_excess_pct": round((dG_arr / dG_arr_base_th - 1.0) * 100.0, 2),
            "interp_dG_cos_dG_base": round(dG_arr_base_lin, 3),
            "interp_dG_cos_excess_dG": round(dG_arr - dG_arr_base_lin, 3),
            "interp_dG_cos_excess_pct": round((dG_arr / dG_arr_base_lin - 1.0) * 100.0, 2),
            "lt_sub1_tau_avg_over_kBT": round(tau_avg_sub1, 4),
            "lt_sub1_f_LT": round(f_lt_arr_sub1, 5),
            "lt_sub1_R_obs": round(dG_arr_s / dG_hom_sub1, 5),
            "lt_sub1_excess_dG": round(dG_arr_s - dG_lt_arr_sub1, 3),
            "lt_sub1_excess_pct": round((dG_arr_s / dG_lt_arr_sub1 - 1.0) * 100.0, 2),
            "lt_abs_tau_avg_over_kBT": round(tau_avg_abs, 4),
            "lt_abs_f_LT": round(f_lt_arr_abs, 5),
            "lt_abs_excess_dG": round(dG_arr - dG_lt_arr_abs, 3),
            "lt_abs_excess_pct": round((R_arr_abs / f_lt_arr_abs - 1.0) * 100.0, 2),
            "lt_abs_u00_tau_over_kBT": round(tau_u00_abs, 4),
            "lt_abs_u00_f_LT": round(f_lt_arr_abs_u00, 5),
            "lt_abs_u00_excess_dG": round(dG_arr - dG_lt_arr_abs_u00, 3),
            "lt_abs_u00_excess_pct": round((R_arr_abs / f_lt_arr_abs_u00 - 1.0) * 100.0, 2),
        },
        "F1_poisson_se_note": {
            "hom28": round(get_F1_poisson_se(h028, "hom28"), 5),
            "u00_28": round(get_F1_poisson_se(h028, "u00_28"), 5),
            "u02_28": round(get_F1_poisson_se(h028, "u02_28"), 5),
            "arr24_28": round(get_F1_poisson_se(h028, "arr24_28"), 5),
        },
    }

    sp_summary = []
    ln576 = math.log(576.0)
    for pref in ["sp1h2_28", "sp2h2_28", "sp2h4_28", "sp3h1_28", "sp3h2_28"]:
        c = barriers_compact[pref]
        m = c["meta"]
        n_site = m["patch_w"] ** 2
        n_bg = 576 - n_site
        phi = n_site / 576.0
        f_cb_wall = f_cnt(phi)  # capped cos(theta_s) = 1.0
        dG_b = c["dG_basin"]
        sG_b = c["dG_star_abs_se"]
        dG_a = c["dG_star_abs"]
        # Consistent per-surface-site (norm=576) L=24 full-wall scale:
        # (1) active patch alone on norm=576 scale
        dG_w_patch = dG_b + ln576
        dG_w_patch_nb = dG_a + ln576
        # (2) full 24x24 wall including the (576 - w^2) neutral background sites at u00_28 rate
        ln_r_patch = -dG_w_patch
        ln_r_bg = math.log(n_bg / 576.0) - dG_u00
        ln_r_tot = logsumexp(ln_r_patch, ln_r_bg)
        dG_w_tot = -ln_r_tot
        p_site = math.exp(ln_r_patch - ln_r_tot)
        p_bg = math.exp(ln_r_bg - ln_r_tot)
        sG_w_tot = math.hypot(p_site * sG_b, p_bg * sG_u00)
        dG_w_tot_nb = -logsumexp(-dG_w_patch_nb, ln_r_bg)
        # Delta and rate enhancement vs u00_28 (d(dG_tot - dG_u00)/d(dG_u00) = p_bg - 1 = -p_site)
        dd_patch = dG_w_patch - dG_u00
        dd_patch_se = math.hypot(sG_b, sG_u00)
        dd_tot = dG_w_tot - dG_u00
        dd_tot_se = p_site * math.hypot(sG_b, sG_u00)
        sh = c["shape_at_nstar"]
        phi_fp = n_site / sh["base_area"] if sh and sh["base_area"] > 0 else 0.0
        f_cb_fp = f_cnt(min(1.0, phi_fp))
        f_y_exact = f_cnt(cos_arr / 4.0) if pref == "sp2h2_28" else None
        R_patch = dG_w_patch / dG_hom_abs
        R_tot = dG_w_tot / dG_hom_abs
        # Consistent norm=576 Cassie-Baxter excess factors after removing 1.1903x neutral-wall offset (dG_hom cancels!)
        ex_w_tot, ex_w_tot_se = ratio_se((f_cb_wall / f_u00) * dG_u00, (f_cb_wall / f_u00) * sG_u00, dG_w_tot, sG_w_tot)
        ex_fp_tot, ex_fp_tot_se = ratio_se((f_cb_fp / f_u00) * dG_u00, (f_cb_fp / f_u00) * sG_u00, dG_w_tot, sG_w_tot)
        ex_w_patch, ex_w_patch_se = ratio_se((f_cb_wall / f_u00) * dG_u00, (f_cb_wall / f_u00) * sG_u00, dG_w_patch, sG_b)
        ex_fp_patch, ex_fp_patch_se = ratio_se((f_cb_fp / f_u00) * dG_u00, (f_cb_fp / f_u00) * sG_u00, dG_w_patch, sG_b)
        sp_entry = {
            "case": pref,
            "patch_w": m["patch_w"], "H_site_over_J": m["h_site"],
            "phi_wall": round(phi, 6),
            "n_pre": c["n_pre"], "n_star": c["n_star"],
            "dG_basin_norm1_raw": round(dG_b, 4), "dG_basin_se": sG_b,
            "dG_abs_nobasin_norm1_raw": round(dG_a, 4), "F_basin": c["F_basin"],
            "dG_wall24_patch_only": round(dG_w_patch, 4),
            "dG_wall24_patch_nobasin": round(dG_w_patch_nb, 4),
            "dG_wall24_tot": round(dG_w_tot, 4),
            "dG_wall24_tot_se": round(sG_w_tot, 4),
            "dG_wall24_tot_nobasin": round(dG_w_tot_nb, 4),
            "p_site_frac_of_wall_rate": round(p_site, 4),
            "delta_patch_vs_u00": round(dd_patch, 4),
            "delta_patch_vs_u00_se": round(dd_patch_se, 4),
            "rate_enhancement_patch_vs_u00": round(math.exp(-dd_patch), 2),
            "delta_tot_vs_u00": round(dd_tot, 4),
            "delta_tot_vs_u00_se": round(dd_tot_se, 4),
            "rate_enhancement_tot_vs_u00": round(math.exp(-dd_tot), 2),
            "R_patch_norm576_over_hom": round(R_patch, 4),
            "R_tot_norm576_over_hom": round(R_tot, 4),
            "f_CB_wall": round(f_cb_wall, 4),
            "f_CB_footprint": round(f_cb_fp, 4),
            "f_Young_exact_TI": round(f_y_exact, 4) if f_y_exact is not None else None,
            "neutral_wall_offset_abs": round(nw_off_abs, 4),
            "raw_CB_wall_over_R_tot": round(f_cb_wall / R_tot, 4),
            "excess_CB_wall_tot_vs_u00": round(ex_w_tot, 4),
            "excess_CB_wall_tot_vs_u00_se": round(ex_w_tot_se, 4),
            "raw_CB_fp_over_R_tot": round(f_cb_fp / R_tot, 4),
            "excess_CB_fp_tot_vs_u00": round(ex_fp_tot, 4),
            "excess_CB_fp_tot_vs_u00_se": round(ex_fp_tot_se, 4),
            "raw_CB_wall_over_R_patch": round(f_cb_wall / R_patch, 4),
            "excess_CB_wall_patch_vs_u00": round(ex_w_patch, 4),
            "excess_CB_wall_patch_vs_u00_se": round(ex_w_patch_se, 4),
            "raw_CB_fp_over_R_patch": round(f_cb_fp / R_patch, 4),
            "excess_CB_fp_patch_vs_u00": round(ex_fp_patch, 4),
            "excess_CB_fp_patch_vs_u00_se": round(ex_fp_patch_se, 4),
            "site_frac_observed": round(sh["site_frac"], 4) if sh else None,
            "site_frac_expected_if_pinned": round(phi_fp, 4),
            "site_frac_ratio_obs_over_pinned": round(sh["site_frac"] / phi_fp, 4) if (sh and phi_fp > 0) else None,
            "height_max": round(sh["height_max"], 3) if sh else None,
            "base_area": round(sh["base_area"], 2) if sh else None,
        }
        if pref == "sp2h2_28":
            c_sp2 = cos_arr / 4.0
            w_sp2 = (c_sp2 - c_u00) / (c_u02 - c_u00)
            dG_sp2_base = f_y_exact * ((1.0 - w_sp2) * q_u00 + w_sp2 * q_u02)
            sG_sp2_base = f_y_exact * math.hypot((1.0 - w_sp2) * sq_u00, w_sp2 * sq_u02)
            dG_sp2_lt = f_lt_exact(c_sp2, tau_avg_abs / (GAMMA_VL_HP * R_cnt_hom)) * dG_hom_abs
            r_pt, r_pt_se = ratio_se(dG_sp2_base, sG_sp2_base, dG_w_patch, sG_b)
            r_tt, r_tt_se = ratio_se(dG_sp2_base, sG_sp2_base, dG_w_tot, sG_w_tot)
            sp_entry["uniform_wall_interp_dG_TI"] = round(dG_sp2_base, 3)
            sp_entry["uniform_wall_interp_dG_TI_se"] = round(sG_sp2_base, 3)
            sp_entry["lt_abs_dG_TI"] = round(dG_sp2_lt, 3)
            sp_entry["patch_diff_vs_uniform_interp_TI"] = round(dG_w_patch - dG_sp2_base, 3)
            sp_entry["patch_diff_vs_uniform_interp_TI_se"] = round(math.hypot(sG_b, sG_sp2_base), 3)
            sp_entry["patch_pct_vs_uniform_interp_TI"] = round((dG_w_patch / dG_sp2_base - 1.0) * 100.0, 2)
            sp_entry["patch_ratio_uniform_interp_TI"] = round(r_pt, 4)
            sp_entry["patch_ratio_uniform_interp_TI_se"] = round(r_pt_se, 4)
            sp_entry["patch_raw_fYoung_over_R"] = round(f_y_exact / R_patch, 4)
            sp_entry["patch_ratio_lt_abs_TI"] = round(dG_sp2_lt / dG_w_patch, 4)
            sp_entry["tot_diff_vs_uniform_interp_TI"] = round(dG_w_tot - dG_sp2_base, 3)
            sp_entry["tot_diff_vs_uniform_interp_TI_se"] = round(math.hypot(sG_w_tot, sG_sp2_base), 3)
            sp_entry["tot_pct_vs_uniform_interp_TI"] = round((dG_w_tot / dG_sp2_base - 1.0) * 100.0, 2)
            sp_entry["tot_ratio_uniform_interp_TI"] = round(r_tt, 4)
            sp_entry["tot_ratio_uniform_interp_TI_se"] = round(r_tt_se, 4)
            sp_entry["tot_raw_fYoung_over_R"] = round(f_y_exact / R_tot, 4)
            sp_entry["tot_ratio_lt_abs_TI"] = round(dG_sp2_lt / dG_w_tot, 4)
        sp_summary.append(sp_entry)

    sp_by_case = {r["case"]: r for r in sp_summary}
    sp2_diff_patch = sp_by_case["sp2h2_28"]["dG_wall24_patch_only"] - sp_by_case["sp2h4_28"]["dG_wall24_patch_only"]
    sp2_diff_patch_se = math.hypot(sp_by_case["sp2h2_28"]["dG_basin_se"], sp_by_case["sp2h4_28"]["dG_basin_se"])
    sp2_diff_tot = sp_by_case["sp2h2_28"]["dG_wall24_tot"] - sp_by_case["sp2h4_28"]["dG_wall24_tot"]
    sp2_diff_tot_se = math.hypot(sp_by_case["sp2h2_28"]["dG_wall24_tot_se"], sp_by_case["sp2h4_28"]["dG_wall24_tot_se"])

    # Also summarize H/J = 0.38 checkerboard comparison (completed jobs 64139652 & 64139654)
    h38_cb = {}
    for pref in ["cb1", "cb4"]:
        ws = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(pilot, f"{pref}_w*.json")))]
        b = extract_barrier(ws, 576, label=pref, pre_max_n=5, min_peak_n=10)
        h38_cb[pref] = {
            "n_star": b["n_star"], "dG_star_abs": b["dG_star_abs"], "dG_star_abs_se": b["dG_star_abs_se"],
            "max_overlap_rmse": b["max_overlap_rmse"], "shape_at_nstar": b["shape_at_nstar"],
        }

    out = {
        "theorem": "T5_3d_ising_lattice_gas_umbrella_sampling",
        "slurm_jobs": ["64139652", "64139654", "64139874", "64140316", "64140317", "64140318"],
        "parameters": {"T_over_J": 3.0, "H_over_J_main": 0.28, "gamma_vl_HP_over_kBT": GAMMA_VL_HP, "gamma_vl_over_J": GAMMA_VL_HP * 3.0},
        "selftest": selftest,
        "ti_uniform_L32": {"m_coex": ti32["m_coex"], "m_coex_se": ti32["m_coex_se"], "rows": ti32["rows"]},
        "ti_uniform_vs_WVB2009": ti_wvb_comp,
        "ti_patterned_checks": {
            "cb1_Z2_symmetry_lam1": {
                "m1_liq": ticb1_1["m1_liq"], "m1_liq_se": ticb1_1["m1_liq_se"],
                "m1_vap": ticb1_1["m1_vap"], "m1_vap_se": ticb1_1["m1_vap_se"],
                "sum_m1": round(ticb1_1["m1_liq"] + ticb1_1["m1_vap"], 6),
                "exact_theta_Young_deg": 90.0,
            },
            "arr24_exact_TI": {
                "phi": round(phi_arr, 6), "H_site_over_J": Hmax_arr,
                "cos_theta_Young_exact": round(cos_arr, 5),
                "theta_Young_exact_deg": round(theta_arr, 3),
                "f_CNT_Young_exact": round(f_arr_exact, 5),
                "cos_theta_CB_capped": round(phi_arr, 5),
                "f_CNT_CB_capped": round(f_cnt(phi_arr), 5),
                "ratio_exact_TI_cos_over_CB_cos": round(cos_arr / phi_arr, 3),
                "ms_vap_at_Hs_2": round(arr_rows[-1]["ms_vap"], 4),
            },
        },
        "hom28_vs_exact_CNT": {
            "dG_CNT_exact": round(dG_cnt_hom, 4),
            "R_star_CNT": round(R_cnt_hom, 4),
            "n_star_CNT": round(n_cnt_hom, 2),
            "n_star_obs": barriers_compact["hom28"]["n_star"],
            "dG_abs_obs": barriers_compact["hom28"]["dG_star_abs"],
            "dG_abs_se": barriers_compact["hom28"]["dG_star_abs_se"],
            "dG_minus_F1_obs": barriers_compact["hom28"]["dG_minus_F1"],
            "rel_err_sub1_vs_CNT_pct": round((barriers_compact["hom28"]["dG_minus_F1"] - dG_cnt_hom) / dG_cnt_hom * 100, 3),
        },
        "barriers_h028_compact": barriers_compact,
        "summary_uniform_and_periodic": summary_rows,
        "baseline_decompositions": baseline_decompositions,
        "active_site_summary": {
            "normalization_note": "All barriers, deltas, and Cassie-Baxter/TI ratios use one consistent per-surface-site (norm=576) L=24 full-wall scale; mixed norm=1 vs norm=576 ratios withdrawn in revision 2.",
            "rows": sp_summary,
            "sp2h4_vs_sp2h2_nonsaturation": {
                "patch_only_drop_kBT": round(sp2_diff_patch, 3),
                "patch_only_drop_se": round(sp2_diff_patch_se, 3),
                "patch_only_z": round(sp2_diff_patch / sp2_diff_patch_se, 2),
                "tot_wall_drop_kBT": round(sp2_diff_tot, 3),
                "tot_wall_drop_se": round(sp2_diff_tot_se, 3),
                "tot_wall_z": round(sp2_diff_tot / sp2_diff_tot_se, 2),
            },
            "max_raw_CB_wall_over_R_tot": max(r["raw_CB_wall_over_R_tot"] for r in sp_summary),
            "max_excess_CB_wall_tot_vs_u00": max(r["excess_CB_wall_tot_vs_u00"] for r in sp_summary),
            "max_excess_CB_fp_tot_vs_u00": max(r["excess_CB_fp_tot_vs_u00"] for r in sp_summary),
            "max_raw_CB_wall_over_R_patch": max(r["raw_CB_wall_over_R_patch"] for r in sp_summary),
            "max_excess_CB_wall_patch_vs_u00": max(r["excess_CB_wall_patch_vs_u00"] for r in sp_summary),
            "max_rate_enhancement_tot_vs_u00": max(r["rate_enhancement_tot_vs_u00"] for r in sp_summary),
        },
        "h038_checkerboard_comparison": h38_cb,
    }
    os.makedirs("data", exist_ok=True)
    with open("data/results_t5.json", "w") as fp:
        json.dump(out, fp, indent=2)
        fp.write("\n")
    print("T5 PASS: written data/results_t5.json")
    print(f"  hom28: n*={out['hom28_vs_exact_CNT']['n_star_obs']} (CNT {out['hom28_vs_exact_CNT']['n_star_CNT']}), F(n*)-F(1)={out['hom28_vs_exact_CNT']['dG_minus_F1_obs']} (CNT {out['hom28_vs_exact_CNT']['dG_CNT_exact']})")
    print(f"  max norm-576 CB_wall/R_tot: {out['active_site_summary']['max_raw_CB_wall_over_R_tot']:.3f}x raw, {out['active_site_summary']['max_excess_CB_wall_tot_vs_u00']:.3f}x vs u00-scaled (fp: {out['active_site_summary']['max_excess_CB_fp_tot_vs_u00']:.3f}x)")
    print(f"  H=0.38 cb1={h38_cb['cb1']['dG_star_abs']:.3f} vs cb4={h38_cb['cb4']['dG_star_abs']:.3f} (site_frac={h38_cb['cb4']['shape_at_nstar']['site_frac']:.3f})")
    for r in sp_summary:
        print(f"  {r['case']:10s}: dG_patch={r['dG_wall24_patch_only']:6.3f} dG_tot={r['dG_wall24_tot']:6.3f}+/-{r['dG_wall24_tot_se']:.3f} (p={r['p_site_frac_of_wall_rate']*100:4.1f}%, vs u00 {r['delta_tot_vs_u00']:+.3f}, {r['rate_enhancement_tot_vs_u00']:4.1f}x) ex_CBw={r['excess_CB_wall_tot_vs_u00']:.3f}x ex_CBfp={r['excess_CB_fp_tot_vs_u00']:.3f}x pin={r['site_frac_observed']}/{r['site_frac_expected_if_pinned']}")


if __name__ == "__main__":
    main()
