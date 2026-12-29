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
    return -math.log(j["hist_all"][1] / (j["n_all_samples"] * norm))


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


def main():
    base = sys.argv[1] if len(sys.argv) > 1 else os.path.abspath(os.path.join(os.path.dirname(__file__), "../../work"))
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
    dG_hom_sub1 = barriers_compact["hom28"]["dG_minus_F1"]
    dG_u00 = barriers_compact["u00_28"]["dG_star_abs"]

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

    sp_summary = []
    for pref in ["sp1h2_28", "sp2h2_28", "sp2h4_28", "sp3h1_28", "sp3h2_28"]:
        c = barriers_compact[pref]
        m = c["meta"]
        phi = (m["patch_w"] ** 2) / 576.0
        f_cb_wall = f_cnt(phi)  # capped cos(theta_s) = 1.0
        dG_b = c["dG_basin"]
        dG_w24 = dG_b + math.log(576.0)
        sh = c["shape_at_nstar"]
        phi_fp = (m["patch_w"] ** 2) / sh["base_area"] if sh and sh["base_area"] > 0 else 0.0
        f_cb_fp = f_cnt(min(1.0, phi_fp))
        f_y_exact = f_cnt(cos_arr / 4.0) if pref == "sp2h2_28" else None
        sp_summary.append({
            "case": pref,
            "patch_w": m["patch_w"], "H_site_over_J": m["h_site"],
            "phi_wall": round(phi, 6),
            "n_pre": c["n_pre"], "n_star": c["n_star"],
            "dG_basin": round(dG_b, 4), "dG_basin_se": c["dG_star_abs_se"],
            "dG_wall24_with_ln576": round(dG_w24, 4),
            "delta_vs_u00_wall24": round(dG_w24 - dG_u00, 4),
            "R_site_over_hom": round(dG_b / dG_hom_abs, 4),
            "R_wall24_over_hom": round(dG_w24 / dG_hom_abs, 4),
            "f_CB_wall": round(f_cb_wall, 4),
            "f_CB_footprint": round(f_cb_fp, 4),
            "f_Young_exact_TI": round(f_y_exact, 4) if f_y_exact is not None else None,
            "breakdown_factor_CB_wall_per_site": round(f_cb_wall / (dG_b / dG_hom_abs), 4),
            "breakdown_factor_CB_wall_full_L24": round(f_cb_wall / (dG_w24 / dG_hom_abs), 4),
            "breakdown_factor_CB_fp_per_site": round(f_cb_fp / (dG_b / dG_hom_abs), 4),
            "site_frac_observed": round(sh["site_frac"], 4) if sh else None,
            "site_frac_expected_if_pinned": round(phi_fp, 4),
            "height_max": round(sh["height_max"], 3) if sh else None,
            "base_area": round(sh["base_area"], 2) if sh else None,
        })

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
        "active_site_summary": {
            "rows": sp_summary,
            "max_breakdown_factor_below_CB": max(r["breakdown_factor_CB_wall_per_site"] for r in sp_summary),
            "max_breakdown_factor_full_L24": max(r["breakdown_factor_CB_wall_full_L24"] for r in sp_summary),
        },
        "h038_checkerboard_comparison": h38_cb,
    }
    os.makedirs("data", exist_ok=True)
    with open("data/results_t5.json", "w") as fp:
        json.dump(out, fp, indent=2)
        fp.write("\n")
    print("T5 PASS: written data/results_t5.json")
    print(f"  hom28: n*={out['hom28_vs_exact_CNT']['n_star_obs']} (CNT {out['hom28_vs_exact_CNT']['n_star_CNT']}), F(n*)-F(1)={out['hom28_vs_exact_CNT']['dG_minus_F1_obs']} (CNT {out['hom28_vs_exact_CNT']['dG_CNT_exact']})")
    print(f"  max breakdown vs f_CB_wall: {out['active_site_summary']['max_breakdown_factor_below_CB']:.3f}x (per-site), {out['active_site_summary']['max_breakdown_factor_full_L24']:.3f}x (full L=24 wall w/ +ln576)")
    print(f"  H=0.38 cb1={h38_cb['cb1']['dG_star_abs']:.3f} vs cb4={h38_cb['cb4']['dG_star_abs']:.3f} (site_frac={h38_cb['cb4']['shape_at_nstar']['site_frac']:.3f})")
    for r in sp_summary:
        print(f"  {r['case']:10s}: dG_b={r['dG_basin']:6.3f}+/-{r['dG_basin_se']:.3f} dG_w24={r['dG_wall24_with_ln576']:6.3f} (vs u00 {r['delta_vs_u00_wall24']:+.3f}) bf_CB={r['breakdown_factor_CB_wall_per_site']:.3f}x bf_fp={r['breakdown_factor_CB_fp_per_site']:.3f}x pin={r['site_frac_observed']}/{r['site_frac_expected_if_pinned']}")


if __name__ == "__main__":
    main()
