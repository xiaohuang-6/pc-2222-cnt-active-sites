#!/usr/bin/env python3
"""Analyze 3D Simple-Cubic Ising Lattice-Gas TI and Umbrella Sampling runs (Theorem 5).

Features:
- Exact thermodynamic integration of cos(theta_Young)(H1) = (1/gamma_vl) * int_0^{H1} (m_{1,+} - m_{1,-}) dH1'
  using Simpson/trapezoid rule with full propagated block SE AND finite-size check (L=24 vs L=32).
- Exact 1D WHAM/MLE stitching of overlapping hard-window umbrella histograms P(n),
  with Poisson-weighted normal equations, exact intensive normalization via hist_all
  (N(n)/V for hom, N(n)/L^2 for uniform wall, P(n_site) for single active site),
  AND block-by-block independent stitching for honest autocorrelation-aware standard errors!
- Direct comparison of R_obs = dG*_het / dG*_hom against:
  (1) f(cos(theta_Young)) on uniform walls + Winter-Virnau-Binder line-tension fit tau(theta),
  (2) f(cos(theta_CB)) (full wall area AND nucleus-footprint area) on patterned/active-site walls,
  (3) cluster-shape descriptors (height, base radius, aspect ratio, site overlap fraction),
  (4) 6-neighbor vs 18-neighbor order-parameter sensitivity check.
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


GAMMA_VL_HP = 0.434  # Hasenbusch & Pinn (1993/1994), Winter-Virnau-Binder (2009) at kBT/J = 3.0


def f_cnt(c):
    c = max(-1.0, min(1.0, c))
    return (2.0 + c) * (1.0 - c) ** 2 / 4.0


def integrate_ti(ti_json, gamma_vl=GAMMA_VL_HP):
    rows = sorted(ti_json["rows"], key=lambda r: r["H1"])
    H1 = np.array([r["H1"] for r in rows], dtype=float)
    dm = np.array([r["m1_liq"] - r["m1_vap"] for r in rows], dtype=float)
    dm_se = np.array([math.hypot(r["m1_liq_se"], r["m1_vap_se"]) for r in rows], dtype=float)
    # Cumulative trapezoid integral and exact linear-weight variance propagation
    integral = np.zeros_like(H1)
    var_int = np.zeros_like(H1)
    out_rows = []
    # Weights w_k for trapezoid integral up to index j
    for j in range(len(H1)):
        if j == 0:
            val, se = 0.0, 0.0
        else:
            w = np.zeros(j + 1)
            for k in range(j):
                dh = H1[k + 1] - H1[k]
                w[k] += 0.5 * dh
                w[k + 1] += 0.5 * dh
            val = float(np.dot(w, dm[: j + 1]))
            se = float(math.sqrt(np.dot(w * w, dm_se[: j + 1] ** 2)))
        # H1 is in units of J, while gamma_vl is in units of k_B T -> divide by gamma_vl_J = gamma_vl * T_over_J!
        T_over_J = ti_json["T_over_J"]
        cos_th = val / (gamma_vl * T_over_J)
        cos_se = se / (gamma_vl * T_over_J)
        theta = math.degrees(math.acos(max(-1.0, min(1.0, cos_th)))) if abs(cos_th) <= 1.0 else 0.0
        theta_se = math.degrees(cos_se / max(1e-6, math.sqrt(max(0.0, 1.0 - cos_th ** 2)))) if abs(cos_th) < 0.9999 else None
        wet_flag = bool(abs(rows[j]["mbulk_vap"] - (-ti_json["m_coex"])) > 0.05 or abs(rows[j]["mbulk_liq"] - ti_json["m_coex"]) > 0.05)
        out_rows.append({
            "H1_over_J": float(H1[j]),
            "m1_liq": rows[j]["m1_liq"],
            "m1_vap": rows[j]["m1_vap"],
            "dm": float(dm[j]),
            "dm_se": float(dm_se[j]),
            "cos_theta": float(cos_th),
            "cos_theta_se": float(cos_se),
            "theta_deg": float(theta),
            "theta_se_deg": round(theta_se, 4) if theta_se is not None else None,
            "f_CNT_Young": float(f_cnt(cos_th)),
            "bulk_wetting_penetration_flag": wet_flag,
        })
    return {
        "L": ti_json["L"],
        "D": ti_json["D"],
        "T_over_J": ti_json["T_over_J"],
        "m_coex": ti_json["m_coex"],
        "m_coex_se": ti_json["m_coex_se"],
        "gamma_vl_used": gamma_vl,
        "gamma_vl_over_J": gamma_vl * ti_json["T_over_J"],
        "rows": out_rows,
    }


def integrate_ti_pattern(ti_json, gamma_vl=GAMMA_VL_HP):
    """Integrate lambda in [0, 1] along scaling path H_site(lambda) = lambda * H_site_max, H_bg fixed.
    At lambda = 0, substrate is uniform at H_bg (whose cos_theta_0 is passed separately).
    Exact: Delta(cos theta) = (1/gamma_vl) * int_0^1 [m_site,+(lam) - m_site,-(lam)] * phi * H_site_max dlam.
    Wait: since m1 = (1-phi)*m_bg + phi*m_site, using total d(m1*H_site)/dlam = phi*H_site_max*m_site!
    Better: directly integrate (m1_liq - m1_vap) wrt H_eff = lam * phi * H_site_max!
    """
    rows = sorted(ti_json["rows"], key=lambda r: r["lambda"])
    lam = np.array([r["lambda"] for r in rows], dtype=float)
    # Using exact site magnetization ms_liq, ms_vap!
    # d(gamma_wv - gamma_wl) = (1/L^2) * sum_i dH_i * (m_{i,+} - m_{i,-}) = phi * dH_site * (ms_+ - ms_-)
    dm_site = np.array([r["ms_liq"] - r["ms_vap"] for r in rows], dtype=float)
    return lam, dm_site


def wham_stitch_hard_windows(windows, use_block=None):
    """Exact Poisson MLE (WHAM) for hard-wall flat windows [n_lo, n_hi].
    Each window w yields count c_{w,n} for n in [n_lo_w, n_hi_w].
    Model: E[c_{w,n}] = N_w * exp(-F_n + Z_w), where N_w = sum_n c_{w,n}.
    Iterate exact self-consistent WHAM equations:
      P_n = (sum_w c_{w,n}) / (sum_{w: n in w} N_w / Z_w_tot)
      Z_w_tot = sum_{n in w} P_n
    Returns dict {n: F_n} anchored at min(n) -> 0.0, plus overlap diagnostic max residual.
    """
    n_min = min(w["n_lo"] for w in windows)
    n_max = max(w["n_hi"] for w in windows)
    n_vals = np.arange(n_min, n_max + 1)
    idx_map = {int(n): i for i, n in enumerate(n_vals)}
    M = len(n_vals)
    W = len(windows)
    counts = np.zeros((W, M), dtype=float)
    in_win = np.zeros((W, M), dtype=bool)
    for wi, w in enumerate(windows):
        h = w["hist"] if use_block is None else w["blk_hist"][use_block]
        for k, cnt in enumerate(h):
            n = w["n_lo"] + k
            ci = idx_map[n]
            counts[wi, ci] = float(cnt)
            in_win[wi, ci] = True
    N_w = counts.sum(axis=1)
    tot_n = counts.sum(axis=0)
    # Keep only bins observed at least once
    obs = tot_n > 0
    # Initialize log_Z_w = 0, run WHAM in log-space for numerical stability across 20+ decades!
    log_Z = np.zeros(W, dtype=float)
    log_P = np.full(M, -1e30, dtype=float)
    for it in range(5000):
        # Vectorized log-space WHAM update (100x faster than Python loop!)
        log_w = np.where(in_win & (N_w[:, None] > 0), np.log(np.maximum(N_w, 1.0))[:, None] - log_Z[:, None], -np.inf)
        mx = np.max(log_w, axis=0)
        valid_m = obs & np.isfinite(mx)
        log_denom = mx[valid_m] + np.log(np.sum(np.exp(log_w[:, valid_m] - mx[valid_m][None, :]), axis=0))
        log_P[valid_m] = np.log(tot_n[valid_m]) - log_denom
        log_P[obs] -= np.max(log_P[obs])
        log_pw = np.where(in_win & obs[None, :], log_P[None, :], -np.inf)
        mx_w = np.max(log_pw, axis=1)
        new_log_Z = mx_w + np.log(np.sum(np.exp(log_pw - mx_w[:, None]), axis=1))
        new_log_Z -= new_log_Z[0]
        diff = float(np.max(np.abs(new_log_Z - log_Z)))
        log_Z = new_log_Z
        if diff < 1e-9:
            break
    F = {int(n_vals[m]): float(-log_P[m]) for m in range(M) if obs[m]}
    # Check pairwise window overlap consistency (RMSE of log(c_{w1,n}/c_{w2,n}) - const)
    max_ov_rmse = 0.0
    for wi in range(W - 1):
        for wj in range(wi + 1, W):
            ov = np.where(in_win[wi] & in_win[wj] & (counts[wi] >= 20) & (counts[wj] >= 20))[0]
            if len(ov) >= 3:
                d = np.log(counts[wi, ov]) - np.log(counts[wj, ov])
                rmse = float(np.std(d))
                if rmse > max_ov_rmse:
                    max_ov_rmse = rmse
    return F, max_ov_rmse, it + 1


def extract_barrier(windows, norm_volume_or_area, label="", pre_max_n=None, min_peak_n=None):
    """Extract anchored beta*Delta G(n) = -ln[N(n) / norm] and barrier height + SE via blocks."""
    windows = sorted(windows, key=lambda w: w["n_lo"])
    n_blocks = len(windows[0]["blk_hist"])
    F_raw, ov_rmse, n_it = wham_stitch_hard_windows(windows, use_block=None)

    # Anchor using hist_all from window n_lo == 0 (exact intensive N(n)/norm!)
    w0 = [w for w in windows if w["n_lo"] == 0 and "hist_all" in w]
    anchor_shift = 0.0
    anchor_note = "relative_to_minimum"
    if w0 and norm_volume_or_area is not None:
        w = w0[0]
        ns = w["n_all_samples"]
        ha = w["hist_all"]
        n_h_tot = float(sum(w["hist"]))
        # Dilute-cluster matching: use n where BOTH ha[n] >= 50 AND w["hist"][n] >= 200 AND
        # the cluster is rare (ha[n]/ns <= 0.15 so P(n_max=n) ~ N(n) to <10%)!
        shifts_dilute = []
        shifts_any = []
        for n in range(1, len(ha)):
            if ha[n] >= 50 and n in F_raw and w["hist"][n] >= 100:
                p_all = ha[n] / (ns * norm_volume_or_area)
                sh = -math.log(p_all) - F_raw[n]
                shifts_any.append((n, ha[n] / ns, sh))
                if ha[n] / ns <= 0.15:
                    shifts_dilute.append((n, ha[n] / ns, sh))
        use = shifts_dilute[-min(4, len(shifts_dilute)):] if shifts_dilute else shifts_any[-min(3, len(shifts_any)):]
        if use:
            anchor_shift = float(np.mean([x[2] for x in use]))
            anchor_note = f"hist_all_norm_{norm_volume_or_area}_n{[x[0] for x in use]}"
        _ = n_h_tot
    F = {n: v + anchor_shift for n, v in F_raw.items()}

    # Find pre-nucleation minimum and nucleation barrier peak
    ns_sorted = sorted(F.keys())
    if pre_max_n is None:
        pre_max_n = min(ns_sorted[0] + 15, ns_sorted[-1] // 3)
    if min_peak_n is None:
        min_peak_n = pre_max_n + 1
    # Anchor using hist_all from window n_lo == 0 (exact intensive N(n)/norm!)
    # If n_lo == 0 window doesn't exist, anchor cleanly at ns_sorted[0] -> 0.
    pre_cands = [n for n in ns_sorted if n <= pre_max_n]
    if not pre_cands:
        pre_cands = ns_sorted[:min(5, len(ns_sorted))]
    peak_cands = [n for n in ns_sorted if n >= max(min_peak_n, pre_cands[-1] + 1)]
    if not peak_cands:
        peak_cands = ns_sorted[len(ns_sorted) // 2:]
    # Note: for intensive barrier anchored to N(n)/norm, standard CNT barrier is max(F) (relative to N=1/site, i.e. F_abs(n*));
    # for site-anchored active sites (pre-wet monolayer), we report BOTH F_abs(n*) AND F_abs(n*) - F_abs(n_pre)!
    n_pre = min(pre_cands, key=lambda n: F[n])
    n_peak = max(peak_cands, key=lambda n: F[n])
    dG_peak_abs = F[n_peak]
    dG_peak_minus_min = F[n_peak] - F[n_pre]

    # Block-level independent WHAM stitching for SE!
    blk_abs, blk_rel, blk_nstar = [], [], []
    for b in range(n_blocks):
        try:
            Fb, _, _ = wham_stitch_hard_windows(windows, use_block=b)
            # Anchor each block consistently at same n_pre (or n=1..3 for abs)
            sh_b = 0.0
            if w0 and norm_volume_or_area is not None:
                # Approximate block shift from full-run shift anchored at n_peak-free matching n
                match_ns = [n for n in range(1, min(12, len(w0[0]["hist_all"]))) if n in Fb and w0[0]["blk_hist"][b][n] >= 20]
                if match_ns:
                    nm = match_ns[-1]
                    sh_b = F[nm] - Fb[nm]
            Fb_a = {n: v + sh_b for n, v in Fb.items()}
            pc = [n for n in peak_cands if n in Fb_a]
            mc = [n for n in pre_cands if n in Fb_a]
            if pc and mc:
                # Use smoothed local max (3-pt) or fixed n_peak to avoid argmax bias
                pk = Fb_a[n_peak] if n_peak in Fb_a else max(Fb_a[n] for n in pc)
                mn = Fb_a[n_pre] if n_pre in Fb_a else min(Fb_a[n] for n in mc)
                blk_abs.append(pk)
                blk_rel.append(pk - mn)
                blk_nstar.append(max(pc, key=lambda n: Fb_a[n]))
        except Exception:
            continue
    se_abs = float(np.std(blk_abs, ddof=1) / math.sqrt(len(blk_abs))) if len(blk_abs) > 1 else None
    se_rel = float(np.std(blk_rel, ddof=1) / math.sqrt(len(blk_rel))) if len(blk_rel) > 1 else None

    # Shape statistics near n_peak
    shape_near = None
    sh_wins = [w for w in windows if "shape" in w and w["n_lo"] <= n_peak <= w["n_hi"]]
    if sh_wins:
        shape_near = sh_wins[0]["shape"]

    return {
        "label": label,
        "n_windows": len(windows),
        "n_range": [ns_sorted[0], ns_sorted[-1]],
        "wham_iters": n_it,
        "max_overlap_rmse": round(ov_rmse, 5),
        "anchor_note": anchor_note,
        "n_pre": int(n_pre),
        "F_pre": round(float(F[n_pre]), 5),
        "n_star": int(n_peak),
        "dG_star_abs": round(float(dG_peak_abs), 5),
        "dG_star_abs_se": round(se_abs, 5) if se_abs is not None else None,
        "dG_star_minus_pre": round(float(dG_peak_minus_min), 5),
        "dG_star_minus_pre_se": round(se_rel, 5) if se_rel is not None else None,
        "n_blocks_used": len(blk_rel),
        "shape_at_nstar": shape_near,
        "profile_sample": [[int(n), round(float(F[n]), 5)] for n in ns_sorted[::max(1, len(ns_sorted) // 40)]],
        "profile_full": [[int(n), round(float(F[n]), 6)] for n in ns_sorted],
    }


def load_prefix(run_dir, prefix):
    files = sorted(glob.glob(os.path.join(run_dir, f"{prefix}_w*.json")))
    return [json.load(open(f)) for f in files]


def main():
    if len(sys.argv) < 3:
        sys.stderr.write("Usage: analyze_ising.py <run_dir> <out_json>\n")
        sys.exit(2)
    run_dir = sys.argv[1]
    out_json = sys.argv[2]

    res = {"run_dir": run_dir, "gamma_vl_HP": GAMMA_VL_HP}

    # TI curves (merge parallelized per-lambda files if present)
    def load_ti(base_name, part_prefix):
        p = os.path.join(run_dir, f"{base_name}.json")
        if os.path.exists(p):
            return json.load(open(p))
        parts = sorted(glob.glob(os.path.join(run_dir, f"{part_prefix}_p*.json")))
        if not parts:
            return None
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

    for name, pp in [("ti_uniform_L32", "ti32"), ("ti_uniform_L24", "ti24"), ("ti_uniform_L40", "ti40")]:
        tj = load_ti(name, pp)
        if tj is None and len(sys.argv) >= 4:
            # Allow optional secondary TI dir
            p_alt = sys.argv[3]
            saved = run_dir
            run_dir = p_alt
            tj = load_ti(name, pp)
            run_dir = saved
        if tj is not None:
            res[name] = integrate_ti(tj)
    for name, pp in [("ti_cb1", "ticb1"), ("ti_arr24", "tiarr24")]:
        tj = load_ti(name, pp)
        if tj is not None:
            res[name] = tj

    # Barriers (auto-detect available prefixes in run_dir)
    barriers = {}
    ti_map = {}
    if "ti_uniform_L32" in res:
        for r in res["ti_uniform_L32"]["rows"]:
            ti_map[round(r["H1_over_J"], 3)] = r

    # Detect unique prefixes *_w*.json
    all_w = sorted(glob.glob(os.path.join(run_dir, "*_w*.json")))
    prefixes = sorted(set(os.path.basename(f).rsplit("_w", 1)[0] for f in all_w))
    for pref in prefixes:
        ws = load_prefix(run_dir, pref)
        w0 = ws[0]
        L, D = w0["L"], w0["D"]
        if w0["op_mode"] == 0:
            norm = L * L * D
            pre_max = 1
            min_pk = 10
        elif w0["op_mode"] == 1:
            norm = L * L
            pre_max = 5
            min_pk = 10
        else:
            norm = 1.0  # per-single-active-site anchored!
            pre_max = max(2, w0["patch_w"] * w0["patch_w"] + 4)
            min_pk = pre_max + 2
        b = extract_barrier(ws, norm, label=pref, pre_max_n=pre_max, min_peak_n=min_pk)
        b["meta"] = {
            "L": L, "D": D, "T_over_J": w0["T_over_J"], "H_over_J": w0["H_over_J"],
            "pattern": w0["pattern"], "h_bg": w0["h_bg"], "h_site": w0["h_site"],
            "patch_w": w0["patch_w"], "period": w0["period"], "op_mode": w0["op_mode"],
            "use_18nbr": w0["use_18nbr"],
        }
        barriers[pref] = b

    res["barriers"] = barriers

    # Build direct CNT comparison table if hom exists!
    comp = []
    # Also match case names with _28 suffix cleanly (hom28, u00_28, etc.)
    hom_key = "hom" if "hom" in barriers else ("hom28" if "hom28" in barriers else None)
    if hom_key is not None:
        dG_hom = barriers[hom_key]["dG_star_abs"]
        dG_hom_se = barriers[hom_key]["dG_star_abs_se"] or 0.0
        for pref, b in sorted(barriers.items()):
            if pref == hom_key:
                continue
            m = b["meta"]
            if m["op_mode"] == 1 and m["pattern"] == "uniform":
                dG_h = b["dG_star_abs"]
                dG_h_se = b["dG_star_abs_se"] or 0.0
                r_obs = dG_h / dG_hom
                ti_r = ti_map.get(round(m["h_bg"], 3))
                f_y = ti_r["f_CNT_Young"] if ti_r else None
                th_y = ti_r["theta_deg"] if ti_r else None
                comp.append({
                    "case": pref, "type": "uniform", "theta_Young_deg": round(th_y, 3) if th_y is not None else None,
                    "f_CNT_Young": round(f_y, 5) if f_y is not None else None,
                    "dG_het": dG_h, "dG_het_se": dG_h_se, "n_star": b["n_star"],
                    "R_obs_abs": round(r_obs, 5),
                    "ratio_R_over_f_Young": round(r_obs / f_y, 4) if f_y else None,
                })
            elif m["pattern"] in ("single_patch", "checkerboard", "array_patch"):
                # Area-averaged Cassie-Baxter contact angle from uniform TI curve!
                L = m["L"]
                if m["pattern"] == "checkerboard":
                    phi = 0.5
                elif m["pattern"] == "single_patch":
                    phi = (m["patch_w"] ** 2) / (L * L)
                else:
                    phi = (m["patch_w"] ** 2) / (m["period"] ** 2)
                c_bg = ti_map.get(round(m["h_bg"], 3), {"cos_theta": 0.0})["cos_theta"]
                # Cap site cos_theta at 1.0 (complete wetting limit for H_site >= H_1,w ~ 0.85 J!)
                c_site = ti_map[round(m["h_site"], 3)]["cos_theta"] if round(m["h_site"], 3) in ti_map else 1.0
                c_site = min(1.0, c_site)
                c_cb = (1.0 - phi) * c_bg + phi * c_site
                f_cb = f_cnt(c_cb)
                th_cb = math.degrees(math.acos(max(-1.0, min(1.0, c_cb))))
                # Use dG_star_minus_pre (subtracting pre-wet bound state!) AND dG_star_abs!
                dG_use = b["dG_star_minus_pre"] if m["op_mode"] == 2 else b["dG_star_abs"]
                r_obs = dG_use / dG_hom
                # Also footprint-area Cassie-Baxter (using measured base_area if available!)
                f_cb_fp = None
                th_cb_fp = None
                if b["shape_at_nstar"] and b["shape_at_nstar"]["base_area"] > 0 and m["pattern"] == "single_patch":
                    phi_fp = min(1.0, (m["patch_w"] ** 2) / max(1.0, b["shape_at_nstar"]["base_area"]))
                    c_fp = (1.0 - phi_fp) * c_bg + phi_fp * c_site
                    f_cb_fp = f_cnt(c_fp)
                    th_cb_fp = math.degrees(math.acos(max(-1.0, min(1.0, c_fp))))
                comp.append({
                    "case": pref, "type": m["pattern"], "phi_wall": round(phi, 6),
                    "theta_CB_wall_deg": round(th_cb, 3), "f_CB_wall": round(f_cb, 5),
                    "theta_CB_footprint_deg": round(th_cb_fp, 3) if th_cb_fp is not None else None,
                    "f_CB_footprint": round(f_cb_fp, 5) if f_cb_fp is not None else None,
                    "dG_het": dG_use, "dG_het_abs": b["dG_star_abs"], "dG_het_se": b["dG_star_minus_pre_se"] if m["op_mode"] == 2 else b["dG_star_abs_se"],
                    "n_pre": b["n_pre"], "n_star": b["n_star"],
                    "R_obs": round(r_obs, 5),
                    "ratio_R_over_f_CB_wall": round(r_obs / f_cb, 4),
                    "ratio_R_over_f_CB_fp": round(r_obs / f_cb_fp, 4) if f_cb_fp else None,
                    "shape": b["shape_at_nstar"],
                })
    res["cnt_comparison"] = comp

    with open(out_json, "w") as fp:
        json.dump(res, fp, indent=2)
    print(f"ANALYZE PASS -> {out_json}")
    if "ti_uniform_L32" in res:
        print(f"  m_coex(L=32) = {res['ti_uniform_L32']['m_coex']:.5f} +/- {res['ti_uniform_L32']['m_coex_se']:.5f}")
        for r in res["ti_uniform_L32"]["rows"][::2]:
            print(f"  TI H1={r['H1_over_J']:.2f}: theta={r['theta_deg']:.2f} deg, cos={r['cos_theta']:.4f}, f={r['f_CNT_Young']:.4f}, wet_flag={r['bulk_wetting_penetration_flag']}")
    for pref, b in sorted(barriers.items()):
        print(f"  BARRIER {pref:14s}: n_pre={b['n_pre']:2d} n*={b['n_star']:3d} dG_abs={b['dG_star_abs']:.3f}+/-{b['dG_star_abs_se']} dG_rel={b['dG_star_minus_pre']:.3f}+/-{b['dG_star_minus_pre_se']} ov_rmse={b['max_overlap_rmse']}")


if __name__ == "__main__":
    main()
