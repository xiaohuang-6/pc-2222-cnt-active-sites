#!/usr/bin/env bash
set -euo pipefail

# Refuse -O / -OO / PYTHONOPTIMIZE
if [ -n "${PYTHONOPTIMIZE:-}" ]; then
  echo "ERROR: refusing to run with PYTHONOPTIMIZE=${PYTHONOPTIMIZE}" >&2
  exit 2
fi
for arg in "$@"; do
  case "$arg" in
    -O|-OO) echo "ERROR: refusing optimize flag $arg" >&2; exit 2 ;;
  esac
done

PY="python3 -B"
echo "=== [1/8] Optimize-flag refusal check ==="
if python3 -O -B scripts/prove_theorem_1.py >/dev/null 2>&1; then
  echo "ERROR: prove_theorem_1.py failed to refuse -O" >&2; exit 1
fi
if PYTHONOPTIMIZE=1 python3 -B scripts/prove_theorem_2.py >/dev/null 2>&1; then
  echo "ERROR: prove_theorem_2.py failed to refuse PYTHONOPTIMIZE=1" >&2; exit 1
fi
echo "OK: -O and PYTHONOPTIMIZE=1 refused (exit 2)"

echo "=== [2/8] Theorems 1-4 (SymPy + 80-dps python-flint Arb) ==="
$PY scripts/prove_theorem_1.py
$PY scripts/prove_theorem_2.py
$PY scripts/prove_theorem_3.py
$PY scripts/prove_theorem_4.py

echo "=== [3/8] Theorem 5 full rebuild from committed raw/ inputs ==="
$PY scripts/build_results_t5.py raw

echo "=== [4/8] Dynamic primary-source PDF audit ==="
$PY scripts/audit_literature.py

echo "=== [5/8] Zero-warning ISO C++17 cross-check & 3D Ising exact 2x2x2 selftest ==="
TMPBIN=$(mktemp -d)
trap 'rm -rf "$TMPBIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o "$TMPBIN/crosscheck" src/crosscheck.cpp
"$TMPBIN/crosscheck" > data/crosscheck_cpp.json
g++ -std=c++17 -O3 -Wall -Wextra -Werror -o "$TMPBIN/ising_cnt" src/ising_cnt.cpp
"$TMPBIN/ising_cnt" --mode selftest > "$TMPBIN/selftest.json"
cat "$TMPBIN/selftest.json"

$PY - <<'PY'
import json
cpp = json.load(open("data/crosscheck_cpp.json"))
st = json.load(open("data/results_t5.json"))["selftest"]
assert st["pass"] is True and st["op_mismatch_count"] == 0, "T5 selftest failed"
mapping = {
    "T1": ("results_t1.json", [("f_LT_wvb5","f_LT_exact_float"),("f_fold_90","f_fold_90_float"),("gstar_2506_125","gstar_2506_125_float")]),
    "T2": ("results_t2.json", [("max_basal","max_basal_diff"),("max_pI_12","max_pI_12_diff"),("max_pII_12","max_pII_12_diff"),("max_pI_hex6","max_pI_hex6_diff"),("max_pII_hex6","max_pII_hex6_diff"),("wulff_iso","wulff_to_iso_ratio"),("eta_sw_pII","eta_switch_15_vs_pII"),("eta_sw_pI","eta_switch_15_vs_pI")]),
    "T3": ("results_t3.json", [("b2_0","b2_crit_tau0"),("b2_m0p02","b2_crit_tau_m0p02"),("b2_p0p02","b2_crit_tau_p0p02"),("log10_R","log10_R_phi1e4_B40"),("B_cross","B_cross_phi1e4")]),
    "T4": ("results_t4.json", [("f_s40","f_strain_40deg_sig0p2"),("th_app40","theta_app_40deg_sig0p2"),("g_att_u2","g_att_40deg_u2"),("th_inv_d4","theta_inv_tip4p_d4"),("dth_dlnA","dth_dlnA_tip4p_d4_deg")]),
}
for k, (fn, pairs) in mapping.items():
    py = json.load(open(f"data/{fn}"))["crosscheck_inputs"]
    mx = max(abs(cpp[k][a] - py[b]) / max(1.0, abs(py[b])) for a, b in pairs)
    assert mx < 1e-12, f"C++17 mismatch in {k}: {mx}"
    print(f"CPP_CROSSCHECK {k}: max_rel_err={mx:.3e}")
PY

echo "=== [6/8] Adversarial tamper suite ==="
$PY scripts/tamper_tests.py

echo "=== [7/8] Markdown math, hygiene, and leak checks ==="
$PY scripts/md_check.py repo
PYC_COUNT=$(find . -name '*.pyc' -o -name '__pycache__' | wc -l)
echo "PYC_COUNT=${PYC_COUNT}"
test "$PYC_COUNT" -eq 0

echo "=== [8/8] SHA-256 manifest verification ==="
$PY scripts/build_manifest.py verify
echo "VERIFY_ALL=PASS"
