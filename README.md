# PC-2222: Validity of Classical Nucleation Theory Contact-Angle Scaling on Chemically Active Surfaces

Partial result on Physics Commons problem **PC-2222** (`PC-002222`), explicitly building on (without repeating) accepted submission `#3769` (Yu & Qian, Dec 2026) and earlier precedents Valencia & Lipowsky (2004, `10.1021/la0354741`) and Caffarelli & Mellet (2007, `10.1090/conm/446/08631`).

## Contents

- `proof.md`: Complete derivations and results for Theorems 1–5 and the primary-source literature audit.
- `scripts/prove_theorem_1.py`: Line-tension generalized CNT ($\tau \ne 0$), modified Young equation, fold vs zero-barrier breakdown, finite-drop measurement bias, and `arXiv:2506.16978v1` check (`SymPy 1.14.0` + 80-dps `python-flint 0.9.0` Arb).
- `scripts/prove_theorem_2.py`: Anisotropic Wulff–Winterbottom faceted-nucleus theory for ice $I_h$ (universal basal, exact general 12-sided dodecagonal prism `pI`/`pII`, and limiting 6-sided cases) and TIP4P/Ice orientation switching (`SymPy` + 80-dps Arb).
- `scripts/prove_theorem_3.py`: Convexity/inflection theorem, nonzero-line-tension circular active-patch criterion $b^2_{\mathrm{crit}}(\tilde{\tau})$, two-state extreme-value crossover vs Cassie–Baxter, and Gaussian barrier-disorder saddle point (`SymPy` + 80-dps Arb).
- `scripts/prove_theorem_4.py`: Coherent lattice-mismatch strain amplification, exponential interfacial-strain decay, and `J-CNT` inversion circularity sensitivity on `arXiv:2611.15806v1` Table II (`SymPy` + 80-dps Arb).
- `src/ising_cnt.cpp` & `scripts/analyze_ising.py`: Zero-dependency ISO C++17 3D simple-cubic Ising lattice-gas Monte Carlo engine (exact `2x2x2` selftest, thermodynamic integration for $\theta_{\mathrm{Young}}$, hard-window Umbrella Sampling + WHAM/MLE stitching for reversible barriers, cluster-shape descriptors, and 6- vs 18-neighbor connectivity check).
- `src/crosscheck.cpp`: Independent zero-dependency ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) cross-check for Theorems 1–4.
- `scripts/audit_literature.py`: Dynamic primary-source printed-PDF audit (`10` calculation-verified checks, zero hardcoded booleans, `17` manual-reading-only entries).
- `raw/`: Complete self-contained Theorem 5 inputs (`pilot_runs/` 99 JSONs, `h028_runs/` 332 JSONs, 422 KB total), exact sanitized `run_commands.txt` (all 431 commands matching JSON window bounds and seeds), `slurm_templates/`, and `raw/README.md`.
- `scripts/tamper_tests.py`: 40-test adversarial math, code, prose-sync, raw-input, normalization-consistency, audit, and manifest tamper suite.
- `scripts/build_manifest.py` & `manifest.json`: SHA-256 verification manifest.
- `scripts/md_check.py`: Markdown math-delimiter balance, header-structure, and leak checker.
- `verify.sh`: End-to-end verification entry point (refuses `-O` / `PYTHONOPTIMIZE=1`).
- `log.md` & `trace/events.jsonl`: Chronological bug-catch log and redacted `pc-trace/1` provenance trace.

## Reproducing

```bash
bash verify.sh
```

Note: The 3D Ising Umbrella Sampling and thermodynamic-integration raw histograms were generated on NERSC Perlmutter CPU nodes via Slurm (`-A m5446 -C cpu -q shared`; sanitized templates in `raw/slurm_templates/` and exact commands in `raw/run_commands.txt`) and are committed directly under `raw/`. `bash verify.sh` rebuilds `data/results_t5.json` from `raw/` via `scripts/build_results_t5.py raw`, recompiles `src/ising_cnt.cpp` under `-Werror`, reruns the exact `2x2x2` brute-force selftest, reruns Theorems 1–4, the literature audit, the C++17 analytical cross-check, the 40 tamper tests, Markdown/leak checks, and SHA-256 manifest verification.

## License

Code (`src/`, `scripts/`, `verify.sh`) is licensed under Apache-2.0. Text and derived data (`README.md`, `proof.md`, `log.md`, `data/`, `trace/`) are licensed under CC BY 4.0. Zero third-party PDFs, `.tex` sources, or official benchmark files are redistributed.
