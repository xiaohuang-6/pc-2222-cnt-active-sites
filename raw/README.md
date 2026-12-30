# Raw Theorem 5 Inputs (3D Simple-Cubic Ising Lattice-Gas Monte Carlo)

This directory contains the complete per-window umbrella-sampling histograms, thermodynamic-integration (TI) outputs, exact `2x2x2` selftest output, exact run commands, and sanitized Slurm job templates needed to rebuild `data/results_t5.json` directly from the repository with zero external files.

## Layout

- `pilot_runs/` (`99` JSON files):
  - `selftest.json`: exact `2x2x2` brute-force enumeration vs `3M`-sweep MC verification.
  - `ti32_p*.json`, `ti24_p*.json`: uniform-wall thermodynamic integration (`L=32, D=28` and `L=24, D=20`, `H1/J = 0.00..1.00` in steps of `0.05`).
  - `ticb1_p*.json`: `1x1` checkerboard `Z2`+shift symmetry TI check.
  - `tiarr24_p*.json`: periodic `2x2` active-site array exact site-integrated TI (`H_s/J = 0..2.0`).
  - `cb1_w*.json`, `cb4_w*.json`: supplementary `H/J = 0.38` checkerboard umbrella windows.
- `h028_runs/` (`332` JSON files):
  - All `14` production `H/J = 0.28` umbrella-sampling cases (`hom28`, `u00_28`, `u00L32_28`, `u00n18_28`, `u02_28`, `cb1_28`, `cb4_28`, `arr12_28`, `arr24_28`, `sp1h2_28`, `sp2h2_28`, `sp2h4_28`, `sp3h1_28`, `sp3h2_28`), each containing full per-window `hist`, `blk_hist` (8 independent blocks), `hist_all`, `n_all_samples`, `acc_rate`, `seed`, `n_lo`, `n_hi`, and cluster `shape` descriptors.
- `run_commands.txt`: Exact sanitized command line (window bounds, `--eq`, `--prod`, `--sample_every`, `--blocks`, `--seed`, lattice & pattern flags) for every one of the `431` JSON files. Zero seed or window-bound mismatches against the JSON files.
- `slurm_templates/`: Sanitized Slurm batch templates (`pc2222_pilot.slurm`, `pc2222_prodA.slurm`, `pc2222_prodC.slurm`, `pc2222_H028_A.slurm`, `pc2222_H028_B.slurm`, `pc2222_H028_C.slurm`) used on NERSC Perlmutter CPU nodes (`-A m5446 -C cpu -q shared`).

## Notes on Provenance

- Binary built via: `g++ -std=c++17 -O3 -Wall -Wextra -Werror -o ising_cnt src/ising_cnt.cpp`.
- `h028_runs/sp2h4_28_w0.json`: the original `seed=24000` run exhibited a steric-neighbor-blocking transient (`acc_rate=0.0665`, non-stationary `b0..b7`) caught by our global 345-window `acc_rate` audit and was replaced by the stationary rerun `--seed 24007` (`acc_rate=0.0834`). Both `run_commands.txt` and `h028_runs/sp2h4_28_w0.json` record `--seed 24007`.
- Rebuild `data/results_t5.json` directly:

```bash
python3 -B scripts/build_results_t5.py raw
```

(Also invoked automatically inside `bash verify.sh`.)
