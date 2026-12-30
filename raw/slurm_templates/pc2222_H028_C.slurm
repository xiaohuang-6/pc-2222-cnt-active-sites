#!/bin/bash
#SBATCH -A m5446
#SBATCH -C cpu
#SBATCH -q shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 00:08:00
#SBATCH -J pc2222_H28C
#SBATCH -o ${WORK:-./work}/job_%j.out
#SBATCH -e ${WORK:-./work}/job_%j.err

set -euo pipefail
WORK=${WORK:-./work}
BIN=$WORK/ising_cnt
OUT=$WORK/h028_runs
mkdir -p "$OUT"
CMDS="$WORK/H28C_cmds.txt"
: > "$CMDS"

# 1. Fine 1x1 vs coarse 4x4 checkerboard at H/J=0.28 (EXACT theta_Young === 90.0 deg by Z2+shift symmetry!)
for lo in $(seq 0 10 240); do
  hi=$((lo + 18)); init=$((lo + 8)); [ $lo -eq 0 ] && { hi=22; init=0; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.28 --pattern checkerboard --h_bg -0.4 --h_site 0.4 --patch_w 1 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 10000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((31000 + lo)) --out $OUT/cb1_28_w${lo}.json" >> "$CMDS"
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.28 --pattern checkerboard --h_bg -0.4 --h_site 0.4 --patch_w 4 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 10000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((32000 + lo)) --out $OUT/cb4_28_w${lo}.json" >> "$CMDS"
done

# 2. Periodic active-site array phi=1/36 at L=12 and L=24 (intensive convergence check!)
for lo in $(seq 0 10 220); do
  hi=$((lo + 18)); init=$((lo + 8)); [ $lo -eq 0 ] && { hi=22; init=0; }
  echo "$BIN --mode umbrella --L 12 --D 20 --T 3.0 --H 0.28 --pattern array_patch --h_bg 0.0 --h_site 2.0 --patch_w 2 --period 12 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 10000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((33000 + lo)) --out $OUT/arr12_28_w${lo}.json" >> "$CMDS"
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.28 --pattern array_patch --h_bg 0.0 --h_site 2.0 --patch_w 2 --period 12 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 10000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((34000 + lo)) --out $OUT/arr24_28_w${lo}.json" >> "$CMDS"
done

# 3. Finite-size check u00 at L=32 and 18-neighbor OP check (PC-2219 lesson!)
for lo in $(seq 0 10 240); do
  hi=$((lo + 18)); init=$((lo + 8)); [ $lo -eq 0 ] && { hi=22; init=0; }
  echo "$BIN --mode umbrella --L 32 --D 20 --T 3.0 --H 0.28 --pattern uniform --h_bg 0.0 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 1500 --prod 8000 --sample_every 2 --blocks 8 --seed $((35000 + lo)) --out $OUT/u00L32_28_w${lo}.json" >> "$CMDS"
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.28 --pattern uniform --h_bg 0.0 --HD -0.5 --op_mode 1 --use_18nbr 1 --n_lo $lo --n_hi $hi --n_init $init --eq 1500 --prod 8000 --sample_every 2 --blocks 8 --seed $((36000 + lo)) --out $OUT/u00n18_28_w${lo}.json" >> "$CMDS"
done

echo "H28C CMDS: $(wc -l < $CMDS)"
xargs -P 16 -I {} bash -c '{}' < "$CMDS"
echo "H28C COMPLETE $(date -Is)"
