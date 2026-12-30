#!/bin/bash
#SBATCH -A m5446
#SBATCH -C cpu
#SBATCH -q shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 00:08:00
#SBATCH -J pc2222_prodA
#SBATCH -o ${WORK:-./work}/job_%j.out
#SBATCH -e ${WORK:-./work}/job_%j.err

set -euo pipefail
WORK=${WORK:-./work}
REPO=${REPO:-.}
BIN=$WORK/ising_cnt
OUT=$WORK/pilot_runs
mkdir -p "$OUT"

[ -x "$BIN" ] || g++ -std=c++17 -O3 -Wall -Wextra -Werror -o "$BIN" "$REPO/src/ising_cnt.cpp"
CMDS="$WORK/prodA_cmds.txt"
: > "$CMDS"

# Uniform H1=0.2, 0.3, 0.5 at H/J=0.38, L=24, D=20
for lo in $(seq 0 8 128); do
  hi=$((lo + 14)); init=$((lo + 6)); [ $lo -eq 0 ] && { hi=20; init=0; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.38 --pattern uniform --h_bg 0.2 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 12000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((5100 + lo)) --out $OUT/u02_w${lo}.json" >> "$CMDS"
done
for lo in $(seq 0 8 104); do
  hi=$((lo + 14)); init=$((lo + 6)); [ $lo -eq 0 ] && { hi=20; init=0; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.38 --pattern uniform --h_bg 0.3 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 12000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((5200 + lo)) --out $OUT/u03_w${lo}.json" >> "$CMDS"
done
for lo in $(seq 0 8 64); do
  hi=$((lo + 14)); init=$((lo + 6)); [ $lo -eq 0 ] && { hi=22; init=0; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.38 --pattern uniform --h_bg 0.5 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 12000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((5300 + lo)) --out $OUT/u05_w${lo}.json" >> "$CMDS"
done

# Fine checkerboard 1x1 (h_bg=-0.4, h_site=+0.4, avg=0.0 -> theta_CB=90)
for lo in $(seq 0 8 168); do
  hi=$((lo + 14)); init=$((lo + 6)); [ $lo -eq 0 ] && { hi=20; init=0; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.38 --pattern checkerboard --h_bg -0.4 --h_site 0.4 --patch_w 1 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 12000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((5400 + lo)) --out $OUT/cb1_w${lo}.json" >> "$CMDS"
done

# Coarse checkerboard 4x4 (h_bg=-0.4, h_site=+0.4, avg=0.0 -> SAME theta_CB=90!)
for lo in $(seq 0 8 168); do
  hi=$((lo + 14)); init=$((lo + 6)); [ $lo -eq 0 ] && { hi=22; init=0; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.38 --pattern checkerboard --h_bg -0.4 --h_site 0.4 --patch_w 4 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 12000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((5500 + lo)) --out $OUT/cb4_w${lo}.json" >> "$CMDS"
done

echo "PRODA CMDS: $(wc -l < $CMDS)"
xargs -P 16 -I {} bash -c '{}' < "$CMDS"
echo "PRODA COMPLETE $(date -Is)"
