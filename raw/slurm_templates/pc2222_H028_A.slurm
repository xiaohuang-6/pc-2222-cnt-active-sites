#!/bin/bash
#SBATCH -A m5446
#SBATCH -C cpu
#SBATCH -q shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 00:08:00
#SBATCH -J pc2222_H28A
#SBATCH -o ${WORK:-./work}/job_%j.out
#SBATCH -e ${WORK:-./work}/job_%j.err

set -euo pipefail
WORK=${WORK:-./work}
BIN=$WORK/ising_cnt
OUT=$WORK/h028_runs
mkdir -p "$OUT"
CMDS="$WORK/H28A_cmds.txt"
: > "$CMDS"

# 1. Homogeneous nucleation at H/J=0.28, L=24, D=24, pbc_z=1 (step 12, width 20 -> 40 windows)
for lo in $(seq 0 12 468); do
  hi=$((lo + 20)); init=$((lo + 10)); [ $lo -eq 0 ] && { hi=20; init=0; }
  echo "$BIN --mode umbrella --L 24 --D 24 --periodic_z 1 --T 3.0 --H 0.28 --pattern uniform --op_mode 0 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 10000 --sample_every 2 --blocks 8 --seed $((11000 + lo)) --out $OUT/hom28_w${lo}.json" >> "$CMDS"
done

# 2. Uniform wall H1=0.0 (theta=90 deg), L=24, D=20
for lo in $(seq 0 10 250); do
  hi=$((lo + 18)); init=$((lo + 8)); [ $lo -eq 0 ] && { hi=22; init=0; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.28 --pattern uniform --h_bg 0.0 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 12000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((12000 + lo)) --out $OUT/u00_28_w${lo}.json" >> "$CMDS"
done

# 3. Uniform wall H1=0.2 (theta~74.6 deg), L=24, D=20
for lo in $(seq 0 10 160); do
  hi=$((lo + 18)); init=$((lo + 8)); [ $lo -eq 0 ] && { hi=22; init=0; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.28 --pattern uniform --h_bg 0.2 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 12000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((13000 + lo)) --out $OUT/u02_28_w${lo}.json" >> "$CMDS"
done

# 4. Uniform wall H1=0.3 (theta~66.6 deg), L=24, D=20
for lo in $(seq 0 8 104); do
  hi=$((lo + 16)); init=$((lo + 7)); [ $lo -eq 0 ] && { hi=22; init=0; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.28 --pattern uniform --h_bg 0.3 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 12000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((14000 + lo)) --out $OUT/u03_28_w${lo}.json" >> "$CMDS"
done

echo "H28A CMDS: $(wc -l < $CMDS)"
xargs -P 16 -I {} bash -c '{}' < "$CMDS"
echo "H28A COMPLETE $(date -Is)"
