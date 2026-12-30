#!/bin/bash
#SBATCH -A m5446
#SBATCH -C cpu
#SBATCH -q shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 00:08:00
#SBATCH -J pc2222_prodC
#SBATCH -o ${WORK:-./work}/job_%j.out
#SBATCH -e ${WORK:-./work}/job_%j.err

set -euo pipefail
WORK=${WORK:-./work}
REPO=${REPO:-.}
BIN=$WORK/ising_cnt
OUT=$WORK/pilot_runs
mkdir -p "$OUT"

[ -x "$BIN" ] || g++ -std=c++17 -O3 -Wall -Wextra -Werror -o "$BIN" "$REPO/src/ising_cnt.cpp"
CMDS="$WORK/prodC_cmds.txt"
: > "$CMDS"

# 1. Periodic active-site array phi = 4/144 = 1/36 (op_mode=1 intensive per unit wall area) at L=12 and L=24 (finite-size check!)
for lo in $(seq 0 8 144); do
  hi=$((lo + 14)); init=$((lo + 6)); [ $lo -eq 0 ] && { hi=22; init=0; }
  echo "$BIN --mode umbrella --L 12 --D 20 --T 3.0 --H 0.38 --pattern array_patch --h_bg 0.0 --h_site 2.0 --patch_w 2 --period 12 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 12000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((7100 + lo)) --out $OUT/arr12_w${lo}.json" >> "$CMDS"
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.38 --pattern array_patch --h_bg 0.0 --h_site 2.0 --patch_w 2 --period 12 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 12000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((7200 + lo)) --out $OUT/arr24_w${lo}.json" >> "$CMDS"
done

# 2. Finite-size check on uniform neutral wall H1=0.0 at L=32, D=20
for lo in $(seq 0 8 168); do
  hi=$((lo + 14)); init=$((lo + 6)); [ $lo -eq 0 ] && { hi=22; init=0; }
  echo "$BIN --mode umbrella --L 32 --D 20 --T 3.0 --H 0.38 --pattern uniform --h_bg 0.0 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 1500 --prod 8000 --sample_every 2 --blocks 8 --seed $((7300 + lo)) --out $OUT/u00L32_w${lo}.json" >> "$CMDS"
done

# 3. Order-parameter connectivity check (18-neighbor vs 6-neighbor) on u00 (PC-2219 lesson: test two cluster definitions!)
for lo in $(seq 0 8 192); do
  hi=$((lo + 14)); init=$((lo + 6)); [ $lo -eq 0 ] && { hi=24; init=0; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.38 --pattern uniform --h_bg 0.0 --HD -0.5 --op_mode 1 --use_18nbr 1 --n_lo $lo --n_hi $hi --n_init $init --eq 1500 --prod 8000 --sample_every 2 --blocks 8 --seed $((7400 + lo)) --out $OUT/u00n18_w${lo}.json" >> "$CMDS"
done

# 4. Direct TI on patterned walls parallelized per lambda point (11 steps each!)
for idx in $(seq 0 10); do
  lam=$(python3 -c "print(f'{$idx/10:.4f}')")
  echo "$BIN --mode ti --L 24 --D 24 --T 3.0 --pattern checkerboard --h_bg -0.4 --h_site 0.4 --patch_w 1 --single_lam $lam --h1_max 0.4 --eq 2500 --prod 10000 --blocks 8 --seed $((7500 + idx)) --out $OUT/ticb1_p${idx}.json" >> "$CMDS"
  echo "$BIN --mode ti --L 24 --D 24 --T 3.0 --pattern array_patch --h_bg 0.0 --h_site 2.0 --patch_w 2 --period 12 --single_lam $lam --h1_max 2.0 --eq 2500 --prod 10000 --blocks 8 --seed $((7600 + idx)) --out $OUT/tiarr24_p${idx}.json" >> "$CMDS"
done

echo "PRODC CMDS: $(wc -l < $CMDS)"
xargs -P 16 -I {} bash -c '{}' < "$CMDS"
echo "PRODC COMPLETE $(date -Is)"
