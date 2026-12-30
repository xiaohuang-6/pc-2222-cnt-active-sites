#!/bin/bash
#SBATCH -A m5446
#SBATCH -C cpu
#SBATCH -q shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 00:08:00
#SBATCH -J pc2222_pilot
#SBATCH -o ${WORK:-./work}/job_%j.out
#SBATCH -e ${WORK:-./work}/job_%j.err

set -euo pipefail
WORK=${WORK:-./work}
REPO=${REPO:-.}
BIN=$WORK/ising_cnt
OUT=$WORK/pilot_runs
mkdir -p "$OUT"

g++ -std=c++17 -O3 -Wall -Wextra -Werror -o "$BIN" "$REPO/src/ising_cnt.cpp"
"$BIN" --mode selftest > "$OUT/selftest.json"
echo "SELFTEST DONE $(date -Is)"

# Run TI uniform curve (L=32, D=28) and nucleation windows in parallel (max 16 procs)
CMDS="$WORK/pilot_cmds.txt"
: > "$CMDS"

# 1. TI uniform L=32, D=28 parallelized per lambda point (21 steps -> ~15s each!)
for idx in $(seq 0 20); do
  lam=$(python3 -c "print(f'{$idx/20:.4f}')")
  echo "$BIN --mode ti --L 32 --D 28 --T 3.0 --pattern uniform --single_lam $lam --h1_max 1.0 --eq 3000 --prod 16000 --blocks 8 --seed $((1100 + idx)) --out $OUT/ti32_p${idx}.json" >> "$CMDS"
done
# 2. TI uniform finite-size check L=24, D=20 parallelized (11 steps)
for idx in $(seq 0 10); do
  lam=$(python3 -c "print(f'{$idx/10:.4f}')")
  echo "$BIN --mode ti --L 24 --D 20 --T 3.0 --pattern uniform --single_lam $lam --h1_max 1.0 --eq 3000 --prod 16000 --blocks 8 --seed $((1200 + idx)) --out $OUT/ti24_p${idx}.json" >> "$CMDS"
done

# 3. Homogeneous nucleation at H/J = 0.38, L=24, D=24, periodic_z=1
for lo in $(seq 0 8 304); do
  hi=$((lo + 14))
  init=$((lo + 6))
  [ $lo -eq 0 ] && { hi=20; init=0; }
  eq=2000; prod=12000
  echo "$BIN --mode umbrella --L 24 --D 24 --periodic_z 1 --T 3.0 --H 0.38 --pattern uniform --op_mode 0 --n_lo $lo --n_hi $hi --n_init $init --eq $eq --prod $prod --sample_every 2 --blocks 8 --seed $((2000 + lo)) --out $OUT/hom_w${lo}.json" >> "$CMDS"
done

# 4. Uniform wall H1=0.0 (theta=90), H/J=0.38, L=24, D=20, HD=-0.5
for lo in $(seq 0 8 176); do
  hi=$((lo + 14))
  init=$((lo + 6)); [ $lo -eq 0 ] && { hi=20; init=0; }
  echo "$BIN --mode umbrella --L 24 --D 20 --periodic_z 0 --T 3.0 --H 0.38 --pattern uniform --h_bg 0.0 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 12000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((3000 + lo)) --out $OUT/u00_w${lo}.json" >> "$CMDS"
done

# 5. Uniform wall H1=0.4 (theta~58), H/J=0.38, L=24, D=20, HD=-0.5
for lo in $(seq 0 8 80); do
  hi=$((lo + 14))
  init=$((lo + 6)); [ $lo -eq 0 ] && { hi=20; init=0; }
  echo "$BIN --mode umbrella --L 24 --D 20 --periodic_z 0 --T 3.0 --H 0.38 --pattern uniform --h_bg 0.4 --HD -0.5 --op_mode 1 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 12000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((4000 + lo)) --out $OUT/u04_w${lo}.json" >> "$CMDS"
done

echo "TOTAL CMDS: $(wc -l < $CMDS)"
xargs -P 16 -I {} bash -c '{}' < "$CMDS"
echo "PILOT COMPLETE $(date -Is)"
