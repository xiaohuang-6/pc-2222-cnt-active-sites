#!/bin/bash
#SBATCH -A m5446
#SBATCH -C cpu
#SBATCH -q shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 00:08:00
#SBATCH -J pc2222_H28B
#SBATCH -o ${WORK:-./work}/job_%j.out
#SBATCH -e ${WORK:-./work}/job_%j.err

set -euo pipefail
WORK=${WORK:-./work}
BIN=$WORK/ising_cnt
OUT=$WORK/h028_runs
mkdir -p "$OUT"
CMDS="$WORK/H28B_cmds.txt"
: > "$CMDS"

# Strong localized active sites at H/J=0.28 on neutral background H_bg=0.0 (theta_0=90 deg, dG*_bg~15 kBT!)
# 1) 1x1, H_site=2.0
for lo in $(seq 0 10 220); do
  hi=$((lo + 18)); init=$((lo + 8)); [ $lo -eq 0 ] && { hi=22; init=1; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.28 --pattern single_patch --h_bg 0.0 --h_site 2.0 --patch_w 1 --HD -0.5 --op_mode 2 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 10000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((21000 + lo)) --out $OUT/sp1h2_28_w${lo}.json" >> "$CMDS"
done
# 2) 2x2, H_site=2.0
for lo in $(seq 0 10 200); do
  hi=$((lo + 18)); init=$((lo + 8)); [ $lo -eq 0 ] && { hi=24; init=4; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.28 --pattern single_patch --h_bg 0.0 --h_site 2.0 --patch_w 2 --HD -0.5 --op_mode 2 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 10000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((22000 + lo)) --out $OUT/sp2h2_28_w${lo}.json" >> "$CMDS"
done
# 3) 3x3, H_site=2.0
for lo in $(seq 0 10 180); do
  hi=$((lo + 18)); init=$((lo + 8)); [ $lo -eq 0 ] && { hi=26; init=9; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.28 --pattern single_patch --h_bg 0.0 --h_site 2.0 --patch_w 3 --HD -0.5 --op_mode 2 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 10000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((23000 + lo)) --out $OUT/sp3h2_28_w${lo}.json" >> "$CMDS"
done
# 4) 2x2, H_site=4.0
for lo in $(seq 0 10 200); do
  hi=$((lo + 18)); init=$((lo + 8)); [ $lo -eq 0 ] && { hi=24; init=4; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.28 --pattern single_patch --h_bg 0.0 --h_site 4.0 --patch_w 2 --HD -0.5 --op_mode 2 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 10000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((24000 + lo)) --out $OUT/sp2h4_28_w${lo}.json" >> "$CMDS"
done
# 5) 3x3, H_site=1.0
for lo in $(seq 0 10 180); do
  hi=$((lo + 18)); init=$((lo + 8)); [ $lo -eq 0 ] && { hi=26; init=9; }
  echo "$BIN --mode umbrella --L 24 --D 20 --T 3.0 --H 0.28 --pattern single_patch --h_bg 0.0 --h_site 1.0 --patch_w 3 --HD -0.5 --op_mode 2 --n_lo $lo --n_hi $hi --n_init $init --eq 2000 --prod 10000 --sample_every 2 --blocks 8 --measure_shape 1 --seed $((25000 + lo)) --out $OUT/sp3h1_28_w${lo}.json" >> "$CMDS"
done

echo "H28B CMDS: $(wc -l < $CMDS)"
xargs -P 16 -I {} bash -c '{}' < "$CMDS"
echo "H28B COMPLETE $(date -Is)"
