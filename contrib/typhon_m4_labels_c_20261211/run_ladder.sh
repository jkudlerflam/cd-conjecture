#!/bin/bash
# Production wrapper (from src/): one J, one c3, one chi ladder, several sizes run one after another.
# usage: bash run_ladder.sh TAG J C3 CHIS SECTORS L1:HOURS1 [L2:HOURS2 ...]
#   HOURS = wall-clock budget for that size, counted from this (re)start; m4c_dmrg.py stops the chi ladder when the
#   next stage is predicted to overrun it.  Results: $TYPHON_RESULTS/TAG_L<L>.json (rewritten after every chi stage),
#   logs alongside (appended).
# Checkpoints (since 2026-12-11 v2): $HOME/cd-conjecture/ckpt/m4labels_20261211/TAG_L<L>.pkl, written after every
#   finished (chi, sector) stage.  To resume after a time-out/kill, resubmit the same recipe under a new run name
#   (same TAG, J, C3, CHIS, SECTORS; drop finished sizes, give the remaining hours): each size continues from its last
#   finished stage.  A changed CHIS or SECTORS list makes m4c_dmrg.py refuse the checkpoint (fingerprint mismatch).
set -uo pipefail
D=contrib/typhon_m4_labels_c_20261211
R="${TYPHON_RESULTS:-../results}"; mkdir -p "$R"
CK=$HOME/cd-conjecture/ckpt/m4labels_20261211; mkdir -p "$CK"
TAG=$1; J=$2; C3=$3; CHIS=$4; SECT=$5; shift 5
echo "threads OMP=$OMP_NUM_THREADS MKL=${MKL_NUM_THREADS:-} cpus=${SLURM_CPUS_PER_TASK:-} ckpt_dir=$CK"
for LH in "$@"; do
  L=${LH%%:*}; H=${LH##*:}
  python $D/m4c_dmrg.py --L "$L" --J "$J" --c3 "$C3" --sectors "$SECT" --chis "$CHIS" --bs 8 \
      --max-sweeps 12 --E-tol 1e-8 --mixer-off-after 6 --budget-hours "$H" --out "$R/${TAG}_L${L}.json" \
      --ckpt "$CK/${TAG}_L${L}.pkl" 2>&1 | tee -a "$R/${TAG}_L${L}.log"
  echo "L=$L exit=${PIPESTATUS[0]} $(date -u +%FT%TZ)"
done
python $D/analyze_c.py "$R" > "$R/${TAG}_analysis.txt" 2>&1 || true
