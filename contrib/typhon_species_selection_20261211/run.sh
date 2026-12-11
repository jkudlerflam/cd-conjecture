#!/bin/bash
# Typhon wrapper (runs from src/). Usage:
#   bash contrib/typhon_species_selection_20261211/run.sh smoke
#   bash contrib/typhon_species_selection_20261211/run.sh n:N[,n:N...] [i/k] [ncv]
# Energies of every content go to $TYPHON_RESULTS/energies_n{n}_N{N}[_s{i}of{k}].jsonl (resumable);
# unsharded specs are also combined into $TYPHON_RESULTS/pr8_summary.jsonl (Dc_lin, Dc_one, n^2 Dc).
set -euo pipefail
D=contrib/typhon_species_selection_20261211
REF=contrib/d4_nn_unbounded_20261211/overlap_r6/manybody/data/heis_pr8.jsonl
R=${TYPHON_RESULTS:-../results}; mkdir -p "$R"
if [[ $1 == smoke ]]; then
  files=()
  for s in 2:8 3:9 3:12 3:15 4:8 4:12 5:10 6:6 7:7 8:8; do
    f="$R/energies_n${s%:*}_N${s#*:}.jsonl"; files+=("$f")
    python "$D/pr8_big.py" energies --n "${s%:*}" --N "${s#*:}" --out "$f" > /dev/null
  done
  python "$D/pr8_big.py" combine "${files[@]}" --ref "$REF" --out "$R/pr8_summary.jsonl"
  python "$D/pr8_big.py" bench --counts 6,6,5 --threads 1,2,4 --reps 5 --out "$R/bench.jsonl"
  exit 0
fi
shard=${2:-0/1}; ncv=${3:-20}; tag=""; [[ $shard != 0/1 ]] && tag="_s${shard%/*}of${shard#*/}"
files=()
for s in ${1//,/ }; do
  f="$R/energies_n${s%:*}_N${s#*:}${tag}.jsonl"; files+=("$f")
  python "$D/pr8_big.py" energies --n "${s%:*}" --N "${s#*:}" --shard "$shard" --ncv "$ncv" --out "$f"
done
if [[ $shard == 0/1 ]]; then
  python "$D/pr8_big.py" combine "${files[@]}" --ref "$REF" --out "$R/pr8_summary.jsonl"
fi
