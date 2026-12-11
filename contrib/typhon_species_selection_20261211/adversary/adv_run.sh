#!/bin/bash
# Typhon wrapper for the adversary checks (runs from src/).  Usage: bash .../adv_run.sh A|B|test
set -euo pipefail
D=contrib/typhon_species_selection_20261211/adversary
R=${TYPHON_RESULTS:-../results}; mkdir -p "$R"
P="python $D/adv_ed.py"
case $1 in
test)
  $P energies --n 3 --N 6 --out "$R/test.jsonl"
  $P energies --n 2 --N 9 --out "$R/test.jsonl"
  $P momentum --n 3 --N 6 --out "$R/test.jsonl"
  ;;
A)
  $P lp --table $D/energies_table.json --out "$R/lp.jsonl"
  $P energies --n 4 --N 12 --out "$R/ring.jsonl"
  for N in 5 7 9 11 13; do $P energies --n 2 --N $N --out "$R/ring_n2_odd.jsonl"; done
  $P energies --n 6 --N 10 --contents "2,2,2,2,2,0;2,2,2,2,1,1" --out "$R/ring.jsonl"
  for s in 3:12 3:15 4:12 5:10 6:10 2:12; do $P energies --n ${s%:*} --N ${s#*:} --bc obc --out "$R/obc.jsonl"; done
  for s in 3:9 3:12 4:8 4:12 5:10 6:10 3:15; do $P momentum --n ${s%:*} --N ${s#*:} --out "$R/momentum.jsonl"; done
  ;;
B)
  $P energies --n 7 --N 12 --contents "2,2,2,2,2,2,0;2,2,2,2,2,1,1" --out "$R/ring_big.jsonl"
  $P energies --n 4 --N 16 --contents "6,6,4,0;6,5,5,0;6,6,2,2" --out "$R/ring_big.jsonl"
  $P energies --n 3 --N 18 --contents "10,8,0;9,9,0;6,6,6" --out "$R/ring_big.jsonl"
  ;;
esac
