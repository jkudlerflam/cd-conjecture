#!/bin/bash
# adversary sweep of literal Hamiltonians; one JSON line per run in sweep.jsonl
cd "$(dirname "$0")"
run(){ timeout 1500 python3 literal_ham.py "$@" >> sweep.jsonl 2>>sweep.err || echo "{\"failed\": \"$*\"}" >> sweep.jsonl; }
for kind in random weak projector diag heis; do
 for K in 0.01 1.0; do
  for L in 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22; do run 2 $L $K $kind 11; done
  for L in 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22; do run 3 $L $K $kind 12; done
  for L in 10 11 12 13 14 15 16 17 18 19 20 21 22; do run 4 $L $K $kind 13; done
  for L in 10 12 14 15 16 18 20 21 22; do run 5 $L $K $kind 14; run 6 $L $K $kind 15; done
  for L in 12 13 15 18 20 22; do run 7 $L $K $kind 16; run 8 $L $K $kind 17; done
 done
done
# sub-alphabet bonds inside the d=7, d=8 codes
for sub in 2 3; do for L in 12 18 22; do run 7 $L 0.2 random 21 $sub; run 8 $L 0.2 random 22 $sub; done; done
# biggest rings
run 3 24 0.05 random 31; run 3 24 0.05 weak 32; run 2 24 0.05 random 33; run 2 24 0.05 weak 34
run 8 24 0.05 random 35; run 7 24 0.05 random 36; run 4 24 0.05 random 37; run 6 23 0.05 random 38; run 6 24 0.05 random 39
echo DONE >> sweep.err
