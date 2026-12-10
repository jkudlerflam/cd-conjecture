#!/bin/bash
# adversary sweep of literal Hamiltonians; one JSON line per run in sweep.jsonl
cd "$(dirname "$0")"
run(){ timeout 900 python3 literal_ham.py "$@" >> sweep.jsonl 2>>sweep.err || echo "{\"failed\": \"$*\"}" >> sweep.jsonl; }
part1(){ for kind in random weak projector heis diag; do for K in 0.01 1.0; do
  for L in 6 7 8 9 10 11 12 13 14 15 16 17 18; do run 2 $L $K $kind 11; done
  for L in 8 9 10 11 12 13 14 15 16 17 18; do run 3 $L $K $kind 12; done
  for L in 10 11 12 13 14 15 16 17 18; do run 4 $L $K $kind 13; done
 done; done; }
part2(){ for kind in random weak projector heis diag; do for K in 0.01 1.0; do
  for L in 10 12 13 14 15 16 17 18; do run 5 $L $K $kind 14; run 6 $L $K $kind 15; done
  for L in 12 13 15 16 17 18; do run 7 $L $K $kind 16; run 8 $L $K $kind 17; done
 done; done
 for sub in 2 3; do for L in 12 17 18; do run 7 $L 0.2 random 21 $sub; run 8 $L 0.2 random 22 $sub; done; done; }
part3(){ run 3 20 0.05 random 31; run 3 19 0.05 heis 32; run 4 21 0.05 weak 37; run 8 20 0.05 random 35; run 2 19 0.05 projector 34; }
part1 & part2 & part3 & wait
echo DONE >> sweep.err
