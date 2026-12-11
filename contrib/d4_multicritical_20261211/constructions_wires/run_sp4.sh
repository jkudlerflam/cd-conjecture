#!/bin/bash
# Sp(4) line ring ED, L = 4, 8, 12; 4 parallel workers. ~30 min on 4 cores.
cd "$(dirname "$0")"
printf "%s\n" 0.397584 0.25 0.50 0.60 0.45 0.70 0.35 0.80 0.30 0.55 0.90 0.15 0.0 | \
  xargs -P 4 -I{} sh -c 'python3 sp4_ed.py {} 4 8 12 > data/sp4_{}.json 2> data/sp4_{}.log'
