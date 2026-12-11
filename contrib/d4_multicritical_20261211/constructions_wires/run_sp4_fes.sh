#!/bin/bash
# iDMRG FES on the Sp(4) line, 4-site cell, chi = 32..192.  ~15-25 min per point on one core.
cd "$(dirname "$0")"
printf "%s\n" 0.397584 0.50 0.60 0.75 | \
  xargs -P 4 -I{} sh -c 'python3 fes_run.py sp4 {} 4 32 64 128 192 > data/fes_sp4_{}.json 2> data/fes_sp4_{}.log'
