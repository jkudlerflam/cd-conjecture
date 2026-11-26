#!/bin/bash
# worker.sh <threads> <tag> <tag> ... : runs cfgs in sequence
cd "$(dirname "$0")"; T=$1; shift
export MKL_NUM_THREADS=$T OMP_NUM_THREADS=$T
for t in "$@"; do nice -n 5 ~/opt/anaconda3/bin/python run_fam.py cfg/$t.json out >> out/$t.log 2>&1; done
