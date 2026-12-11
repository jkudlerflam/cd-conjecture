#!/bin/bash
# usage: runjobs.sh jobsfile  (each line: m L x chis [sG] [content] [init]); 2 parallel single-thread workers
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
grep -v '^#' "$1" | xargs -P 2 -L 1 sh -c 'python3 lcm_dmrg.py "$@" >> data/log_$1_$2_$3.txt 2>&1; echo "$@ exit $?" >> data/jobs_done.txt; true' _
