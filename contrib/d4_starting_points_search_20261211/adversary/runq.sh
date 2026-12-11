#!/bin/sh
# run a queue of dmrg_open jobs single-threaded: runq.sh LOG "name L chis [sw]" ...
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd /home/user/cd-conjecture/contrib/d4_starting_points_search_20261211/adversary
LOG=$1; shift
for job in "$@"; do python dmrg_open.py $job >> $LOG 2>&1; done
