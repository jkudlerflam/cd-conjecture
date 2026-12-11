#!/bin/sh
# runs the counterterm/locality analysis for every gadget (1 core); log in run_cancel.log
export OMP_NUM_THREADS=1
for a in "q3_heavy_R7 16 7" "q1_shell1_R6 16 6" "q1_heavy_R8 16 8" "q1_Rprime_swap02_R7 16 7" "q3_light_R5 16 5" "q3_shell1_R6 16 6" "q1_light_R6 16 6"; do
  set -- $a
  python cancel.py $1 $2 $3 > cancel_$1_L$2_R$3.out 2>&1
  tail -1 cancel_$1_L$2_R$3.out
done
