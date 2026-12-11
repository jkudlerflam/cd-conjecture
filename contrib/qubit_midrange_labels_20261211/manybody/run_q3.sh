for r in 1.0 0.0 -1.0; do OMP_NUM_THREADS=1 python jc.py 3 6 36 $r 1 > logs/jc_q3_r${r}_s1.log 2>&1; done
for r in 1.0 0.0 -1.0; do OMP_NUM_THREADS=1 python jc.py 3 6 54 $r 1 2 > logs/jc_q3_r${r}_s1_mm2.log 2>&1; done
