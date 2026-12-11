for L in 18 24 30 36 42 48; do OMP_NUM_THREADS=1 python mixed.py 3 6 $L 1.0 1 1.5,2,3,5,8 > logs/mixed_q3_L${L}_r1_s1.log 2>&1; done
for r in 0.0 -1.0; do for L in 24 30 36 42; do OMP_NUM_THREADS=1 python mixed.py 3 6 $L $r 1 2,3,5,8 > logs/mixed_q3_L${L}_r${r}_s1.log 2>&1; done; done
