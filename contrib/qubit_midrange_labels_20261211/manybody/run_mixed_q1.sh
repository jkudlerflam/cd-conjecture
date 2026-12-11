for L in 16 24 40 48; do OMP_NUM_THREADS=1 python mixed.py 1 8 $L None 1 2.5,3,4,6,8,12 > logs/mixed_q1_L${L}_s1.log 2>&1; done
for L in 16 24 32 40 48; do OMP_NUM_THREADS=1 python mixed.py 1 8 $L None -1 2.5,3,4,6,8,12 > logs/mixed_q1_L${L}_s-1.log 2>&1; done
