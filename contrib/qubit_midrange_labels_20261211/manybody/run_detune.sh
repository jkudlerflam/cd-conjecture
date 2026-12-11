for L in 24 32 40; do
 OMP_NUM_THREADS=1 python detune.py 1 8 $L Dm 0,0.5,1,2,4 > logs/detune_q1_L${L}_Dm.log 2>&1
 OMP_NUM_THREADS=1 python detune.py 1 8 $L flat 0.25,0.5,0.75,0.9,1 > logs/detune_q1_L${L}_flat.log 2>&1
 OMP_NUM_THREADS=1 python detune.py 1 8 $L flat57 0.25,0.5,0.75,1,1.5 > logs/detune_q1_L${L}_flat57.log 2>&1
done
for L in 24 30 36; do
 OMP_NUM_THREADS=1 python detune.py 3 6 $L Dm 0,0.25,0.5,1,2 > logs/detune_q3_L${L}_Dm.log 2>&1
 OMP_NUM_THREADS=1 python detune.py 3 6 $L flat 0.25,0.5,0.75,0.9,1 > logs/detune_q3_L${L}_flat.log 2>&1
done
