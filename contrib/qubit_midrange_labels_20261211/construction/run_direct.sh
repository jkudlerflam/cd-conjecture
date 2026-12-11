export OMP_NUM_THREADS=1
for a in "3 13 1.0" "3 14 1.0" "3 15 1.0" "3 16 1.0" "3 16 0.5" "3 17 1.0" "1 14 1.0" "1 15 1.0" "1 16 1.0" "1 16 0.5" "1 17 1.0"; do
  set -- $a; python direct.py $1 $2 $3 8 > logs/direct_q$1_L$2_J$3.log 2>&1
done
