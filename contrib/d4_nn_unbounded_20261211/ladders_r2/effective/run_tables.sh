#!/bin/bash
# regenerate the two-body coupling tables (data/tb_*.txt)
K4=$(python3 -c "
import json
print(json.dumps([dict(tau=tau,W=W,lam_like=lam) for tau in (0.1,0.3,1,3) for W in (0,10,1000) for lam in (0,1,3,10,1000)]))")
OMP_NUM_THREADS=1 python3 twobody_table.py 4 "$K4" 300 > data/tb_table_m4.txt 2>&1
K=$(python3 -c "
import json
print(json.dumps([dict(tau=tau,W=W,lam_like=lam) for tau in (0.1,0.3,1,3) for W,lam in ((0,0),(1000,0),(1000,10),(1000,1000))]))")
for m in 5 6; do OMP_NUM_THREADS=1 python3 twobody_table.py $m "$K" 300 > data/tb_table_m${m}_literal.txt 2>&1; done
K=$(python3 -c "
import json
print(json.dumps([dict(tau=tau,W=1000,lam_like=lam,lam_un=lu) for tau in (0.1,0.3,1) for lam in (10,1000) for lu in (-1,-2,-3)]))")
OMP_NUM_THREADS=1 python3 twobody_table.py 4 "$K" 300 > data/tb_table_m4_lamun.txt 2>&1
K3=$(python3 -c "
import json
print(json.dumps([dict(tau=1,W=10,Vp=V,Vm=V,X=-2) for V in (-1.8,-2.0,-2.1,-2.2,-2.25,-2.28)]+[dict(tau=tau,W=W) for tau in (0.3,1,3) for W in (0,10,1000)]))")
OMP_NUM_THREADS=1 python3 twobody_table.py 3 "$K3" 400 > data/tb_table_m3.txt 2>&1
