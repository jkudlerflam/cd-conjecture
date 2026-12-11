import time, sys
from wmps import run, build_model
q, L = 1, 128
t0 = time.time(); M, s = build_model(q, L, J=0.1, J2=0.1); print('build', time.time()-t0, 'MPO chi', max(M.H_MPO.chi), flush=True)
t0 = time.time()
o, psi, _ = run(q, L, (4, 4, 4, 4), chis=(64, 128), J=0.1, J2=0.1, sweeps=10)
for r in o: print(r['chi'], r['E'], r['chi_used'], r['trunc'], max(r['S']))
print('time', time.time()-t0)
