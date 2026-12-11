"""[numerical] ED ground energy in every particle-number sector N=0..2L (mu=0, BC (-1)^(N-1))
for small rings; tests the HF prediction that the t^14 term changes the mu=0 filling."""
import json, time
import numpy as np
import ed, model as M

out = []
for L in [5, 6]:
    for tt in [0, 1e-4, 2e-4, 3e-4, 1e-3, 3e-3]:
        t0 = time.time()
        E = {N: float(ed.ground(L, N, tt)[0][0]) if N else 0.0 for N in range(0, 2 * L + 1)}
        Ngs = min(E, key=E.get)
        out.append(dict(L=L, t=tt, E_by_N=E, N_gs=Ngs, filling=Ngs / L, runtime_s=time.time() - t0))
        print(L, tt, Ngs, Ngs / L, flush=True)
json.dump(dict(status="[numerical] ED all-N scan", runs=out), open(M.HERE / "filling_scan.json", "w"), indent=1)
