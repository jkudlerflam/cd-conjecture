"""lam=0.5 (M1, mobile defects): resolve the k=2pi/J levels (nev=3) to see
which one is the current mode (J*dE -> 2 pi v) and which is the gapped defect
branch; recompute v and c with the identified mode.  -> lam05_k1.json
[numerical]  Claude Opus 5.5 subagent, 2026-12-11."""
import json
import numpy as np
from ed_core import Sector, lowest
from models import model_M1, full_terms
from run_nonpert import CONFIGS
from cft_fit import casimir_c
m = model_M1(**CONFIGS['M1_lam0.5']['par'])
D = json.load(open('data_M1_lam0.5.json'))
out = {}
for J in (8, 10, 12, 14, 16):
    e = lowest(Sector(J, 3, m['q'], J // 2, 1), full_terms(m), nev=3)
    E0 = D['full'][str(J)]['E0']
    out[J] = dict(Ek1_levels=e.tolist(), J_gap_over_2pi=((e - E0) * J / (2 * np.pi)).tolist(),
                  gap=(e - E0).tolist(), E0=E0)
    print(J, out[J], flush=True)
json.dump(out, open('lam05_k1.json', 'w'), indent=1)
