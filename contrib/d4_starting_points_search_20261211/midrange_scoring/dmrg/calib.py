"""c=1 calibration: single-residue sector with the like contact attraction removed (V(m-contact) -> 0), which is a
hard-core gas with hops by m (Luttinger liquid), unlike the s=1 single-residue sector itself, which is t x graph
Laplacian (Rokhsar-Kivelson / exclusion-process point, z=2, ground state = equal-weight superposition)."""
import sys, os, json, warnings, math
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dmrgrun import run
from occblock import BlockModel
from occmodel import params
res = []
for q, Ls, like in [(1, (32, 64, 96, 128), 4), (3, (36, 72, 108), 3)]:
    p = params(q); m, t = p['m'], p['t']; nu = {1: 8, 3: 6}[q]
    for L in Ls:
        N = L // nu; c = [0] * m; c[m - 1] = N
        for lab, ex in (('RK', None), ('LL', {like: 2 * t})):
            M = BlockModel(q, L, J=0.0, U=5.0, extra_V=ex)
            r, psi, _ = run(q, L, c, 0.0, model=M, chis=(64, 128), E_tol=1e-10, max_sweeps=10)
            S = r['S']; smid = S[len(S) // 2] if len(S) % 2 else S[len(S) // 2 - 1]
            res.append(dict(q=q, L=L, N=N, kind=lab, E_t=r['E'] / t, Smid=smid, S=S))
            print(q, L, lab, round(r['E'] / t, 6), round(smid, 4), flush=True)
json.dump(res, open('data/calib_single.json', 'w'))
for q in (1, 3):
    for lab in ('RK', 'LL'):
        pts = [(x['L'], x['Smid']) for x in res if x['q'] == q and x['kind'] == lab]
        for (L1, S1), (L2, S2) in zip(pts, pts[1:]):
            print(f'q={q} {lab} L {L1}->{L2}: c_mid = {6 * (S2 - S1) / math.log(L2 / L1):.2f}')
