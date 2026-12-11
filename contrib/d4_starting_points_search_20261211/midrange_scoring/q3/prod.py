"""Ring ED production.  usage: python prod.py L N Js(comma) [twist]  -> data/ed_L{L}_N{N}.json
For every partition (n0>=n1>=n2) of N (all compositions are S3-equivalent on rings: T maps residue r->r+1,
reflection maps (n0,n1,n2)->(n0,n2,n1)): lowest 3 k=0 levels at each J (Js=J).
With 'twist': species-twist stiffness matrix C_ab (phi=0.2, total flux) for the balanced-ish, the lowest, the best
two-residue partition and the one-step imbalance of the balanced-ish one."""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from red import Sector, partitions
L, N = int(sys.argv[1]), int(sys.argv[2]); Js = [float(x) for x in sys.argv[3].split(',')]
twist = 'twist' in sys.argv; PHI = 0.2
out = f'data/ed_L{L}_N{N}.json'
rec = dict(L=L, N=N, phi=PHI, E={}, dim={}, stiff={})
if os.path.exists(out): rec = json.load(open(out))
t0 = time.time()
def key(c): return ''.join(map(str, c)) if max(c) < 10 else ','.join(map(str, c))
secs = {}
for c in partitions(N):
    S = Sector(L, c); k = key(c); rec['dim'][k] = S.n
    for J in Js:
        w, v = S.levels(J, k=3)
        rec['E'].setdefault(str(J), {})[k] = [float(x) for x in w]
    print(L, N, c, 'dim', S.n, ' '.join('%s:%.6f' % (J, rec['E'][str(J)][k][0]) for J in Js), '%.0fs' % (time.time() - t0), flush=True)
    secs[c] = S if S.n < 3_000_000 else None
    json.dump(rec, open(out, 'w'))
if twist:
    b = N // 3; r = N - 3 * b; bal = tuple(sorted([b + (1 if i < r else 0) for i in range(3)], reverse=True))
    one = tuple(sorted([bal[0] + 1, bal[1], bal[2] - 1], reverse=True))
    for J in Js:
        E = rec['E'][str(J)]
        cs = {bal, one}
        cs.add(min(partitions(N), key=lambda c: E[key(c)][0]))
        cs.add(min([c for c in partitions(N) if c[2] == 0 and c[1] > 0], key=lambda c: E[key(c)][0]))
        for c in cs:
            S = secs[c] or Sector(L, c)
            e0, v0 = S.levels(J, k=1)
            e0 = e0[0]; v0 = v0.astype(complex)
            def Ep(ph): return float(S.levels(J, phi=ph, k=1, v0=v0)[0][0])
            ea = [Ep(PHI * np.eye(3)[a]) for a in range(3)]
            C = np.zeros((3, 3))
            for a in range(3):
                C[a, a] = 2 * (ea[a] - e0) / PHI**2
                for bb in range(a + 1, 3):
                    eab = Ep(PHI * (np.eye(3)[a] + np.eye(3)[bb]))
                    C[a, bb] = C[bb, a] = (eab - ea[a] - ea[bb] + e0) / PHI**2
            u = np.ones(3) / np.sqrt(3); Pm = np.eye(3) - np.outer(u, u)
            lab = np.linalg.eigvalsh(Pm @ C @ Pm)[1:]   # two label-plane eigenvalues (drop the zero of the projector)
            rec['stiff'].setdefault(str(J), {})[key(c)] = dict(C=C.tolist(), LC=(L * C).tolist(), charge=float(u @ C @ u),
                                                              label_eigs=sorted(lab.tolist()), eigs=np.linalg.eigvalsh(C).tolist())
            print('stiff', L, N, J, c, 'L*Ccharge %.4f  L*label %s' % (L * u @ C @ u, np.round(L * np.array(sorted(lab)), 4)), '%.0fs' % (time.time() - t0), flush=True)
            json.dump(rec, open(out, 'w'))
rec['sec'] = round(time.time() - t0, 1); json.dump(rec, open(out, 'w'))
