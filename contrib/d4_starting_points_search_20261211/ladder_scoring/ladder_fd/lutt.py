"""Luttinger zero-mode estimates of velocities in a content sector (k = 0 ground energies only).
usage: python3 lutt.py POINT L CONT PAIRS [phi=0.25] [nocharge]
  CONT  e.g. 033 (reference content);  PAIRS e.g. 12 or 01,02 : residue pairs (a,b) for label modes.
For each pair: Delta_s = E(n_a+1,n_b-1)+E(n_a-1,n_b+1)-2E,  C_s = d2E/dphi2 with species twist (+phi on a, -phi on b).
Charge (occupied residues R): Delta_c = E(n_R+1)+E(n_R-1)-2E, C_c with +phi on all of R.
Normalisation (bosonic Luttinger, E = pi v dN^2/(2KL) + vK phi^2/(2 pi L) per species; checked on hard-core bosons in
calib_ff.py, which gives v = v_F, K = 1):  v = L sqrt(Delta*C)/q, q = number of species touched (1 single species,
2 pair, |R| charge);  K = pi*L*C/(v*q).  NB: stored v,K in lutt_*.jsonl lines written before this fix used
sqrt(./2q); analysis recomputes v, K from the stored Delta, C.  Writes data/lutt_POINT.jsonl."""
import sys
from common import *
name, L, cs = sys.argv[1], int(sys.argv[2]), sys.argv[3]
pairs = [p for p in sys.argv[4].split(',')] if len(sys.argv) > 4 and sys.argv[4] != '-' else []
phi = float(sys.argv[5]) if len(sys.argv) > 5 else 0.25
M, t = model(name, L); m = M.m
c0 = np.array([int(ch) for ch in cs])
R = [a for a in range(m) if c0[a] > 0]
cache = {}
def E(c, ph=None):
    key = (tuple(c), None if ph is None else tuple(ph))
    if key not in cache:
        if min(c) < 0: return np.nan
        t0 = time.time()
        cache[key] = M.levels(tuple(int(x) for x in c), 0, k=1, phi=ph)[0] / t
        print('  E', ''.join(map(str, c)), ph, '%.7f' % cache[key], '%.0fs' % (time.time() - t0), flush=True)
    return cache[key]
def est(name_, plus, minus, phvec, q):
    D = E(plus) + E(minus) - 2 * E(c0)
    C = 2 * (E(c0, phvec) - E(c0)) / phi ** 2
    v = L * np.sqrt(max(D * C, 0)) / q; K = np.pi * L * C / (v * q) if v > 0 else np.nan
    return dict(mode=name_, Delta=D, C=C, v=v, K=K)
res = []
e = np.zeros(m); e[R] = 1
if 'nocharge' not in sys.argv:
    res.append(est('charge', c0 + e.astype(int), c0 - e.astype(int), np.where(e > 0, phi, 0.0), len(R)))
for p in pairs:
    a, b = int(p[0]), int(p[1])
    d = np.zeros(m, int); d[a] = 1; d[b] = -1
    ph = np.zeros(m); ph[a] = phi; ph[b] = -phi
    res.append(est('label%d%d' % (a, b), c0 + d, c0 - d, ph, 2))
for r in res: print(r, flush=True)
with open(os.path.join(OUT, 'lutt_%s.jsonl' % name), 'a') as f:
    f.write(json.dumps(dict(point=name, L=L, cont=cs, phi=phi, E0=E(c0), modes=res)) + '\n')
