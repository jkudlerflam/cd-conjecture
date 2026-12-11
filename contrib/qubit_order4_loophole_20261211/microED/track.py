"""Track individual cyclic-order-changing elements of H_dC over eps; fit c*eps^p.
usage: python track.py q L tag eps1 eps2 ..."""
import sys, json, numpy as np
from ed import gaps
from common import cyc_order
q, L, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; epss = [float(x) for x in sys.argv[4:]]
m = 4 if q == 1 else 3; mask = (1 << L)-1
rotc = lambda r, j: int(((r << j) | (r >> (L-j))) & mask) if j % L else int(r)
def realspace(f):
    z = np.load(f); secs = {}
    for k in range(L//2+1):
        if 'H%d' % k in z:
            secs[k] = (z['H%d' % k], z['reps%d' % k], z['pers%d' % k])
            if 0 < k < L-k: secs[L-k] = (secs[k][0].conj(),) + secs[k][1:]
    confs = sorted(set(rotc(r, j) for k in secs for r in secs[k][1] for j in range(L)))
    ci = {c: i for i, c in enumerate(confs)}; Hr = np.zeros((len(confs),)*2, complex)
    for k, (H, reps, pers) in secs.items():
        V = np.zeros((len(confs), len(reps)), complex)
        for i, (r, p) in enumerate(zip(reps, pers)):
            for j in range(p): V[ci[rotc(r, j)], i] = np.exp(-2j*np.pi*k*j/L)/np.sqrt(p)
        Hr += V @ H @ V.conj().T
    return np.array(confs), Hr
data = {}
for e in epss:
    confs, H = realspace('heff_q%d_L%d_eps%g_%s.npz' % (q, L, e, tag))
    o = np.array([cyc_order(c, L, m) for c in confs])
    A = np.flatnonzero(o == 1); B = np.flatnonzero(o == -1)
    for a in A:
        for b in B:
            # canonical key: translate so that the A config's first particle at 0
            ca, cb = int(confs[a]), int(confs[b]); sh = (ca & -ca).bit_length()-1
            key = (rotc(ca, L-sh), rotc(cb, L-sh))
            data.setdefault(key, {})[e] = data.get(key, {}).get(e, 0) + 0  # placeholder
            data[key][e] = max(abs(H[b, a]), data[key].get(e, 0))
rows = []
for key, d in data.items():
    if len(d) < len(epss): continue
    y = np.array([d[e] for e in epss])
    if y.max() < 1e-30: continue
    p = np.polyfit(np.log(epss[:2]), np.log(y[:2]), 1)[0]
    occ = lambda c: [j for j in range(L) if c >> j & 1]
    rows.append(dict(A=occ(key[0]), B=occ(key[1]), gapsA=gaps(key[0], L)[1], gapsB=gaps(key[1], L)[1],
                     vals=list(map(float, y)), slope_smallest_eps=float(p)))
rows.sort(key=lambda r: -r['vals'][0])
for r in rows[:12]:
    print(r)
json.dump(rows, open('track_q%d_L%d_%s.json' % (q, L, tag), 'w'), indent=1)
