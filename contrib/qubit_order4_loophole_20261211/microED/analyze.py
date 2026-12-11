"""Cyclic-order diagnostic on the exact effective Hamiltonian H_dC (from run_heff.py npz files).
usage: python analyze.py q L tag eps1 eps2 ... [--tuned]"""
import sys, json, numpy as np
from ed import Momentum, gaps
from common import in_P4, cyc_order
args = [a for a in sys.argv[1:] if not a.startswith('--')]; tuned = '--tuned' in sys.argv
q, L, tag = int(args[0]), int(args[1]), args[2]; epss = [float(x) for x in args[3:]]
m = 4 if q == 1 else 3
mom = Momentum(L)
mask = (1 << L) - 1
rotc = lambda r, j: int(((r << j) | (r >> (L-j))) & mask) if j % L else int(r)

def realspace(f):
    z = np.load(f)
    secs = {}
    for k in range(L//2+1):
        if 'H%d' % k in z:
            secs[k] = (z['H%d' % k], z['reps%d' % k], z['pers%d' % k])
            if 0 < k < L - k:
                H, r, p = secs[k]; secs[L-k] = (H.conj(), r, p)
    confs = sorted(set(rotc(r, j) for k in secs for r in secs[k][1] for j in range(L)))
    ci = {c: i for i, c in enumerate(confs)}
    Hr = np.zeros((len(confs),)*2, complex)
    for k, (H, reps, pers) in secs.items():
        V = np.zeros((len(confs), len(reps)), complex)
        for i, (r, p) in enumerate(zip(reps, pers)):
            for j in range(p):
                V[ci[rotc(r, j)], i] = np.exp(-2j*np.pi*k*j/L)/np.sqrt(p)
        Hr += V @ H @ V.conj().T
    return np.array(confs), Hr

N = lambda c: bin(int(c)).count('1')
res = {}
for eps in epss:
    confs, H = realspace('heff_q%d_L%d_eps%g_%s.npz' % (q, L, eps, tag))
    assert all(in_P4(c, L, q, tuned) for c in confs)
    o = np.array([cyc_order(c, L, m) for c in confs]); nn = np.array([N(c) for c in confs])
    herm = abs(H - H.conj().T).max()
    A = np.flatnonzero(o == 1); B = np.flatnonzero(o == -1)
    blk = abs(H[np.ix_(B, A)])
    i, j = np.unravel_index(blk.argmax(), blk.shape) if blk.size else (0, 0)
    r = dict(eps=eps, nconf=len(confs), nA=len(A), nB=len(B), herm=float(herm))
    if blk.size:
        r.update(maxAB=float(blk.max()), frobAB=float(np.linalg.norm(H[np.ix_(B, A)])),
                 argAB=[gaps(int(confs[A[j]]), L), gaps(int(confs[B[i]]), L)],
                 valAB=complex(H[B[i], A[j]]))
    # number-changing from distinct-residue N=3 configs
    D = np.flatnonzero(o != 0); NC = np.flatnonzero(nn != 3)
    nc = abs(H[np.ix_(NC, D)])
    if nc.size:
        a, b = np.unravel_index(nc.argmax(), nc.shape)
        r.update(maxNchange_from_distinct3=float(nc.max()),
                 argN=[gaps(int(confs[D[b]]), L), gaps(int(confs[NC[a]]), L)])
    # all N-changing elements, all particle-number-conserving residue-word-changing elements
    Nall = abs(H[nn[:, None] != nn[None, :]]).max()
    r['maxNchange_all'] = float(Nall)
    # eps^6 checks: single-particle hop by m, two-particle diagonal penalties
    ci = {int(c): i for i, c in enumerate(confs)}
    one = lambda x: ci[1 << x]; two = lambda g: ci[1 | (1 << g)]
    r['hop_m_over_eps6'] = complex(H[one(m), one(0)]/eps**6)
    r['hop1_over_eps6'] = complex(H[one(1), one(0)]/eps**6)
    ref = H[two(L//2), two(L//2)].real
    r['diag2_minus_ref_over_eps6'] = {g: float((H[two(g), two(g)].real - ref)/eps**6)
                                      for g in range(3, L//2) if (1 | (1 << g)) in ci}
    print(json.dumps(r, default=str), flush=True); res[eps] = r
if len(epss) > 1 and 'maxAB' in res[epss[0]]:
    for key in ('maxAB', 'frobAB', 'maxNchange_from_distinct3', 'maxNchange_all'):
        if key in res[epss[0]]:
            y = [res[e][key] for e in epss]
            p = np.polyfit(np.log(epss), np.log(y), 1)[0]
            print(key, 'log-log slope over eps', epss, '=', round(p, 3), ' local:',
                  [round(np.log(y[i+1]/y[i])/np.log(epss[i+1]/epss[i]), 3) for i in range(len(epss)-1)])
json.dump(res, open('analysis_q%d_L%d_%s.json' % (q, L, tag), 'w'), indent=1, default=str)
