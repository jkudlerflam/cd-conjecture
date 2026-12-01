"""Truncated literal check of the charged wall.  Segment  [R^e] W [W R^n] W [W R^n] W  with the full
rule table of bond7w.py (port on every adjacent W W pair, hand-off, charged walls allowed to convert
and to walk), neutral walkers in their clock ground state.  The only truncation: a wall may sit at
most dmax sites from its home (dmax=1 keeps the leading leak processes).  As Db grows the g^2
one-body matrix must approach the inert-wall result (check_literal.py): only the block between
the active bits of the two cells survives, with the path-model ratios."""
import numpy as np, itertools, sys, json
import scipy.sparse as sp, scipy.sparse.linalg as spl
from bond7w import moves, port, diag, segment
from explore_path import T_path_full

def run(n, P, extra=1, dmax=1):
    nb = extra + 2*n
    pays = [tuple([0]*nb)] + [tuple(1 if j == i else 0 for j in range(nb)) for i in range(nb)]
    homes = [extra, extra + n + 2, extra + 2*n + 4]
    def ok(s):
        heads = [i for i, x in enumerate(s) if x in ('W', 'A', 'B')]
        return len(heads) == 5 and all(abs(heads[2*j] - homes[j]) <= dmax for j in range(3))
    Hc = -P['w0']*(np.eye(n+1, k=1) + np.eye(n+1, k=-1))
    ev, vec = np.linalg.eigh(Hc); v = np.abs(vec[:, 0]); E0 = 2*ev[0]
    Q = dict(P); Q['g'] = 1.0
    index = {}; order = []; stack = []; src = []
    for bits in pays:
        d = {}
        for pc in range(n+1):
            for pc1 in range(n+1):
                for t, amp in port(segment(n, extra, bits, pc, pc1), Q):
                    if t not in index: index[t] = len(order); order.append(t); stack.append(t)
                    d[index[t]] = d.get(index[t], 0.0) + amp*v[pc]*v[pc1]
        src.append(d)
    rows, cols, vals, rv, cv, vv = [], [], [], [], [], []
    while stack:
        s = stack.pop(); i = index[s]; na = s.count('A')
        for t, amp in moves(s, Q):
            if not ok(t): continue
            if t not in index: index[t] = len(order); order.append(t); stack.append(t)
            if t.count('A') != na: rv.append(index[t]); cv.append(i); vv.append(amp)
            else: rows.append(index[t]); cols.append(i); vals.append(amp)
    N = len(order)
    H = sp.coo_matrix((vals, (rows, cols)), shape=(N, N)).tocsr()
    V = sp.coo_matrix((vv, (rv, cv)), shape=(N, N)).tocsr()
    herm = max(abs(H - H.T).max(), abs(V - V.T).max())
    H = H + sp.diags(np.array([diag(s, Q) for s in order]) - E0)
    S = np.zeros((N, len(pays)))
    for a, d in enumerate(src):
        for i, amp in d.items(): S[i, a] = amp
    lu = spl.splu(sp.csc_matrix(H))
    X = lu.solve(S); VX = V @ X
    h2 = -VX.T @ lu.solve(VX)
    one = h2[1:, 1:] - h2[0, 0]*np.eye(nb)
    return one, N, herm, ev[0]

if __name__ == "__main__":
    np.set_printoptions(linewidth=200, precision=4)
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    dmax = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    extra = 1; out = []
    for Db in (50.0, 200.0, 800.0, 3200.0):
        P = dict(w0=1.0, lam=1.0, th=1.0, wt=1.0, w=1.0, g=1.0, Delta=4.0, D=6.0, Db=Db)
        one, N, herm, Ecl = run(n, P, extra, dmax)
        act = [extra + i for i in range(n-1)]; act1 = [extra + n + i for i in range(n-1)]
        T = one[np.ix_(act1, act)]                       # hop from active bits of cell c to active bits of cell c+1
        sc = abs(T).max()
        rest = one.copy(); rest[np.ix_(act1, act)] = 0; rest[np.ix_(act, act1)] = 0
        # path-model prediction: each charged walker replaces a neutral one, so Delta_eff = Delta - E_clock
        Tp = T_path_full(n, P['Delta'] - Ecl, P['D'], Db)[:n-1, :n-1]
        ratio_dev = abs(T/T[0, 0] - (Tp/Tp[0, 0]).T).max() if n > 2 else 0.0
        out.append(dict(Db=Db, states=N, hermiticity=float(herm), T00=float(T[0, 0]), T00_times_Db4=float(T[0, 0]*Db**4),
                        largest_other_entry_over_T00=float(abs(rest).max()/sc), ratio_deviation_from_path_model=float(ratio_dev)))
        print(out[-1]); sys.stdout.flush()
    json.dump(dict(n=n, dmax=dmax, extra=extra, rows=out), open('certificates/wall_leak_n%d_dmax%d.json' % (n, dmax), 'w'), indent=1)
