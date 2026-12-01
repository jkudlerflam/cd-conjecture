"""The seven-letter 'wall-walker' bond, literal rules, and a brute-force second-order
(in the port) reduction on a short open segment.

Letters: L0 L1 R0 R1 W A B.   Ground pattern:  W W R^n  (a static wall head, a walker head, n data).
Off-diagonal two-site rules (plus Hermitian conjugates), sA(a)=(-1)^a, sB(a)=1:
  (1) neutral walk     W R_a  -> L_a W      -w0
  (2) port             W W    -> A B  (-lam),   W W -> B A (+lam)
  (3) charge hand-off  C W    -> W C        -th          (C = A or B)
  (4) transit walk     C R_a  -> L_a C      -wt*sC(a)
  (5) active walk      C R_a  -> R_a C      -w *sC(a)
  (6) conversion       R1 A   -> R0 B       +g           (datum on the LEFT of the head)
Diagonal two-site terms:
  L_a R_b and R_a L_b forbidden (penalty K -> infinity; implemented as a hard constraint here)
  D   on  L_a C      (charged head with an L datum on its left: the transit rail)
  Db  on  C H        (charged head with any head on its right)
On-site: Delta on A and B.
This file enumerates configurations by breadth-first search, so nothing is assumed about
which moves are possible; leaks through charged walls are included.
"""
import numpy as np, itertools, sys
import scipy.sparse as sp, scipy.sparse.linalg as spl

HEADS = ('W', 'A', 'B')
def sgn(c, a): return (-1)**a if c == 'A' else 1

def moves(s, P, neutral_only=False):
    """All off-diagonal moves except the port. Returns list of (state, amplitude)."""
    out = []
    L = len(s)
    for i in range(L-1):
        x, y = s[i], s[i+1]
        # (1) neutral walk and its conjugate
        if x == 'W' and y[0] == 'R':
            t = list(s); t[i], t[i+1] = 'L'+y[1], 'W'; out.append((tuple(t), -P['w0']))
        if y == 'W' and x[0] == 'L':
            t = list(s); t[i], t[i+1] = 'W', 'R'+x[1]; out.append((tuple(t), -P['w0']))
        if neutral_only: continue
        # (3) hand-off
        if x in ('A', 'B') and y == 'W':
            t = list(s); t[i], t[i+1] = 'W', x; out.append((tuple(t), -P['th']))
        if x == 'W' and y in ('A', 'B'):
            t = list(s); t[i], t[i+1] = y, 'W'; out.append((tuple(t), -P['th']))
        # (4),(5) charged walks
        if x in ('A', 'B') and y[0] == 'R':
            a = int(y[1])
            t = list(s); t[i], t[i+1] = 'L'+y[1], x; out.append((tuple(t), -P['wt']*sgn(x, a)))
            t = list(s); t[i], t[i+1] = y, x; out.append((tuple(t), -P['w']*sgn(x, a)))
        if y in ('A', 'B') and x[0] == 'L':
            a = int(x[1])
            t = list(s); t[i], t[i+1] = y, 'R'+x[1]; out.append((tuple(t), -P['wt']*sgn(y, a)))
        if y in ('A', 'B') and x[0] == 'R':
            a = int(x[1])
            t = list(s); t[i], t[i+1] = y, x; out.append((tuple(t), -P['w']*sgn(y, a)))
            # (6) conversion
            if x == 'R1' and y == 'A':
                t = list(s); t[i], t[i+1] = 'R0', 'B'; out.append((tuple(t), P['g']))
            if x == 'R0' and y == 'B':
                t = list(s); t[i], t[i+1] = 'R1', 'A'; out.append((tuple(t), P['g']))
    return [(t, a) for t, a in out if legal(t)]

def legal(s):
    for i in range(len(s)-1):
        a, b = s[i][0], s[i+1][0]
        if (a == 'L' and b == 'R') or (a == 'R' and b == 'L'): return False
    return True

def port(s, P):
    out = []
    for i in range(len(s)-1):
        if s[i] == 'W' and s[i+1] == 'W':
            t = list(s); t[i], t[i+1] = 'A', 'B'; out.append((tuple(t), -P['lam']))
            t = list(s); t[i], t[i+1] = 'B', 'A'; out.append((tuple(t), +P['lam']))
    return out

def diag(s, P):
    e = 0.0
    for i, x in enumerate(s):
        if x in ('A', 'B'): e += P['Delta']
        if i+1 < len(s):
            y = s[i+1]
            if x[0] == 'L' and y in ('A', 'B'): e += P['D']
            if x in ('A', 'B') and y in HEADS: e += P['Db']
    return e

def segment(n, extra, bits, pc, pc1):
    """[extra R data of cell c-1] W | walker cell c | W | walker cell c+1 | W ; walkers at pc, pc1."""
    be, bc, bp = bits[:extra], bits[extra:extra+n], bits[extra+n:]
    s = ['R%d' % b for b in be] + ['W']
    s += ['L%d' % b for b in bc[:pc]] + ['W'] + ['R%d' % b for b in bc[pc:]] + ['W']
    s += ['L%d' % b for b in bp[:pc1]] + ['W'] + ['R%d' % b for b in bp[pc1:]] + ['W']
    return tuple(s)

def reduce_second_order(n, P, extra=1, npart=(0, 1), verbose=False):
    """Second-order-in-port effective Hamiltonian on the payload space with the listed particle numbers."""
    nb = extra + 2*n
    pays = []
    for k in npart:
        for occ in itertools.combinations(range(nb), k):
            pays.append(tuple(1 if j in occ else 0 for j in range(nb)))
    # neutral clock ground state (free path of n+1 positions)
    Hc = -P['w0']*(np.eye(n+1, k=1) + np.eye(n+1, k=-1))
    ev, vec = np.linalg.eigh(Hc); Ecl = ev[0]; v = np.abs(vec[:, 0])
    E0 = 2*Ecl
    index = {}; order = []; stack = []
    src = []     # list of dict(state_index -> amplitude) per payload
    for bits in pays:
        d = {}
        for pc in range(n+1):
            for pc1 in range(n+1):
                s0 = segment(n, extra, bits, pc, pc1)
                for t, amp in port(s0, P):
                    if t not in index:
                        index[t] = len(order); order.append(t); stack.append(t)
                    d[index[t]] = d.get(index[t], 0.0) + amp*v[pc]*v[pc1]
        src.append(d)
    rows, cols, vals = [], [], []
    while stack:
        s = stack.pop(); i = index[s]
        for t, amp in moves(s, P):
            if t not in index:
                index[t] = len(order); order.append(t); stack.append(t)
            rows.append(index[t]); cols.append(i); vals.append(amp)
    N = len(order)
    H = sp.coo_matrix((vals, (rows, cols)), shape=(N, N)).tocsr()
    asym = abs(H - H.T).max() if N else 0
    H = H + sp.diags(np.array([diag(s, P) for s in order]) - E0)
    S = np.zeros((N, len(pays)))
    for a, d in enumerate(src):
        for i, amp in d.items(): S[i, a] = amp
    lu = spl.splu(sp.csc_matrix(H))
    Heff = -S.T @ lu.solve(S)
    if verbose: print('charged states', N, 'hermiticity defect', asym, 'E0', E0)
    return Heff, pays, dict(N=N, Ecl=Ecl, v=v)

if __name__ == "__main__":
    np.set_printoptions(linewidth=220, precision=5)
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    base = dict(w0=1.0, lam=1.0, th=1.0, wt=1.0, w=1.0, g=0.0, Delta=3.0, D=40.0, Db=200.0)
    extra = 1
    res = {}
    for g in (0.02, 0.04):
        P = dict(base); P['g'] = g
        Heff, pays, info = reduce_second_order(n, P, extra=extra, verbose=(g == 0.02))
        res[g] = Heff
    h2 = (4*res[0.02]/0.02**2 - res[0.04]/0.04**2)/3
    h0 = (16*res[0.02] - res[0.04])/15
    one = h2[1:, 1:] - h2[0, 0]*np.eye(h2.shape[0]-1)
    print('payload-independent energy (g^0):', h0[0, 0], ' spread over one-particle states:', np.ptp(np.diag(h0)[1:]))
    print('linear terms |<0|H|1>| max:', abs(h2[0, 1:]).max())
    sc = abs(one).max()
    print('g^2 one-body matrix / max  (order: extra bit of cell c-1 | cell c bits | cell c+1 bits); max =', sc)
    print(one/sc)
