"""Literal-string check of the charged two-walker sector of the wall-walker bond, with the
walls kept neutral (the Db -> infinity limit of the charged wall, see README section 3).
Source: the effective port across a wall,  (walker of cell c at its right end, walker of
cell c+1 at home) -> A,B minus B,A.  Everything else is the literal rule table of bond7w.py:
transit walk, active walk, conversion, hard L/R constraints, D and Db penalties.
Checks: (i) no payload-dependent energy at order g^0, no linear term;
(ii) the g^2 term is one-body with on-cell blocks zero, the inter-cell block equals the
path-model prediction; (iii) on the two-particle sector the same matrix acts as a free-fermion
bilinear (Jordan-Wigner signs)."""
import numpy as np, itertools, sys, json
import scipy.sparse as sp, scipy.sparse.linalg as spl
from bond7w import moves, diag, legal

def source(n, bits, left, right):
    bc, bp = bits[:n], bits[n:]
    return tuple(['W'] + ['L%d' % b for b in bc] + [left, 'W', right] + ['R%d' % b for b in bp] + ['W'])

def reduce(n, P, npart):
    """Exact g^0 and g^2 coefficients of the second-order-in-port effective Hamiltonian:
    h0 = -S^T R0 S,  h2 = -(V R0 S)^T R0 (V R0 S), R0 the charged resolvent without conversion,
    V the conversion operator with unit amplitude."""
    nb = 2*n
    pays = []
    for k in npart:
        for occ in itertools.combinations(range(nb), k):
            pays.append(tuple(1 if j in occ else 0 for j in range(nb)))
    Q = dict(P); Q['th'] = 0.0; Q['w0'] = 0.0; Q['g'] = 1.0
    index = {}; order = []; stack = []; src = []
    for bits in pays:
        d = {}
        for (l, r, amp) in (('A', 'B', -1.0), ('B', 'A', +1.0)):
            t = source(n, bits, l, r)
            if t not in index: index[t] = len(order); order.append(t); stack.append(t)
            d[index[t]] = amp
        src.append(d)
    rows, cols, vals, rv, cv, vv = [], [], [], [], [], []
    while stack:
        s = stack.pop(); i = index[s]
        na = sum(1 for x in s if x == 'A')
        for t, amp in moves(s, Q):
            if amp == 0.0: continue
            if t not in index: index[t] = len(order); order.append(t); stack.append(t)
            if sum(1 for x in t if x == 'A') != na:      # a conversion changes the number of A heads
                rv.append(index[t]); cv.append(i); vv.append(amp)
            else:
                rows.append(index[t]); cols.append(i); vals.append(amp)
    N = len(order)
    H = sp.coo_matrix((vals, (rows, cols)), shape=(N, N)).tocsr()
    V = sp.coo_matrix((vv, (rv, cv)), shape=(N, N)).tocsr()
    herm = max(abs(H - H.T).max(), abs(V - V.T).max())
    H = H + sp.diags(np.array([diag(s, Q) for s in order]))
    S = np.zeros((N, len(pays)))
    for a, d in enumerate(src):
        for i, amp in d.items(): S[i, a] = amp
    lu = spl.splu(sp.csc_matrix(H))
    X = lu.solve(S)
    h0 = -S.T @ X
    VX = V @ X
    h2 = -VX.T @ lu.solve(VX)
    return h0, h2, pays, N, herm

def g2(n, P, npart):
    return reduce(n, P, npart)

if __name__ == "__main__":
    np.set_printoptions(linewidth=220, precision=5)
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    P = dict(w0=0.0, lam=1.0, th=0.0, wt=1.0, w=1.0, g=0.0, Delta=2.6, D=6.0, Db=25.0)
    h0, h2, pays, N, herm = g2(n, P, (0, 1))
    one = h2[1:, 1:] - h2[0, 0]*np.eye(2*n)
    print('n', n, 'charged states', N, 'hermiticity defect', herm)
    print('g^0: energy', h0[0, 0], 'payload dependence', np.ptp(np.diag(h0)), 'off-diagonal', abs(h0 - np.diag(np.diag(h0))).max())
    print('linear term', abs(h2[0, 1:]).max())
    sc = abs(one).max()
    print('one-body g^2 matrix / max (cell c bits, then cell c+1 bits), max =', sc); print(one/sc)
    M_c, M_c1, T = one[:n, :n], one[n:, n:], one[n:, :n]   # T[j,i]: hop from bit i of c to bit j of c+1
    print('on-cell blocks max:', abs(M_c).max()/sc, abs(M_c1).max()/sc)
    from explore_path import T_path_full
    Tp = T_path_full(n, P['Delta'], P['D'], P['Db'], P['w'], P['wt'])
    print('inter-cell block vs path model: max abs diff / max =', abs(T.T - Tp).max()/abs(Tp).max(), ' sign', np.sign(T[0, 0]), np.sign(Tp[0, 0]))
    # two-particle sector: free-fermion test
    h0b, h2b, pays2, N2, herm2 = g2(n, P, (2,))
    nb = 2*n
    idx = {p: a for a, p in enumerate(pays2)}
    pred = np.zeros_like(h2b)
    for p in pays2:
        occ = [j for j in range(nb) if p[j]]
        for x in occ:
            for y in range(nb):
                if y != x and p[y]: continue
                q = list(p); q[x] = 0
                s1 = (-1)**sum(q[:x])
                q[y] = 1
                s2 = (-1)**sum(q[:y])
                pred[idx[tuple(q)], idx[p]] += s1*s2*one[y, x]
    pred += h2[0, 0]*np.eye(len(pays2))
    print('two-particle sector: charged states', N2, ' max deviation from free-fermion prediction / max =', abs(h2b - pred).max()/sc)
