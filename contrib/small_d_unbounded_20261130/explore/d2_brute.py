"""Brute-force leading band of the 'transit' seven-state design D2 (exploration, floats).

Letters: R0 R1 L0 L1 W A B.  Vacuum (clock biased to the left end): W R^n per cell.
Charged-head rules (C in {A,B}; sA(a)=(-1)^a, sB=1):
  transit   C R_a <-> L_a C   amplitude -wt*sC(a)
  active    C R_a <-> R_a C   amplitude -w *sC(a)
  convert   R1 A  <-> R0 B    amplitude  g      (the datum on the LEFT of the head)
  L R adjacency forbidden (K=infinity); L datum costs b; charged head costs Delta.
Port (applied by hand): W W -> A B (-1), B A (+1) at the junction of cells c, c+1 when
the head of c sits at its right end (cell c typed L^n) and the head of c+1 at its left end.
Segment: [W] R^n | cell c | cell c+1 | [W]   with frozen outer walls; cells c-1,c,c+1 carry payload.
"""
import numpy as np, itertools, sys
import scipy.sparse as sp, scipy.sparse.linalg as spl

def build(n, wt, w, g, Delta, b, maxpart=2, verbose=False):
    # site layout: 0:Wall, 1..n: cell c-1 data, then cell c: n+1 sites, cell c+1: n+1 sites, then Wall
    Ltot = 1 + n + (n+1) + (n+1) + 1
    def src_string(bits_cm1, bits_c, bits_cp1, left, right):
        s = ['W'] + ['R%d' % x for x in bits_cm1] + ['L%d' % x for x in bits_c] + [left, right] + ['R%d' % x for x in bits_cp1] + ['W']
        return tuple(s)
    def neighbours(s):
        out = []
        for i in range(Ltot-1):
            x, y = s[i], s[i+1]
            if x in ('A', 'B') and y[0] == 'R':
                a = int(y[1]); sg = (-1)**a if x == 'A' else 1
                t = list(s); t[i], t[i+1] = 'L%d' % a, x; out.append((tuple(t), -wt*sg))
                t = list(s); t[i], t[i+1] = y, x; out.append((tuple(t), -w*sg))
            if y in ('A', 'B') and x[0] == 'L':
                a = int(x[1]); sg = (-1)**a if y == 'A' else 1
                t = list(s); t[i], t[i+1] = y, 'R%d' % a; out.append((tuple(t), -wt*sg))
            if y in ('A', 'B') and x[0] == 'R':
                a = int(x[1]); sg = (-1)**a if y == 'A' else 1
                t = list(s); t[i], t[i+1] = y, x; out.append((tuple(t), -w*sg))
                if x == 'R1' and y == 'A':
                    t = list(s); t[i], t[i+1] = 'R0', 'B'; out.append((tuple(t), g))
                if x == 'R0' and y == 'B':
                    t = list(s); t[i], t[i+1] = 'R1', 'A'; out.append((tuple(t), g))
        res = []
        for t, amp in out:
            ok = True
            for i in range(Ltot-1):
                if t[i][0] == 'L' and t[i+1][0] == 'R': ok = False; break
            if ok: res.append((t, amp))
        return res
    def energy(s):
        return sum(Delta for x in s if x in ('A', 'B')) + sum(b for x in s if x[0] == 'L')
    # payload basis: 0 or 1 particle among 3n bits
    nb = 3*n
    pay = [tuple([0]*nb)] + [tuple(1 if j == i else 0 for j in range(nb)) for i in range(nb)]
    sources = {}
    for P in pay:
        bm, bc, bp = P[:n], P[n:2*n], P[2*n:]
        sources[P] = [(src_string(bm, bc, bp, 'A', 'B'), -1.0), (src_string(bm, bc, bp, 'B', 'A'), +1.0)]
    index = {}; order = []
    stack = []
    for P in pay:
        for s, _ in sources[P]:
            if s not in index: index[s] = len(order); order.append(s); stack.append(s)
    rows, cols, vals = [], [], []
    while stack:
        s = stack.pop()
        i = index[s]
        for t, amp in neighbours(s):
            if t not in index:
                index[t] = len(order); order.append(t); stack.append(t)
            rows.append(index[t]); cols.append(i); vals.append(amp)
    N = len(order)
    H = sp.coo_matrix((vals, (rows, cols)), shape=(N, N)).tocsr()
    asym = abs(H - H.T).max()
    diag = np.array([energy(s) for s in order])
    H = H + sp.diags(diag)
    if verbose: print('states', N, 'asym', asym)
    S = np.zeros((N, len(pay)))
    for a, P in enumerate(pay):
        for s, sg in sources[P]:
            S[index[s], a] += sg
    lu = spl.splu(sp.csc_matrix(H))
    X = lu.solve(S)
    Heff = -S.T @ X
    return Heff, N

def onebody(Heff):
    E0 = Heff[0, 0]
    h = Heff[1:, 1:] - E0*np.eye(Heff.shape[0]-1)
    return E0, h, Heff[0, 1:]

def symbol(h, n):
    """H(k) from one junction's 3n x 3n one-body matrix; cells ordered (c-1, c, c+1)."""
    blocks = {(a, b): h[a*n:(a+1)*n, b*n:(b+1)*n] for a in range(3) for b in range(3)}
    def Hk(k):
        M = np.zeros((n, n), dtype=complex)
        for (a, b), blk in blocks.items():
            M += np.exp(1j*k*(a-b))*blk
        return M
    return Hk, blocks

if __name__ == "__main__":
    np.set_printoptions(linewidth=220, precision=4, suppress=False)
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    wt, w, Delta, b = 1.0, 1.0, 6.0, 10.0
    hs = {}
    for g in (1e-2, 2e-2):
        Heff, N = build(n, wt, w, g, Delta, b, verbose=(g == 1e-2))
        E0, h, lin = onebody(Heff)
        hs[g] = h
        print('g', g, 'E0', E0, 'max linear', abs(lin).max(), 'herm', abs(h-h.T).max())
    h2 = (4*hs[1e-2]/1e-4 - hs[2e-2]/4e-4)/3   # Richardson: g^2 coefficient
    print('g^2 coefficient of the one-body matrix (cells c-1,c,c+1):')
    print(h2/abs(h2).max())
    Hk, blocks = symbol(h2, n)
    for nm, key in (('M', (1, 1)), ('T1 c->c+1', (2, 1)), ('T1 c-1->c', (1, 0)), ('T2', (2, 0)), ('M(c-1)', (0, 0)), ('M(c+1)', (2, 2))):
        print(nm); print(blocks[key]/abs(h2).max())
    ks = np.linspace(-np.pi, np.pi, 4001)
    npos = [int((np.linalg.eigvalsh(Hk(k)) > 0).sum()) for k in ks]
    print('N+ at k=0, pi:', npos[len(ks)//2], npos[-1], ' sign changes:', int(np.abs(np.diff(npos)).sum()))
    ev0 = np.linalg.eigvalsh(Hk(0.0)); evp = np.linalg.eigvalsh(Hk(np.pi)); evh = np.linalg.eigvalsh(Hk(np.pi/2))
    print('eig H(0)', ev0); print('eig H(pi)', evp); print('eig H(pi/2)', evh)
