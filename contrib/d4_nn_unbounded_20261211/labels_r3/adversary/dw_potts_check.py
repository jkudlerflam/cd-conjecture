"""D-B3/B2: own rebuild of kink-variable models at full kink density (site states s in Z_q minus 0).
Potts rule: (x,y)->(x',y') with x'+y'=x+y mod q, x',y' != 0.  Shift rule: swap (x,y)->(y,x), x!=y.
sign=+1 frustrated, -1 stoquastic.  Ring ED, ground degeneracy, gaps, c_half = 3[S12(6)-S8(4)]/ln1.5 when feasible."""
import numpy as np, sys
sys.path.insert(0, '.')
import edtools as E

def bond(q, kind, sign):
    st = list(range(1, q)); d = q - 1
    h = np.zeros((d * d, d * d))
    for x in st:
        for y in st:
            for xp in st:
                for yp in st:
                    if (xp, yp) == (x, y): continue
                    ok = ((xp + yp - x - y) % q == 0) if kind == 'potts' else (xp == y and yp == x)
                    if ok: h[(xp - 1) * d + (yp - 1), (x - 1) * d + (y - 1)] = sign
    return h, d

def ent_half(psi, d, L, l):
    M = psi.reshape(d ** l, d ** (L - l)); s = np.linalg.svd(M, compute_uv=False) ** 2; s = s[s > 1e-14]
    return -np.sum(s * np.log(s))

if __name__ == '__main__':
    for q in (4, 5):
        h, d = bond(q, 'potts', +1)
        out = []
        for L in range(3, 7 if q == 5 else 9):
            if d ** L > 70000: break
            H = E.build(h, L, d).toarray() if d ** L <= 5000 else None
            if H is None:
                w = E.lowest(E.build(h, L, d), 12)
            else:
                w = np.linalg.eigvalsh(H)
            out.append((L, round(w[0], 9), int(np.sum(np.abs(w - w[0]) < 1e-8))))
        print('potts frustrated q=%d (L,E0,deg):' % q, out)
    # B2: q=4 shift kinks, frustrated sign, full density = 3-flavour XY-anisotropic SU(3)
    import scipy.sparse.linalg as sla
    h, d = bond(4, 'shift', +1)
    S = {}
    for L in (8, 12):
        # restrict to Sz-like sector: equal numbers of each flavour (L/3 each) -> ground state lies there for SU(3)-like
        cnt = np.array([0, 1, 2])
        basis = [b for b in range(d ** L) if all(np.bincount([(b // d ** k) % d for k in range(L)], minlength=3) == (L // 3 + (np.arange(3) < L % 3)))]
        H = E.build(h, L, d, basis)
        w, v = sla.eigsh(H, k=2, which='SA', tol=1e-12)
        psi = np.zeros(d ** L); psi[basis] = v[:, np.argmin(w)]
        S[L] = ent_half(psi, d, L, L // 2)
        print('shift q=4 L', L, 'E0/L', np.min(w) / L, 'S(L/2)', S[L])
    print('c_half(8->12) =', 3 * (S[12] - S[8]) / np.log(1.5))
