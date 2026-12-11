"""A1: is the d=4 NN Hubbard bond (site basis {0,up,dn,updn}, local Jordan-Wigner order 1up,1dn,2up,2dn,...)
sign-free (stoquastic up to SOME diagonal +-1 gauge) on open chains?  Gauge-invariant cycle test via BFS.
Also: ground-state total spin (labels AFM?) and content-sector energies E(Sz) to show labels are not ferro.
Own code; imports edtools only."""
import numpy as np, itertools, collections, sys
sys.path.insert(0, '.')
import edtools as E

def ops():
    # 4 fermion modes on 2 sites: order (1up,1dn,2up,2dn); build Fock matrices, map to site basis s=2*n_up+n_dn? use s: 0=empty,1=up,2=dn,3=updn
    nm = 4
    def cdag(k):
        M = np.zeros((16, 16))
        for b in range(16):
            if not (b >> k) & 1:
                sign = (-1) ** sum((b >> j) & 1 for j in range(k))
                M[b | (1 << k), b] = sign
        return M
    C = [cdag(k) for k in range(nm)]
    # fock bit k: k=0 1up, 1 1dn, 2 2up, 3 2dn ; site state s = up + 2*dn  -> 0,1(up),2(dn),3(both)
    def fock_to_site(b):
        s1 = ((b >> 0) & 1) + 2 * ((b >> 1) & 1); s2 = ((b >> 2) & 1) + 2 * ((b >> 3) & 1)
        return 4 * s1 + s2
    Pm = np.zeros((16, 16))
    for b in range(16): Pm[fock_to_site(b), b] = 1
    return C, Pm

def hubbard_bond(t=1.0, U=4.0):
    C, Pm = ops()
    hop = -t * sum(C[a] @ C[b].T + C[b] @ C[a].T for a, b in ((0, 2), (1, 3)))
    n = [C[k] @ C[k].T for k in range(4)]
    dbl = U / 2 * (n[0] @ n[1] + n[2] @ n[3])   # U split over two bonds per site
    return Pm @ (hop + dbl) @ Pm.T

def sign_free(H):
    H = H.tocsr(); N = H.shape[0]
    s = np.zeros(N); bad = 0
    for root in range(N):
        if s[root] != 0: continue
        s[root] = 1; q = collections.deque([root])
        while q:
            i = q.popleft()
            row = H.getrow(i)
            for j, v in zip(row.indices, row.data):
                if j == i or abs(v) < 1e-12: continue
                want = -np.sign(v) * s[i]          # need s_i s_j v <= 0
                if s[j] == 0: s[j] = want; q.append(j)
                elif s[j] != want: bad += 1
    return bad == 0

if __name__ == '__main__':
    h = hubbard_bond()
    nup = np.array([0, 1, 0, 1]); ndn = np.array([0, 0, 1, 1])
    for L in (4, 5, 6):
        for Nu, Nd in ((1, 1), (2, 1), (2, 2), (3, 2)):
            if Nu + Nd > 2 * L: continue
            basis = [b for b in range(4 ** L) if sum(nup[(b // 4 ** k) % 4] for k in range(L)) == Nu and sum(ndn[(b // 4 ** k) % 4] for k in range(L)) == Nd]
            Ho = E.build(h, L, 4, basis, pbc=False)
            Hr = E.build(h, L, 4, basis, pbc=True)
            print(L, (Nu, Nd), 'OBC sign-free:', sign_free(Ho), ' ring sign-free:', sign_free(Hr), ' E0 OBC', np.round(E.lowest(Ho, 1)[0], 5))
    print('content sectors at N=4, L=6, OBC (O1 polarised side would be lowest if O1 applied):')
    for Nu, Nd in ((4, 0), (3, 1), (2, 2)):
        basis = [b for b in range(4 ** 6) if sum(nup[(b // 4 ** k) % 4] for k in range(6)) == Nu and sum(ndn[(b // 4 ** k) % 4] for k in range(6)) == Nd]
        Ho = E.build(h, 6, 4, basis, pbc=False)
        print((Nu, Nd), 'sign-free', sign_free(Ho), 'E0', np.round(E.lowest(Ho, 1)[0], 6))
