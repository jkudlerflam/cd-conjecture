"""n=2 native example: Hubbard-type extended objects on qubits, range 6, one-site invariant.

Objects: A = run '1', B = run '11', D = run '111' (= A and B overlapping, the 'doublon'); runs separated by >= 1 zero.
  A hop      0100  <-> 0010     -t          (range 4)
  B hop      01100 <-> 00110    -t          (range 5)
  AB -> D    010110 <-> 001110  -tD         (range 6)
  BA -> D    011010 <-> 001110  -s*tD       (range 6; s=-1 'fermionic', s=+1 'bosonic')
  D energy   111                 U          (range 3)
Like objects have no overlap state (Pauli-like exclusion).  In squeezed coordinates (footprints A:'10', B:'110')
AB and BA at contact share squeezed position, so D couples to AB + s*BA.

Checks (printed): (1) full 2^L space: legal subspace invariant, (N_A, N_B) and the label order (mod D-exchange)
conserved, H hermitian; (2) SU(2) multiplets: spec(AA,L), spec(BB,L+2) inside spec(AB,L+1) etc.; (3) like vs unlike
energetics, D weight.  Usage: python3 ed_hub2.py
"""
import sys, time, itertools, numpy as np
from qchain import Chain, lowest

def terms(t=1., tD=1., U=1., s=-1):
    return [('0100', '0010', -t), ('0010', '0100', -t),
            ('01100', '00110', -t), ('00110', '01100', -t),
            ('010110', '001110', -tD), ('001110', '010110', -tD),
            ('011010', '001110', -s * tD), ('001110', '011010', -s * tD),
            ('111', '111', U)]

def runs(s, L, pbc):
    bits = [(s >> i) & 1 for i in range(L)]
    if pbc:
        if all(bits): return None
        z = bits.index(0); bits = bits[z:] + bits[:z]
    out, i = [], 0
    while i < L:
        if bits[i]:
            j = i
            while j < L and bits[j]: j += 1
            out.append(j - i); i = j
        else: i += 1
    return out

def legal_content(s, L, pbc):
    r = runs(s, L, pbc)
    if r is None or any(x > 3 for x in r): return None
    nA = sum(1 for x in r if x in (1, 3)); nB = sum(1 for x in r if x in (2, 3))
    return nA, nB, tuple(r)

def order_class(r):
    """label sequence with D -> '*' ; two sequences are equivalent if they differ by AB<->* <->BA."""
    return tuple({1: 'A', 2: 'B', 3: '*'}[x] for x in r)

def check_full(L, pbc, s):
    ch = Chain(terms(s=s), L, pbc); H = ch.full_matrix()
    herm = abs(H - H.getH()).max()
    bad = 0; badc = 0
    Hc = H.tocsc()
    for st in range(1 << L):
        c0 = legal_content(st, L, pbc)
        col = Hc.getcol(st); nz = col.nonzero()[0]
        for s1 in nz:
            if s1 == st: continue
            c1 = legal_content(s1, L, pbc)
            if (c0 is None) != (c1 is None): bad += 1
            elif c0 is not None:
                if c0[:2] != c1[:2]: badc += 1
                # label order: replace D by A,B in either order -> sets of linearisations must intersect
                def lin(r):
                    opts = [{1: ['A'], 2: ['B'], 3: ['AB', 'BA']}[x] for x in r]
                    return set(''.join(p) for p in itertools.product(*opts))
                if not pbc and not (lin(c0[2]) & lin(c1[2])): badc += 1
    return herm, bad, badc

def word(seq, L, gaps=None):
    """open-chain state with objects seq (list of 'A','B','D') placed left-aligned with one-zero gaps."""
    s, x = 0, 1
    for o in seq:
        k = {'A': 1, 'B': 2, 'D': 3}[o]
        for i in range(k): s |= 1 << (x + i)
        x += k + 1
    assert x <= L + 1
    return s

def spec(seq, L, pbc, s, k=8, **kw):
    ch = Chain(terms(s=s, **kw), L, pbc)
    basis, idx, H = ch.sector([word(seq, L)])
    return lowest(H, k), len(basis), H, basis

if __name__ == '__main__':
    T0 = time.time()
    print('== (1) full-space checks')
    for L, pbc in [(10, False), (12, False), (12, True), (14, True)]:
        for s in (-1, 1):
            print(f'L={L} pbc={pbc} s={s}: |H-H^dag|={check_full(L, pbc, s)[0]:.1e}, '
                  f'legal<->illegal leaks={check_full(L, pbc, s)[1]}, content/order violations={check_full(L, pbc, s)[2]}')
    print('== (2) SU(2) multiplets (sectors at equal squeezed length: L_AB = L_AA + 1, L_BB = L_AA + 2)')
    for pbc in (False, True):
        for s in (-1, 1):
            for La in (10, 13):
                eAA = spec('AA', La, pbc, s)[0]; eAB = spec('AB', La + 1, pbc, s)[0]; eBB = spec('BB', La + 2, pbc, s)[0]
                dev = max(np.min(np.abs(eAB - e)) for e in eAA[:4])
                print(f'pbc={pbc} s={s:+d} L_AA={La}: AA {np.round(eAA[:4],4)} | BB-AA {np.max(np.abs(eBB[:4]-eAA[:4])):.1e}'
                      f' | AB {np.round(eAB[:5],4)} | max dist AA-levels to AB spectrum {dev:.1e}')
            for La in (12,):
                e3 = [spec(q, La + q.count('B'), pbc, s, k=10**6)[0] for q in ('AAA', 'AAB', 'ABB', 'BBB')]
                d = max(np.min(np.abs(e3[1] - x)) for x in e3[0][:3])
                d2 = max(np.min(np.abs(e3[2] - x)) for x in e3[1][:3])
                print(f'  N=3 pbc={pbc} s={s:+d}: E0 AAA {e3[0][0]:.5f} AAB {e3[1][0]:.5f} ABB {e3[2][0]:.5f} BBB {e3[3][0]:.5f};'
                      f' quartet in AAB {d:.1e}, AAB low levels in ABB {d2:.1e}')
    print('== (3) like/unlike and overlap weight, U = 1, 2, 4 (t = tD = 1), open chains')
    for U in (1., 2., 4.):
        for s in (-1, 1):
            out = []
            for cont, Lq in [('AAAA', 18), ('AAAB', 19), ('AABB', 20)]:
                e, D, H, basis = spec(cont, Lq, False, s, k=2, U=U)
                out.append(f'{cont}: E0={e[0]:.5f} (dim {D})')
            print(f'U={U} s={s:+d}: ' + '; '.join(out))
    # D weight in AB ground state
    import scipy.sparse.linalg as sla
    for U in (1., 2., 4.):
        e, D, H, basis = spec('AB', 15, False, -1, k=2, U=U)
        w, v = np.linalg.eigh(H.toarray()); g = np.abs(v[:, 0]) ** 2
        nd = sum(g[i] for i, b in enumerate(basis) if '111' in format(b, 'b'))
        print(f'U={U}: two-object (A,B) open L=15 ground state: weight of overlap (D) configurations = {nd:.3f}')
    print(f'runtime {time.time()-T0:.1f}s')
