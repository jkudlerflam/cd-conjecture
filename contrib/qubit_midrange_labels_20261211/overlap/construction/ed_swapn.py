"""Literal checks of the direct-swap native scheme G(l,g) (see codes.py): rigid label-blind word hops -t and the
contact swap J*P (J>0 = fermionic / antiferro sign).
 (a) G(2,2): n=2, R=8: full 2^L check (L=12 ring, 13 open) that legal configs map to legal ones with the same label
     sequence up to contact swaps, H hermitian.
 (b) G(6,3): n=24, R=17 (native beats the baseline c=R-1=16): BFS sectors on rings; label multiset conserved, every
     reached state legal; SU(n) structure: spec(aa) and spec(bb) inside spec(ab), spec(aab) and spec(aaa) inside spec(abc);
     sign: the antisymmetric (singlet-like) two-word channel is the lower one; like vs unlike ground energies.
Usage: python3 ed_swapn.py
"""
import time, itertools, numpy as np
from qchain import Chain, lowest
from codes import code, R_of

def terms(l, g, t=1., J=0.5, diag_like=True):
    C = code(l, g); T = []
    for c in C:
        a = '0' * g + '1' + c + '0' * (g + 1); b = '0' * (g + 1) + '1' + c + '0' * g
        T += [(a, b, -t), (b, a, -t)]
    for c1 in C:
        for c2 in C:
            if c1 != c2: T.append(('1' + c1 + '0' * g + '1' + c2, '1' + c2 + '0' * g + '1' + c1, J))
            elif diag_like: T.append(('1' + c1 + '0' * g + '1' + c1, '1' + c1 + '0' * g + '1' + c1, J))
    return T, C

def decode(s, L, pbc, l, g, C):
    """list of labels in order (cyclic start at first marker) or None if illegal."""
    bits = ''.join(str((s >> i) & 1) for i in range(L))
    if pbc:
        if '0' * g not in bits + bits[:g]: return None
        k = (bits + bits).find('0' * g); bits = bits[k:] + bits[:k]
    labs, i, last_end = [], 0, None
    while i < L:
        if bits[i] == '1':
            w = bits[i + 1:i + 1 + l]
            if len(w) < l or w not in C: return None
            if last_end is not None and i - last_end - 1 < g: return None
            labs.append(w); last_end = i + l; i += l + 1
        else: i += 1
    if pbc and labs:
        # gap across the cut: bits rotated to start with >= g zeros, and tail zeros count too
        tail = L - 1 - last_end; head = len(bits) - len(bits.lstrip('0'))
        if tail + head < g: return None
    return labs

def state(labels, L, l, g, gaps=None):
    s, x = 0, g
    for k, c in enumerate(labels):
        w = '1' + c
        for i, b in enumerate(w):
            if b == '1': s |= 1 << (x + i)
        x += l + 1 + (gaps[k] if gaps else g)
    return s

def full_check(l, g, L, pbc):
    T, C = terms(l, g); ch = Chain(T, L, pbc); H = ch.full_matrix().tocsc()
    herm = abs(H - H.getH()).max(); bad = 0
    for s in range(1 << L):
        d0 = decode(s, L, pbc, l, g, C)
        for s1 in H.getcol(s).nonzero()[0]:
            d1 = decode(int(s1), L, pbc, l, g, C)
            if (d0 is None) != (d1 is None): bad += 1
            elif d0 is not None and sorted(d0) != sorted(d1): bad += 1
    return herm, bad

def sector(l, g, labels, L, pbc=True, **kw):
    T, C = terms(l, g, **kw); ch = Chain(T, L, pbc)
    basis, idx, H = ch.sector([state(labels, L, l, g)])
    ok = all((d := decode(b, L, pbc, l, g, C)) is not None and sorted(d) == sorted(labels) for b in basis)
    return H, basis, ok

def incl(small, big):
    return max(np.min(np.abs(big - x)) for x in small)

if __name__ == '__main__':
    T0 = time.time()
    print('(a) G(2,2) n=2 R=%d full-space checks' % R_of(2, 2))
    for L, pbc in [(12, True), (13, False)]:
        print(f'  L={L} pbc={pbc}: |H-H^dag|, legal/content violations =', full_check(2, 2, L, pbc))
    l, g = 6, 3; C = code(l, g); print(f'(b) G({l},{g}): n={len(C)}, R={R_of(l, g)}; {time.time()-T0:.0f}s')
    a, b, c = C[0], C[7], C[19]
    for J in (0.5, -0.5):
        for L in (24, 27):
            e = {}
            for lab in ([a, a], [b, b], [a, b]):
                H, basis, ok = sector(l, g, lab, L, J=J)
                e[''.join('abc'[[a, b, c].index(x)] for x in lab)] = (lowest(H, 10**6), len(basis), ok)
            ab = e['ab'][0]
            print(f'  J={J:+} L={L}: dims {[(k, v[1], v[2]) for k, v in e.items()]}; E0 aa={e["aa"][0][0]:.5f} '
                  f'ab={ab[0]:.5f}; |spec(aa)-spec(bb)|={np.max(np.abs(e["aa"][0]-e["bb"][0])):.1e}; '
                  f'aa-levels in spec(ab): {incl(e["aa"][0][:6], ab):.1e}')
        for L in (36,):
            e = {}
            for key, lab in (('aaa', [a, a, a]), ('aab', [a, a, b]), ('abc', [a, b, c])):
                H, basis, ok = sector(l, g, lab, L, J=J)
                e[key] = (lowest(H, 10**6), len(basis), ok)
            print(f'  J={J:+} L={L} N=3: dims/ok {[(k, v[1], v[2]) for k, v in e.items()]}; E0 aaa={e["aaa"][0][0]:.5f} '
                  f'aab={e["aab"][0][0]:.5f} abc={e["abc"][0][0]:.5f}; aaa in aab {incl(e["aaa"][0][:4], e["aab"][0]):.1e}; '
                  f'aab in abc {incl(e["aab"][0][:4], e["abc"][0]):.1e}')
    print(f'runtime {time.time()-T0:.1f}s')
