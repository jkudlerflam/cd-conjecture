"""Adversary checks of construction G(l,g) (CONSTRUCTION.md N3/N4), own code.

 (1) code sizes / ranges (recount N4 at R = 17).
 (2) Full 2^L ring space, G(2,2) (n=2, R=8) and G(3,2) (n=3, R=10): legal sector invariant, label multiset conserved,
     decoding unambiguous (every 0^g-preceded 1 of a legal config starts a valid parse).
 (3) Is the legal sector the low-energy one?  Per conserved N_1 sector: lowest legal vs lowest illegal eigenvalue
     (literal H, no penalty), and the global ground state over all of 2^L.
 (4) Locality of legality: smallest window W such that "every cyclic W-window occurs in some legal configuration"
     <=> legal, on all rings of length L.  Penalty Delta * sum_x [window illegal] then has range W.
 (5) SU(3) nesting for G(3,2) on rings (equal footprints): spec(aaa) in spec(aab) in spec(abc); like/unlike order.
 (6) Self-energies: list Hamming weights of codewords (a Z field gives label-dependent eps_c).
Usage: python3 gcode_check.py   (~1-2 min)
"""
import itertools, time, numpy as np
from collections import Counter
from adv_engine import s2i, i2s, build, bfs, low, contained, neighbours

t0 = time.time()


def code(l, g):
    return [''.join(b) for b in itertools.product('01', repeat=l) if b[-1] == '1' and '0' * g not in ''.join(b)]


def terms(l, g, t=1.0, J=0.5):
    C = code(l, g); T = []
    for c in C:
        a = '0' * g + '1' + c + '0' * (g + 1); b = '0' * (g + 1) + '1' + c + '0' * g
        T += [(a, b, -t), (b, a, -t)]
    for c1 in C:
        for c2 in C:
            T.append(('1' + c1 + '0' * g + '1' + c2, '1' + c2 + '0' * g + '1' + c1, J))  # c1==c2: diagonal +J
    return T, C


def parse_ring(s, l, g, C):
    """return sorted label multiset or None.  Tries every 0^g-preceded 1 as a start; flags ambiguity."""
    L = len(s)
    if '1' not in s:
        return ()
    starts = [i for i in range(L) if s[i] == '1' and all(s[(i - k) % L] == '0' for k in range(1, g + 1))]
    res = set()
    for i0 in starts:
        labs, i, ok, steps = [], i0, True, 0
        while True:
            w = ''.join(s[(i + k) % L] for k in range(l + 1))
            if w[0] != '1' or w[1:] not in C:
                ok = False; break
            labs.append(w[1:]); i = (i + l + 1) % L; z = 0; steps += l + 1
            while s[i] == '0' and z < L:
                i = (i + 1) % L; z += 1; steps += 1
            if z < g:
                ok = False; break
            if i == i0:
                break
            if steps > L:
                ok = False; break
        res.add(tuple(sorted(labs)) if ok and steps == L else None)
    if not starts:
        return None
    if len(res) > 1:
        raise RuntimeError('ambiguous decoding ' + s)
    return res.pop()


def full_checks(l, g, L, J=0.5):
    T, C = terms(l, g, J=J)
    lab = {x: parse_ring(i2s(x, L), l, g, C) for x in range(1 << L)}
    leak = viol = 0
    for x in range(1 << L):
        for y, a in neighbours(x, L, T, True):
            if (lab[x] is None) != (lab[y] is None): leak += 1
            elif lab[x] is not None and lab[x] != lab[y]: viol += 1
    nlegal = sum(v is not None for v in lab.values())
    print(f'  G({l},{g}) n={len(C)} L={L} ring: legal configs {nlegal}/{1 << L}; legal<->illegal moves {leak}; '
          f'content changes {viol}')
    # (3) energetics per N_1 sector, legal vs illegal blocks (both invariant)
    rows = []
    gl = (np.inf, None)
    for N in range(L + 1):
        st = [x for x in range(1 << L) if bin(x).count('1') == N]
        leg = [x for x in st if lab[x] is not None]; ill = [x for x in st if lab[x] is None]
        el = low(build(leg, L, T, True)[0], 1)[0] if leg else np.inf
        ei = low(build(ill, L, T, True)[0], 1)[0] if ill else np.inf
        rows.append((N, el, ei))
        for e, kind in ((el, 'legal'), (ei, 'illegal')):
            if e < gl[0] - 1e-12: gl = (e, (N, kind))
    print('   N1 | E0 legal | E0 illegal')
    for N, el, ei in rows:
        if el < np.inf or ei < np.inf:
            flag = '  <-- illegal lower' if ei < el - 1e-9 else ''
            if el < np.inf: print(f'   {N:2d} | {el:9.4f} | {ei:9.4f}{flag}')
    print(f'  global ground state over 2^{L}: E0={gl[0]:.5f} at N1={gl[1][0]} ({gl[1][1]})')
    return T, C, lab


def window_width(l, g, C, Lbig=40, Ltest=(12, 13, 14, 15, 16)):
    """smallest W such that local W-window test == legality on all rings of the test lengths."""
    # legal windows: from random legal configs on a big ring
    rng = np.random.default_rng(1)
    legal_strings = []
    for _ in range(20000):
        s = ''
        while len(s) < Lbig:
            s += '1' + C[rng.integers(len(C))] + '0' * (g + int(rng.geometric(0.3)) - 1)
        legal_strings.append(s)
    legal_strings.append('0' * Lbig)
    for W in range(2, 3 * (l + g) + 3):
        allowed = set()
        for s in legal_strings:
            ss = s + s
            for o in range(len(s)):
                allowed.add(ss[o:o + W])
        ok = True
        for L in Ltest:
            for x in range(1 << L):
                s = i2s(x, L); ss = (s * ((W // L) + 2))
                loc = all(ss[o:o + W] in allowed for o in range(L))
                if loc != (parse_ring(s, l, g, C) is not None):
                    ok = False; break
            if not ok: break
        if ok:
            return W, allowed
    return None, None


print('(1) code sizes')
for (l, g) in [(2, 2), (3, 2), (6, 3)]:
    n = len(code(l, g)); print(f'  G({l},{g}): n={n}, hop range {l + 2 * g + 2}, swap range {2 * l + g + 2}')

print('(2)+(3) full-space checks, literal H (t=1, J=0.5), no penalty')
T22, C22, lab22 = full_checks(2, 2, 14)
T32, C32, lab32 = full_checks(3, 2, 14)

print('(4) locality of legality')
for (l, g, C) in [(2, 2, C22), (3, 2, C32)]:
    W, allowed = window_width(l, g, C, Ltest=(10, 11, 12, 13, 14))
    print(f'  G({l},{g}): legality is a window-{W} property (construction range R={max(l + 2 * g + 2, 2 * l + g + 2)})')

print('(4b) penalty Delta=2 on every illegal W-window (zero on legal configs): global GS legal?')
l, g = 3, 2
W, allowed = window_width(l, g, C32, Ltest=(10, 11, 12))
pen = [(w, w, 2.0) for w in (''.join(p) for p in itertools.product('01', repeat=W)) if w not in allowed]
L = 14
best = (np.inf, None)
for N in range(L + 1):
    st = [x for x in range(1 << L) if bin(x).count('1') == N]
    for kind, sub in (('legal', [x for x in st if lab32[x] is not None]), ('illegal', [x for x in st if lab32[x] is None])):
        if sub:
            e = low(build(sub, L, T32 + pen, True)[0], 1)[0]
            if e < best[0] - 1e-12: best = (e, (N, kind))
    # legal sector energies unchanged by the penalty (it vanishes there)
print(f'  G(3,2) L=14 with penalty (range {W}, {len(pen)} patterns): global GS E0={best[0]:.5f} at {best[1]}')

print('(5) SU(3) nesting, G(3,2), rings, J=+0.5 and -0.5')
for J in (0.5, -0.5):
    T, C = terms(3, 2, J=J)
    a, b, c = C
    for L in (18, 21):
        def sec(labels):
            s = ''.join('1' + x + '00' for x in labels); s += '0' * (L - len(s))
            return low(build(bfs([s2i(s)], L, T, True), L, T, True)[0], 100000)
        E2 = {k: sec(v) for k, v in dict(aa=(a, a), bb=(b, b), ab=(a, b)).items()}
        print(f'  J={J:+.1f} L={L} two words: E0 aa={E2["aa"][0]:.5f} bb={E2["bb"][0]:.5f} ab={E2["ab"][0]:.5f}; '
              f'|aa-bb|={np.abs(E2["aa"] - E2["bb"]).max():.1e}; aa in ab {contained(E2["aa"], E2["ab"]):.1e}')
    L = 27
    def sec3(labels):
        s = ''.join('1' + x + '00' for x in labels); s += '0' * (L - len(s))
        B = bfs([s2i(s)], L, T, True)
        return low(build(B, L, T, True)[0], 100000), len(B)
    (Eaaa, d1), (Eaab, d2), (Eabc, d3) = sec3((a, a, a)), sec3((a, a, b)), sec3((a, b, c))
    print(f'  J={J:+.1f} L=27 three words: dims {d1},{d2},{d3}; E0 aaa={Eaaa[0]:.5f} aab={Eaab[0]:.5f} abc={Eabc[0]:.5f};'
          f' aaa in aab {contained(Eaaa, Eaab):.1e}, aab in abc {contained(Eaab, Eabc):.1e}')

print('(6) Hamming weights (a uniform Z field h gives eps_c = -h*weight):')
for (l, g) in [(2, 2), (3, 2), (6, 3)]:
    print(f'  G({l},{g}):', dict(sorted(Counter(1 + c.count("1") for c in code(l, g)).items())))
print(f'runtime {time.time() - t0:.1f}s')
