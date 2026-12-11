"""Adversary re-check of the n = 2, R = 6 Hubbard-type example (CONSTRUCTION.md §3a), own code.
Objects: A = run '1', B = run '11', D = run '111' (overlap, energy U); runs are maximal so gaps >= 1 automatically.
 (1) full 2^L open chains (L = 10, 12): hermitian; no run >= 4 created from a legal config; (N_A+N_D, N_B+N_D) conserved.
 (2) open SU(2): spec(AA,L) = spec(BB,L+2) subset spec(AB,L+1); 3 objects: AAA in AAB, AAB = ABB.
 (3) gauge: H(s=+1) = G H(s=-1) G with G = (-1)^{#inversions}, D read as 'AB' -> checked as a matrix identity.
 (4) rings: SU(2) defect size for both s.
 (5) 4 objects, open, equal squeezed length: E(AAAA), E(AAAB), E(AABB), U = 1, 2, 4.
 (6) extra: spectrum of AB sector vs U -> effective exchange J_eff = E(AA) - E(AB singlet) as a function of U.
Usage: python3 hub2_check.py  (~1 min)
"""
import time, numpy as np, itertools
from adv_engine import s2i, i2s, build, bfs, low, contained, neighbours

t0 = time.time()


def terms(s=-1, t=1.0, tD=1.0, U=1.0):
    T = []
    for a, b, amp in [('0100', '0010', -t), ('01100', '00110', -t), ('010110', '001110', -tD), ('011010', '001110', -s * tD)]:
        T += [(a, b, amp), (b, a, amp)]
    T.append(('111', '111', U))
    return T


def runs(st):
    return [len(r) for r in st.split('0') if r]


def labels(st):
    out = []
    for r in runs(st):
        out += {1: ['A'], 2: ['B'], 3: ['A', 'B']}.get(r, ['X'])
    return out


def legal(st):
    return all(r <= 3 for r in runs(st))


def content(st):
    lab = labels(st)
    return (lab.count('A'), lab.count('B'))


def inversions(st):
    lab = labels(st)
    return sum(1 for i, j in itertools.combinations(range(len(lab)), 2) if lab[i] == 'B' and lab[j] == 'A')


def seed(objs, L):
    s = '0' + '0'.join({'A': '1', 'B': '11'}[o] for o in objs)
    return s2i(s + '0' * (L - len(s)))


def sector(objs, L, pbc, T):
    B = bfs([seed(objs, L)], L, T, pbc)
    return B, build(B, L, T, pbc)[0]


print('(1) full-space checks (open)')
for L in (10, 12):
    for s in (-1, 1):
        T = terms(s)
        H = build(list(range(1 << L)), L, T, False)[0]
        herm = abs(H - H.T.conj()).max()
        bad = 0
        Hc = H.tocoo()
        for i, j in zip(Hc.row, Hc.col):
            a, b = i2s(int(j), L), i2s(int(i), L)
            if legal(a) and (not legal(b) or content(a) != content(b)): bad += 1
        print(f'  L={L} s={s:+d}: |H-H^dag|={herm:.1e}; legal->illegal or content change: {bad}')

print('(2) open-chain SU(2), U=1, s=-1')
T = terms(-1)
for L in (10, 13):
    eAA = low(sector('AA', L, False, T)[1], 10 ** 5)
    eBB = low(sector('BB', L + 2, False, T)[1], 10 ** 5)
    eAB = low(sector('AB', L + 1, False, T)[1], 10 ** 5)
    print(f'  L_AA={L}: |spec AA - spec BB| = {np.abs(eAA - eBB).max():.1e}; AA in AB {contained(eAA, eAB):.1e}; '
          f'E0 AA={eAA[0]:.5f} AB={eAB[0]:.5f}')
L = 12
e3 = {k: low(sector(k, L + k.count('B'), False, T)[1], 10 ** 5) for k in ('AAA', 'AAB', 'ABB')}
print(f'  3 objects: AAA in AAB {contained(e3["AAA"], e3["AAB"]):.1e}; AAB vs ABB max diff {np.abs(e3["AAB"] - e3["ABB"]).max():.1e}')

print('(3) gauge (-1)^inversions maps s=-1 to s=+1 (open), as a matrix identity on sectors')
for objs, L in (('AB', 12), ('AABB', 16), ('ABAB', 16)):
    Bm, Hm = sector(objs, L, False, terms(-1))
    Bp, Hp = sector(objs, L, False, terms(+1))
    assert Bm == Bp
    G = np.diag([(-1) ** inversions(i2s(x, L)) for x in Bm])
    print(f'  {objs} L={L}: dim {len(Bm)}; |G H(-) G - H(+)| = {np.abs(G @ Hm.toarray() @ G - Hp.toarray()).max():.1e}')

print('(4) rings: SU(2) defects')
for s in (-1, 1):
    T = terms(s)
    for L in (11, 14):
        eAA = low(sector('AA', L, True, T)[1], 10 ** 5)
        eBB = low(sector('BB', L + 2, True, T)[1], 10 ** 5)
        eAB = low(sector('AB', L + 1, True, T)[1], 10 ** 5)
        print(f'  s={s:+d} L_AA={L}: dims AA,BB {len(eAA)},{len(eBB)}; low-6 |AA-BB| {np.abs(eAA[:6] - eBB[:6]).max():.2e}; AA in AB {contained(eAA[:6], eAB):.2e}')

print('(5) 4 objects, open, t = tD = 1')
for U in (1.0, 2.0, 4.0):
    T = terms(-1, U=U)
    E = {k: low(sector(k, 18 + k.count('B'), False, T)[1], 1)[0] for k in ('AAAA', 'AAAB', 'AABB')}
    print(f'  U={U}: E0 AAAA={E["AAAA"]:.5f}  AAAB={E["AAAB"]:.5f}  AABB={E["AABB"]:.5f}  '
          f'ordering AAAA>AAAB>AABB: {E["AAAA"] > E["AAAB"] > E["AABB"]}')

print('(6) two objects, open L_AA=14: singlet-triplet splitting E(AA)-E0(AB) vs U (label exchange scale)')
for U in (0.5, 1, 2, 4, 8, 16):
    T = terms(-1, U=U)
    eAA = low(sector('AA', 14, False, T)[1], 1)[0]; eAB = low(sector('AB', 15, False, T)[1], 1)[0]
    print(f'  U={U:5.1f}: E(AA)-E0(AB) = {eAA - eAB:.5f}')
print(f'runtime {time.time() - t0:.1f}s')
