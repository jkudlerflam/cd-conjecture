#!/usr/bin/env python3
"""Which fixed-twist local fermionic rules reproduce Tr e^{-beta H} on a ring?

Toy D  (letters 0,1,D): D = a defect that has absorbed one code particle (1 <-> D on site),
        mobile (D0<->0D, D1<->1D), crossing the cut.  A consistent grading exists: p(D)=1.
Toy S  ('semionic', d=8-like, letters 0,1,A,B,X,Y): payload 1 has charge 2, heads charge
        A,X: -1, B,Y: +1.  Conversion A1<->B0 (code-odd), pair sources 00<->XB, 00<->YA, 00<->YX
        (code-even), all heads mobile.  As in Lemma C, NO letter grading with p(1)=1 makes all
        terms even (conversion: p(B)=p(A)+1; sources: p(X)=p(B), p(Y)=p(A), p(Y)=p(X)).
For every grading p of the defect letters (payload p(1)=1) we evaluate the local fixed-twist rule
of ringlib.Ring.H_rule with time-0 projector on P_p and on P_code, against the exact trace.
Writes ring_gradings.json.
"""
import itertools, json, sys
import numpy as np
from ringlib import Ring, Z_exact, herm


def toyD(L, g=0.6, h0=0.35, h1=-0.45, t=1.0, V=0.4, mu=0.3, Dd=2.0):
    on = [(1, 1, mu), (2, 2, Dd)] + herm([(1, 2, g)])
    bd = herm([((1, 0), (0, 1), -t), ((2, 0), (0, 2), h0), ((2, 1), (1, 2), h1)]) + [((1, 1), (1, 1), V)]
    return Ring(L, 3, on, bd)


def toyS(L, g=0.5, gs=(0.45, 0.4, 0.35), hop=0.3, t=1.0, V=0.4, mu=0.3, Dh=(2.0, 2.2, 1.9, 2.1), seed=3):
    # letters 0,1,A=2,B=3,X=4,Y=5
    rng = np.random.default_rng(seed)
    on = [(1, 1, mu)] + [(k, k, Dh[k - 2]) for k in range(2, 6)]
    bd = herm([((1, 0), (0, 1), -t)]) + [((1, 1), (1, 1), V)]
    bd += herm([((2, 1), (3, 0), g), ((1, 2), (0, 3), g)])            # A1 <-> B0, 1A <-> 0B
    bd += herm([((0, 0), (4, 3), gs[0]), ((0, 0), (5, 2), gs[1]), ((0, 0), (5, 4), gs[2])])
    for h in range(2, 6):
        a0, a1 = rng.uniform(0.15, 0.4), rng.choice([-1, 1]) * rng.uniform(0.15, 0.4)
        bd += herm([((h, 0), (0, h), a0), ((h, 1), (1, h), a1)])
    return Ring(L, 6, on, bd)


def run(R, name, defect_letters, betas, ndef):
    H = R.H_spin()
    out = []
    pcode = [0, 1] + [0] * ndef
    for beta in betas:
        Zs = Z_exact(H, beta)
        rows = []
        for bits in itertools.product((0, 1), repeat=ndef):
            p = [0, 1] + list(bits)
            even = R.is_even(p)
            e1 = (R.Z_rule(p, beta) - Zs) / Zs
            e2 = (R.Z_rule(p, beta, proj_p=pcode) - Zs) / Zs
            rows.append(dict(p=p, all_terms_even=even, err_projP_p=e1, err_projP_code=e2))
            print('%s L=%d beta=%.1f p(defects)=%s even=%s  err[P_p]=% .2e  err[P_code]=% .2e'
                  % (name, R.L, beta, bits, even, e1, e2), flush=True)
        out.append(dict(toy=name, L=R.L, beta=beta, Z=Zs, rows=rows))
    return out


if __name__ == '__main__':
    res = []
    for L in (4, 5, 6):
        res += run(toyD(L), 'D', [2], (0.7, 3.0), 1)
    # controls: g = 0 (no code-odd constituents)
    res += run(toyD(5, g=0.0), 'D,g=0', [2], (3.0,), 1)
    for L in (4,):
        res += run(toyS(L), 'S', [2, 3, 4, 5], (0.7, 3.0), 4)
    res += run(toyS(4, g=0.0), 'S,g=0', [2, 3, 4, 5], (3.0,), 4)
    if '--big' in sys.argv:
        res += run(toyS(5), 'S', [2, 3, 4, 5], (3.0,), 4)
    json.dump(res, open('ring_gradings.json', 'w'), indent=1)
