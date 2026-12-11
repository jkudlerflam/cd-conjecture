"""Adversary round 3: soundness controls for families/lbfam.py.
(1) positive control: the Theorem-B designs (xyz001, d=7, r=9; xyz0001, d=8, r=10) compile EVERY bond, so lbfam's full
    leaf check (node_status, all contexts) and its partial checks must not reject them, for every labelling tried.
(2) the swaps s b <-> b s used in the 'l = r-1 impossible' proof are nonzero for every member (pattern coefficients).
"""
import sys, os, itertools, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'families'))
import lbfam, bonds

def words(suffix, k):
    return [tuple(int(c) for c in format(x, '0%db' % k) + suffix) for x in range(2 ** k)]

random.seed(3)
for which, d, suffix, r in (('d7', 7, '001', 9), ('d8', 8, '0001', 10)):
    pats = bonds.d7_patterns() if which == 'd7' else bonds.d8_patterns()
    Lt = bonds.L7 if which == 'd7' else bonds.L8
    ws = [w for w in words(suffix, 3) if not (which == 'd7' and w[:3] == (0, 0, 1))][:d]
    l = len(ws[0])
    for trial in range(3):
        perm = random.sample(ws, d)
        Wd = {c: perm[c] for c in range(d)}
        st = lbfam.node_status(Wd, [], l, r, pats)
        nres = len(st[2]) if st[0] == 'open' else 'REJECT'
        # partial: first 4 letters assigned, rest unassigned
        Wp = {c: perm[c] for c in range(4)}
        stp = lbfam.node_status(Wp, list(range(4, d)), l, r, pats)
        print(which, 'r=%d' % r, 'labelling', trial, 'full:', st[0], 'residuals', nres, '| partial(4 letters):', stp[0], flush=True)
    # (2) swaps
    heads = ['A', 'B', 'XA', 'XB']
    idx = {x: k for k, x in enumerate(Lt)}
    for s in heads:
        for b in '01':
            el = (idx[b], idx[s], idx[s], idx[b])   # <b s| h |s b>
            coefs = {p: pt.get(el, 0) for p, pt in pats.items() if pt.get(el, 0)}
            el2 = (idx[s], idx[b], idx[b], idx[s])
            coefs2 = {p: pt.get(el2, 0) for p, pt in pats.items() if pt.get(el2, 0)}
            print(which, 'swap %s%s->%s%s' % (s, b, b, s), coefs, ' reverse', coefs2)
