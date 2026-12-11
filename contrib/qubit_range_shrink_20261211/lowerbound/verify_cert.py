"""Independent verifier of infeasibility certificates produced by lb_linear.py (shares no code with it).

A certificate for (W, r, E) is a list of (coef, (phi, seq, x, z)): legal context = words seq placed from word index
k0 = floor((phi - m)/l) (m = r - span E), E applied at position phi; x, z = neighbour words used for a
single-word change when they lie outside seq (None otherwise).  We recompute, from scratch:
  * the left-hand side: the multiset of (t, window content) over all r-windows containing E@phi,
  * the right-hand side: <sigma'|P(h)|sigma> as a formal combination of bond-matrix symbols,
and check  sum coef*LHS = 0  and  sum coef*RHS != 0.
"""
from fractions import Fraction
from collections import defaultdict


def lhs_rhs(W, r, E, phi, seq, x, z):
    l = len(W[0])
    s = max(E) + 1
    m = r - s
    k0 = (phi - m) // l
    bits = {}
    for j, a in enumerate(seq):
        for q in range(l):
            bits[(k0 + j) * l + q] = W[a][q]
    lhs = []
    for t in range(m + 1):
        start = phi - t
        lhs.append((t, tuple(bits[start + q] for q in range(r))))
    new = dict(bits)
    for e in E:
        new[phi + e] ^= 1
    words = {}
    for j, a in enumerate(seq):
        words[k0 + j] = a
    changed = {}
    for k in words:
        w = tuple(new[k * l + q] for q in range(l))
        if w != W[words[k]]:
            if w not in W:
                return lhs, {}
            changed[k] = W.index(w)
    ks = sorted(changed)
    rhs = defaultdict(Fraction)
    if len(ks) == 2 and ks[1] == ks[0] + 1:
        rhs[('2', words[ks[0]], words[ks[1]], changed[ks[0]], changed[ks[1]])] += 1
    elif len(ks) == 1:
        k = ks[0]
        left = words.get(k - 1, x)
        right = words.get(k + 1, z)
        assert left is not None and right is not None
        rhs[('L', left, words[k], changed[k])] += 1
        rhs[('R', words[k], right, changed[k])] += 1
    return lhs, dict(rhs)


def verify(W, r, E, cert):
    W = [tuple(w) for w in W]
    tot_l = defaultdict(Fraction); tot_r = defaultdict(Fraction)
    for coef, (phi, seq, x, z) in cert:
        lhs, rhs = lhs_rhs(W, r, E, phi, seq, x, z)
        for v in lhs:
            tot_l[v] += Fraction(coef)
        for sy, c in rhs.items():
            tot_r[sy] += Fraction(coef) * c
    return all(v == 0 for v in tot_l.values()) and any(v != 0 for v in tot_r.values())
