"""Exact necessary condition for an EXACT CODEWORD COMPILER (class C_inv) with words W and range r.

For a one-site-invariant H_L = sum_i T^i Q T^-i (Q arbitrary operator on r consecutive qubits), the conditions
  (INV)  <tau|H_L|sigma> = 0  for sigma legal (alignment 0), tau not legal,
  (PAR)  <sigma'|H_L|sigma> = <s'|P(h)|s>  for sigma, sigma' legal, sigma != sigma'
are linear in Q.  They split by the difference shape E = supp(sigma xor sigma') (normalised to min E = 0):
the unknowns of shape E are f_t(y) = <y xor E@t| Q |y>, t = 0..r-span(E), and one equation per legal
context sigma and position p:   sum_t f_t(sigma[p-t, p-t+r)) = target(sigma, p).
target = parent matrix element if sigma xor E@p is legal (at alignment 0), else 0.
Feasibility for a positive-measure set of bonds h  <=>  feasibility for every elementary bond symbol
(linearity, see README), so targets are kept as formal symbols and we test whether every symbol column lies in
the column space of the 0/1 matrix, by exact rational elimination.

Only shapes with a nonzero target somewhere matter (single-word changes and two-adjacent-word changes); other
shapes are solved by f = 0.  The diagonal (E = empty) is NOT used: the bound does not need it.
The equations are generated from bi-infinite legal strings: they are exactly the equations of rings of N words
for any N larger than the number of words in a context (plus 2), so the conclusion holds for every such N.
"""
import itertools, sys
from fractions import Fraction
from common import concat, diffset


def shapes(W):
    l = len(W[0]); d = len(W)
    single, double = set(), set()
    for a in range(d):
        for a2 in range(d):
            if a != a2:
                single.add(diffset(W[a], W[a2]))
    for D1 in single:
        for D2 in single:
            E = tuple(sorted(set(D1) | {x + l for x in D2}))
            m0 = E[0]
            double.add(tuple(x - m0 for x in E))
    single = {tuple(x - D[0] for x in D) for D in single}
    return single | double


def equations(W, r, E):
    """Yield (vars, rhs) with vars a tuple of (t, y) and rhs a frozenset of (symbol, coef)."""
    l = len(W[0]); d = len(W)
    widx = {w: i for i, w in enumerate(W)}
    s = E[-1] + 1; m = r - s
    for phi in range(l):
        p = phi
        k0 = (p - m) // l; k1 = (p + s + m - 1) // l
        nwords = k1 - k0 + 1
        base = k0 * l
        for seq in itertools.product(range(d), repeat=nwords):
            sig = concat(seq, W)
            # changed words
            new = list(sig)
            for e in E:
                q = p + e - base
                new[q] ^= 1
            legal = True; changed = []
            kk0 = (p) // l; kk1 = (p + s - 1) // l
            for k in range(kk0, kk1 + 1):
                j = k - k0
                nw = tuple(new[j * l:(j + 1) * l])
                if nw not in widx:
                    legal = False; break
                if widx[nw] != seq[j]:
                    changed.append((k, widx[nw]))
            vars_ = tuple((t, sig[p - t - base: p - t - base + r]) for t in range(m + 1))
            desc = (phi, seq, None, None)
            if not legal or len(changed) == 0:
                yield vars_, frozenset(), desc; continue
            if len(changed) == 2 and changed[1][0] == changed[0][0] + 1:
                (ka, a2), (kb, b2) = changed
                a, b = seq[ka - k0], seq[kb - k0]
                yield vars_, frozenset({(('2', a, b, a2, b2), 1)}), desc; continue
            if len(changed) >= 2:
                yield vars_, frozenset(), desc; continue
            (k, c2), = changed
            c = seq[k - k0]
            # neighbours
            lefts = [seq[k - 1 - k0]] if k - 1 >= k0 else range(d)
            rights = [seq[k + 1 - k0]] if k + 1 <= k1 else range(d)
            for x in lefts:
                for z in rights:
                    sym1 = ('L', x, c, c2)   # h(x c -> x c2)
                    sym2 = ('R', c, z, c2)   # h(c z -> c2 z)
                    yield vars_, frozenset({(sym1, 1), (sym2, 1)}), (phi, seq, x, z)


class Inconsistent(Exception):
    pass


def solve(eqs, track=False):
    """Exact rational elimination. eqs: iterable of (vars tuple, rhs frozenset, desc).
    Returns None if consistent, else (kind, certificate) where certificate is a list of (coef, desc) such that
    sum coef * equation has zero left-hand side and nonzero right-hand side (when track=True or kind is
    'duplicate-lhs')."""
    vid = {}
    seen = {}
    descs = []
    pivots = {}  # var id -> (row, rhs, comb); row has coefficient 1 at the pivot var = max id
    for vars_, rhs, desc in eqs:
        if vars_ in seen:
            j, rhs0 = seen[vars_]
            if rhs0 != rhs:
                return ('duplicate-lhs', [(1, descs[j]), (-1, desc)])
            continue
        n = len(descs)
        descs.append(desc)
        seen[vars_] = (n, rhs)
        row = {}
        for v in vars_:
            i = vid.setdefault(v, len(vid))
            row[i] = row.get(i, 0) + 1
        rh = {sym: Fraction(c) for sym, c in rhs}
        comb = {n: Fraction(1)} if track else None
        while row:
            piv = max(row)
            if piv in pivots:
                c = row[piv]
                prow, prhs, pcomb = pivots[piv]
                for dst, src_ in ((row, prow), (rh, prhs)) + (((comb, pcomb),) if track else ()):
                    for j, cj in src_.items():
                        v = dst.get(j, 0) - c * cj
                        if v == 0:
                            dst.pop(j, None)
                        else:
                            dst[j] = v
            else:
                c = Fraction(row[piv])
                row = {j: Fraction(v) / c for j, v in row.items()}
                rh = {sy: v / c for sy, v in rh.items()}
                if track:
                    comb = {j: v / c for j, v in comb.items()}
                pivots[piv] = (row, rh, comb)
                break
        else:
            if rh:
                cert = [(c, descs[j]) for j, c in comb.items()] if track else None
                return ('combination', cert)
    return None


def check(W, r, want_cert=False):
    l = len(W[0])
    S = sorted(shapes(W), key=lambda E: -E[-1])
    if S[0][-1] + 1 > r:
        return ('span', S[0], None, None)
    for E in S:
        res = solve(equations(W, r, E))
        if res is not None:
            if res[0] == 'combination' and want_cert:
                res = solve(equations(W, r, E), track=True)
            return ('shape', E, res[0], res[1])
    return None


if __name__ == '__main__':
    r = int(sys.argv[1])
    W = [tuple(int(c) for c in w) for w in sys.argv[2:]]
    print(check(W, r))
