"""Codeword lower bound (class C_inv of ../lowerbound) for a FIXED sparse bond family.

Unlike Theorem A, no "positive measure in Herm => all h" step is used.  The family is the actual parameter family of the
bond, h_offdiag = sum_p p * pattern_p (bonds.py).  A compiler for a member h with words W and range r exists only if
the off-diagonal linear system (*) of ../lowerbound/lb_linear.py is solvable with right-hand side b(h) = sum_p p b_p.
  * family-generic: solvable for a positive-measure set of parameter values <=> solvable for each pattern b_p
    separately (the solvable set is an affine subspace of the parameter space).
  * fixed member: only b(h) must be in the column space.  Every rejection is re-tested at the member's actual
    couplings (see `point`), i.e. with b(h) for numerical parameter values (exact rationals).
The search runs over ALL assignments letter -> word (labellings matter: the bond is not symmetric), word length l,
with exact pruning by the span condition of every nonzero two-word element: a transition (a b -> a2 b2) of the bond
with a != a2, b != b2 changes qubits diff(w_a,w_a2) u (l + diff(w_b,w_b2)); a range-r term cannot do it unless that
span is <= r (else LHS = 0 and RHS != 0).  The bond has swaps s b <-> b s, which give r >= l + 1, so l <= r - 1.
Symmetries used: global bit flip and rotation of the word (Lemma 3 of ../lowerbound: if all words share bit 0, rotate)
-- we simply require position 0 to vary (WLOG by Lemma 3) and w_{first letter} to start with 0 (bit flip).
"""
import sys, os, itertools, json, time
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'lowerbound'))
sys.path.insert(0, HERE)
import lb_linear as LB          # noqa: E402
from common import diffset      # noqa: E402
import bonds                    # noqa: E402


def symbol_elem(sym):
    if sym[0] == '2':
        _, a, b, a2, b2 = sym; return (a2, b2, a, b)
    if sym[0] == 'L':
        _, x, c, c2 = sym; return (x, c2, x, c)
    _, c, z, c2 = sym; return (c2, z, c, z)


def mapped_equations(W, r, E, pats, point=None):
    """Equations of shape E with RHS mapped to the parameter family (dict param -> coef), or, with point =
    {param: Fraction}, to the two real components ('re', 'im' (chi carries a factor i))."""
    for vars_, rhs, desc in LB.equations(W, r, E):
        out = {}
        for sym, c in rhs:
            el = symbol_elem(sym)
            for p, pt in pats.items():
                v = pt.get(el, 0)
                if v:
                    if point is None:
                        key, val = p, Fraction(c * v)
                    else:
                        key, val = ('im' if p == 'chi' else 're'), Fraction(c * v) * point[p]
                    out[key] = out.get(key, 0) + val
        yield vars_, frozenset((k, v) for k, v in out.items() if v != 0), desc


def two_word_elems(pats):
    els = set()
    for pt in pats.values():
        for (a2, b2, a, b), v in pt.items():
            if v and a != a2 and b != b2:
                els.add((a2, b2, a, b))
    return els


def span_ok(W, l, r, el):
    a2, b2, a, b = el
    E = list(diffset(W[a], W[a2])) + [l + x for x in diffset(W[b], W[b2])]
    return max(E) - min(E) + 1 <= r


def assignments(d, l, r, pats, order=None):
    """DFS over letter -> word assignments satisfying all two-word span constraints, distinct words,
    w_0 starts with 0 (bit-flip symmetry); position 0 varies is checked at the leaf."""
    els = two_word_elems(pats)
    order = order or list(range(d))
    words = [tuple((x >> (l - 1 - i)) & 1 for i in range(l)) for x in range(1 << l)]
    # constraints indexed by the letter assigned last among the four
    W = [None] * d
    pos = {c: k for k, c in enumerate(order)}
    cons = {k: [] for k in range(d)}
    for el in els:
        k = max(pos[x] for x in el)
        cons[k].append(el)

    def rec(k):
        if k == d:
            if len({w[0] for w in W}) > 1:
                yield list(W)
            return
        c = order[k]
        used = {tuple(W[x]) for x in order[:k]}
        for w in words:
            if k == 0 and w[0] == 1:
                continue
            if w in used:
                continue
            W[c] = w
            if all(span_ok(W, l, r, el) for el in cons[k]):
                yield from rec(k + 1)
        W[c] = None
    yield from rec(0)


def check(W, r, pats, point=None):
    S = sorted(LB.shapes(W), key=lambda E: -E[-1])
    for E in S:
        res = LB.solve(mapped_equations(W, r, E, pats, point))
        if res is not None:
            return (E, res[0])
    return None


def run(name, d, pats, r, lmax=None, point=None, limit=None, log=None):
    t0 = time.time(); summary = {}
    for l in range(1, (lmax or r - 1) + 1):
        n = 0; npass = 0; npass_point = 0; examples = []
        for W in assignments(d, l, r, pats):
            n += 1
            res = check(W, r, pats)
            if res is None:
                npass += 1
                if len(examples) < 5:
                    examples.append([''.join(map(str, w)) for w in W])
            elif point is not None:
                if check(W, r, pats, point) is None:
                    npass_point += 1
                    if len(examples) < 5:
                        examples.append(('point-only', [''.join(map(str, w)) for w in W]))
            if limit and n >= limit:
                break
        summary[l] = dict(assignments=n, pass_generic=npass, pass_point_only=npass_point, examples=examples)
        rec = dict(bond=name, r=r, l=l, **summary[l], t=round(time.time() - t0, 1))
        print(json.dumps(rec), flush=True)
        if log:
            with open(log, 'a') as f:
                f.write(json.dumps(rec) + '\n')
    return summary


# ---------------- partial-assignment necessary check (own equation generator) ----------------------------
def _zero(pats, els):
    return all(pt.get(el, 0) == 0 for pt in pats.values() for el in els)


def _val(pats, terms, point=None):
    out = {}
    for el, c in terms:
        for p, pt in pats.items():
            v = pt.get(el, 0)
            if v:
                key = p if point is None else ('im' if p == 'chi' else 're')
                val = Fraction(c * v) * (1 if point is None else point[p])
                out[key] = out.get(key, 0) + val
    return frozenset((k, v) for k, v in out.items() if v != 0)


def partial_equations(Wd, U, l, r, E, pats, point=None, ctx=None):
    """Wd: dict letter -> word (assigned), U: unassigned letters.  Contexts use assigned letters only.  An equation is
    kept only if its target is determined: changed blocks equal assigned words, or every completion (block = word of an
    unassigned letter, or not a word) gives target 0."""
    A = sorted(Wd) if ctx is None else sorted(ctx); widx = {w: c for c, w in Wd.items()}
    s = E[-1] + 1; m = r - s
    for p in range(l):
        k0 = (p - max(m, 0)) // l; k1 = (p + s - 1 + max(m, 0)) // l
        base = k0 * l
        for seq in itertools.product(A, repeat=k1 - k0 + 1):
            sig = [b for c in seq for b in Wd[c]]
            new = list(sig)
            for e in E:
                new[p + e - base] ^= 1
            vars_ = tuple((t, tuple(sig[p - t - base: p - t - base + r])) for t in range(m + 1))
            ch = []
            for k in range(p // l, (p + s - 1) // l + 1):
                j = k - k0
                nb = tuple(new[j * l:(j + 1) * l])
                if nb != tuple(sig[j * l:(j + 1) * l]):
                    ch.append((k, j, widx.get(nb)))     # None = unknown (unassigned letter's word, or no word)
            desc = (p, seq)
            if len(ch) == 0:
                continue
            if len(ch) >= 3 or (len(ch) == 2 and ch[1][0] != ch[0][0] + 1):
                yield vars_, frozenset(), desc; continue
            if len(ch) == 2:
                (_, ja, a2), (_, jb, b2) = ch
                a, b = seq[ja], seq[jb]
                A2 = [a2] if a2 is not None else U
                B2 = [b2] if b2 is not None else U
                if a2 is not None and b2 is not None:
                    yield vars_, _val(pats, [((a2, b2, a, b), 1)], point), desc
                elif _zero(pats, [(x, y, a, b) for x in A2 for y in B2]):
                    yield vars_, frozenset(), desc
                continue
            (_, j, c2), = ch
            c = seq[j]
            xs = [seq[j - 1]] if j - 1 >= 0 else A
            zs = [seq[j + 1]] if j + 1 < len(seq) else A
            for x in xs:
                for z in zs:
                    if c2 is not None:
                        yield vars_, _val(pats, [((x, c2, x, c), 1), ((c2, z, c, z), 1)], point), (p, seq, x, z)
                    elif _zero(pats, [el for cc in U for el in ((x, cc, x, c), (cc, z, c, z))]):
                        yield vars_, frozenset(), (p, seq, x, z)


def partial_shapes(Wd, l):
    ws = list(Wd.values()); single = set()
    for u in ws:
        for v in ws:
            if u != v:
                single.add(diffset(u, v))
    out = set()
    for D1 in single:
        out.add(tuple(x - D1[0] for x in D1))
        for D2 in single:
            Ee = sorted(set(D1) | {x + l for x in D2})
            out.add(tuple(x - Ee[0] for x in Ee))
    return sorted(out, key=lambda e: -e[-1])


def partial_check(Wd, U, l, r, pats, point=None):
    for E in partial_shapes(Wd, l):
        res = LB.solve(partial_equations(Wd, U, l, r, E, pats, point))
        if res is not None:
            return (E, res[0])
    return None


def search(d, l, r, pats, order, point=None, check_from=2, stats=None):
    """DFS with span pruning and partial linear checks; yields complete assignments passing the full
    (generic-family, or point) partial check with U empty (= the full system restricted to bounded contexts)."""
    els = two_word_elems(pats)
    pos = {c: k for k, c in enumerate(order)}
    cons = {k: [] for k in range(d)}
    for el in els:
        cons[max(pos[x] for x in el)].append(el)
    words = [tuple((x >> (l - 1 - i)) & 1 for i in range(l)) for x in range(1 << l)]
    W = [None] * d
    stats = stats if stats is not None else {}

    def rec(k):
        if k == d:
            if len({w[0] for w in W}) > 1:
                yield list(W)
            return
        c = order[k]
        used = {W[x] for x in order[:k]}
        for w in words:
            if (k == 0 and w[0] == 1) or w in used:
                continue
            W[c] = w
            if not all(span_ok(W, l, r, el) for el in cons[k]):
                continue
            if k >= check_from:
                Wd = {x: W[x] for x in order[:k + 1]}
                stats[k] = stats.get(k, 0) + 1
                if partial_check(Wd, order[k + 1:], l, r, pats, point) is not None:
                    continue
            yield from rec(k + 1)
        W[c] = None
    yield from rec(0)


# ---------------- residual-classifying solver (all members of the family at once) -------------------------
FULL_INTERIOR = False
W_MAX = Fraction(1, 2)     # members: 0 < w <= 1/2 (d8_arbitrary_chirality, d7 trimer); g, s, hb, lam > 0 free


def can_vanish(re):
    """Can c1 + cw w + sum_free c_p p vanish for some 0 < w <= W_MAX and free positive p?"""
    c0 = re.get('1', 0); cw = re.get('w', 0)
    free = [c for p, c in re.items() if p not in ('1', 'w')]
    lo_v, hi_v = sorted((c0, c0 + cw * W_MAX))     # values of c0 + cw w; endpoint c0 (w=0) is excluded
    lo_open = (lo_v == c0 and cw != 0); hi_open = (hi_v == c0 and cw != 0)
    has_neg = lo_v < 0; has_pos = hi_v > 0
    if cw == 0:
        has_neg, has_pos, zero = c0 < 0, c0 > 0, c0 == 0
    else:
        zero = (lo_v < 0 < hi_v) or (lo_v == 0 and not lo_open) or (hi_v == 0 and not hi_open)
    if any(c > 0 for c in free) and any(c < 0 for c in free):
        return True
    if not free:
        return zero
    if all(c > 0 for c in free):
        return has_neg
    return has_pos
POSITIVE = {'1', 'w', 'g', 's', 'hb', 'lam'}   # coefficients of the real patterns are positive for every member


def classify(res):
    """res: dict param -> coef, a residual (combination of equations with zero LHS).  The members for which the
    system is solvable must satisfy res == 0 (real part: real params; imaginary part: chi).  Returns
    'real-definite' (no member with these signs: all real coefs of one sign), 'real-indefinite' (a codimension>=1
    condition on the couplings), 'chi' (forces chi = 0) or None."""
    re = {p: c for p, c in res.items() if p != 'chi'}
    if re:
        return 'real-indefinite' if can_vanish(re) else 'real-definite'
    if res.get('chi'):
        return 'chi'
    return None


def solve_all(eqs, stop_on_definite=True):
    """Exact elimination that does not stop at the first inconsistency: returns the list of (kind, residual)."""
    from fractions import Fraction as Fr
    vid = {}; seen = {}; pivots = {}; found = []
    for vars_, rhs, desc in eqs:
        rh = {sym: Fr(c) for sym, c in rhs}
        if vars_ in seen:
            r0 = seen[vars_]
            diff = dict(rh)
            for k, v in r0.items():
                diff[k] = diff.get(k, 0) - v
            diff = {k: v for k, v in diff.items() if v != 0}
            if diff:
                kind = classify(diff); found.append((kind, diff))
                if stop_on_definite and kind == 'real-definite':
                    return found
            continue
        seen[vars_] = rh
        row = {}
        for v in vars_:
            i = vid.setdefault(v, len(vid))
            row[i] = row.get(i, 0) + 1
        rh = dict(rh)
        while row:
            piv = max(row)
            if piv in pivots:
                c = row[piv]; prow, prhs = pivots[piv]
                for dst, src_ in ((row, prow), (rh, prhs)):
                    for j, cj in src_.items():
                        v = dst.get(j, 0) - c * cj
                        if v == 0:
                            dst.pop(j, None)
                        else:
                            dst[j] = v
            else:
                c = Fr(row[piv])
                row = {j: Fr(v) / c for j, v in row.items()}
                rh = {sy: v / c for sy, v in rh.items()}
                pivots[piv] = (row, rh)
                break
        else:
            if rh:
                kind = classify(rh); found.append((kind, rh))
                if stop_on_definite and kind == 'real-definite':
                    return found
    return found


def node_status(Wd, U, l, r, pats, ctx_letters=None):
    """Run all partial shapes; return ('reject', E, residual) on a real-definite residual, else
    ('open', set of residual kinds, list of residuals)."""
    kinds = set(); resid = []
    Wc = Wd if ctx_letters is None else Wd
    for E in partial_shapes(Wd, l):
        eqs = partial_equations(Wd, U, l, r, E, pats, ctx=ctx_letters)
        for kind, res in solve_all(eqs):
            if kind == 'real-definite':
                return ('reject', E, res)
            kinds.add(kind); resid.append((E, kind, res))
    return ('open', kinds, resid)


def search_all(d, l, r, pats, order, check_from=2, stats=None):
    """DFS; prunes only on residuals that no member can satisfy.  Yields (W, kinds, residuals) for complete
    assignments not rejected."""
    els = two_word_elems(pats)
    pos = {c: k for k, c in enumerate(order)}
    cons = {k: [] for k in range(d)}
    for el in els:
        cons[max(pos[x] for x in el)].append(el)
    words = [tuple((x >> (l - 1 - i)) & 1 for i in range(l)) for x in range(1 << l)]
    W = [None] * d
    stats = stats if stats is not None else {}

    def rec(k):
        if k == d:
            if len({w[0] for w in W}) > 1:
                Wd = {x: W[x] for x in range(d)}
                # cheap passes first: contexts restricted to 2- and 3-letter sub-alphabets (subsets of the equations)
                for size in (2, 3, 4):
                    for sub in itertools.combinations(range(d), size):
                        if node_status(Wd, [], l, r, pats, ctx_letters=set(sub))[0] == 'reject':
                            stats['leaf_cheap_reject'] = stats.get('leaf_cheap_reject', 0) + 1
                            return
                stats['leaf_full'] = stats.get('leaf_full', 0) + 1
                st = node_status(Wd, [], l, r, pats)
                if st[0] == 'open':
                    yield list(W), st[1], st[2]
            return
        c = order[k]
        used = {W[x] for x in order[:k]}
        for w in words:
            if (k == 0 and w[0] == 1) or w in used:
                continue
            W[c] = w
            if not all(span_ok(W, l, r, el) for el in cons[k]):
                continue
            if check_from <= k < d - 1:
                Wd = {x: W[x] for x in order[:k + 1]}
                stats[k] = stats.get(k, 0) + 1
                # contexts restricted to 3-letter sub-alphabets containing the new letter (subsets of the
                # equations: rejections are rigorous); the full context set is used only at the leaves.
                rej = False
                for sub in itertools.chain(itertools.combinations(order[:k], 1),
                                           itertools.combinations(order[:k], min(2, k))):
                    st = node_status(Wd, order[k + 1:], l, r, pats, ctx_letters=set(sub) | {c})
                    if st[0] == 'reject':
                        rej = True; break
                if rej:
                    stats['reject%d' % k] = stats.get('reject%d' % k, 0) + 1
                    continue
                if FULL_INTERIOR and node_status(Wd, order[k + 1:], l, r, pats)[0] == 'reject':
                    continue
            yield from rec(k + 1)
        W[c] = None
    yield from rec(0)


if __name__ == '__main__':
    which, r = sys.argv[1], int(sys.argv[2])
    lmax = int(sys.argv[3]) if len(sys.argv) > 3 else None
    if which == 'd8':
        pats = bonds.d8_patterns(); d = 8
        # member point: t = 1/4 schedule (g = t, lam = t^5, U = t^-30 => s = sqrt(lam U) = 2^25), w = 1/2, chi arbitrary
        point = {'1': Fraction(1), 'w': Fraction(1, 2), 'g': Fraction(1, 4), 's': Fraction(2 ** 25), 'chi': Fraction(1)}
    else:
        pats = bonds.d7_patterns(); d = 7
        # t = 1/4: g = 1/4, hb = 64, lam = 4^-5, w = 1/2
        point = {'1': Fraction(1), 'w': Fraction(1, 2), 'g': Fraction(1, 4), 'hb': Fraction(64),
                 'lam': Fraction(1, 4 ** 5), 'chi': Fraction(1)}
    run(which, d, pats, r, lmax, point, log=os.path.join(HERE, 'lbfam_%s_r%d.jsonl' % (which, r)))
