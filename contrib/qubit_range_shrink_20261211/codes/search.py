"""Exhaustive SAT search over family F (frame.py): all frames (l, D, c, s, e) of range r and all alphabets A of size d
for which the minimal gate satisfies EXCL, FIELD, CONS (and SPACING unless --nospacing).

Pair conditions (EXCL, FIELD, SPACING) are encoded statically: every pair of windows at offset delta that can be
simultaneously on for SOME alphabet gives a clause 'not all slot literals present'.  Slot literals y are tied to the
pattern variables x_a by y <-> OR x_a.  CONS is added lazily (counterexample-guided) from the numpy checker.
Usage: python3 search.py d r [--nospacing] [--lmax L] [--all]
"""
import sys, time, json, itertools
import numpy as np
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from frame import Frame, check, window_delta


def pair_clauses(fr, deltas):
    w, lits = fr.T_full(); r = fr.r; out = set()
    for delta in deltas:
        n = r - delta; mask = (1 << n) - 1
        g0, gd = {}, {}
        for x, ls in zip(w, lits):
            g0.setdefault(int(x) & mask, set()).add(ls)
            gd.setdefault(int(x) >> delta, set()).add(ls)
        for k, s0 in g0.items():
            for ls0 in s0:
                for lsd in gd.get(k, ()):
                    out.add(frozenset(ls0) | frozenset(lsd))
    return out


def legal_clauses(fr):
    """legal-EXCL: a legal string aligned at 0 whose window at offset delta (0<delta<l) is a minimal-gate window.
    x must be an aligned-window content (literals in fr) and a content of the window [s+delta, e+delta) of a
    legal string with grid at 0 (literals in the shifted frame)."""
    w, lits = fr.T_full(); out = set()
    for delta in range(1, fr.l):
        sh = Frame(fr.l, fr.D, fr.c, fr.s + delta, fr.e + delta, shifted=True, share=fr)
        for x, ls in zip(w, lits):
            l2 = sh.lits_of(int(x))
            if l2 is not None: out.add(frozenset(ls) | frozenset(l2))
    return out


def solve_legal(fr, d):
    cls = legal_clauses(fr); m = fr.m; P = 2 ** m; X = lambda a: a + 1
    nl = len(fr.lit_info); Y = lambda i: P + 1 + i
    S = Cadical153()
    for i in range(nl):
        ms = fr.matches(i)
        S.add_clause([-Y(i)] + [X(a) for a in ms])
        for a in ms: S.add_clause([-X(a), Y(i)])
    for c in cls:
        if not c: return [], 'unconditional-violation'
        S.add_clause([-Y(i) for i in c])
    card = CardEnc.atleast(lits=[X(a) for a in range(P)], bound=d, top_id=P + nl, encoding=EncType.seqcounter)
    for c in card.clauses: S.add_clause(c)
    if S.solve():
        mod = S.get_model(); return [[a for a in range(P) if mod[a] > 0]], 'found'
    return [], 'unsat'


def solve_frame(fr, d, spacing, find_all=False, max_iter=2000):
    l, r = fr.l, fr.r
    if spacing and 2 * l > r: return [], 'spacing-impossible'
    deltas = [x for x in range(1, r) if x < l or fr.field_bad(x) or (spacing and l < x < 2 * l)]
    lazy = False   # lazy pair clauses converge too slowly (tested); static encoding always
    cls = set() if lazy else pair_clauses(fr, deltas)
    m = fr.m; P = 2 ** m; X = lambda a: a + 1
    nl = len(fr.lit_info); Y = lambda i: P + 1 + i
    S = Cadical153()
    for i in range(nl):
        ms = fr.matches(i)
        S.add_clause([-Y(i)] + [X(a) for a in ms])
        for a in ms: S.add_clause([-X(a), Y(i)])
    for c in cls:
        if not c: return [], 'unconditional-violation'
        S.add_clause([-Y(i) for i in c])
    top = P + nl
    card = CardEnc.equals(lits=[X(a) for a in range(P)], bound=d, top_id=top, encoding=EncType.seqcounter)
    for c in card.clauses: S.add_clause(c)
    sols = []; it = 0
    while S.solve():
        it += 1
        if it > max_iter: return sols, 'iteration-limit'
        mod = S.get_model(); A = [a for a in range(P) if mod[a] > 0]
        res = check(fr, A, spacing, nwit=1000)
        pairbad = not (res['EXCL'] and res['FIELD'] and (res['SPACING'] or not spacing))
        if pairbad and lazy:
            for delta, t, o in res['wit']['PAIRall']:
                S.add_clause([-Y(i) for i in set(fr.lits_of(t)) | set(fr.lits_of(window_delta(fr, t, delta, o)))])
            continue
        if pairbad:
            raise RuntimeError('encoding bug: pair condition violated %s %s' % (A, res))
        if res['CONS']:
            sols.append(A)
            if not find_all: return sols, 'found'
            S.add_clause([-X(a) for a in A]); continue
        for delta, ton, toff, o in res['wit']['CONSall']:
            L_on = fr.lits_of(ton); L_off = fr.lits_of(toff)
            L_w = fr.lits_of(window_delta(fr, ton, delta, o)); L_w2 = fr.lits_of(window_delta(fr, toff, delta, o))
            base = [-Y(i) for i in set(L_on) | set(L_off) | set(L_w)]
            if L_w2 is None: S.add_clause(base)
            else:
                for i in L_w2: S.add_clause(base + [Y(i)])
    return sols, 'unsat' if not sols else 'all'


def frames(d, r, lmax=None):
    mmin = (d - 1).bit_length()
    for l in range(2, (lmax or r) + 1):
        for m in range(mmin, l + 1):
            for rest in itertools.combinations(range(1, l), m - 1):
                D = (0,) + rest
                if l + max(D) + 1 > r: continue
                nc = l - m
                for c in itertools.product((0, 1), repeat=nc):
                    if nc and c[0] == 1: continue      # global bit flip
                    for s in range(l + max(D) + 1 - r, 1):
                        yield Frame(l, D, c, s, s + r)


if __name__ == '__main__':
    import resource; resource.setrlimit(resource.RLIMIT_AS, (3 * 2 ** 30, 3 * 2 ** 30))   # 3 GB: fail loudly
    d, r = int(sys.argv[1]), int(sys.argv[2]); spacing = '--nospacing' not in sys.argv; legal = '--legalonly' in sys.argv
    lmax = int(sys.argv[sys.argv.index('--lmax') + 1]) if '--lmax' in sys.argv else None
    t0 = time.time(); n = 0; stats = {}; hits = []
    for fr in frames(d, r, lmax):
        n += 1; tf = time.time()
        sols, st = solve_legal(fr, d) if legal else solve_frame(fr, d, spacing)
        stats[st] = stats.get(st, 0) + 1
        if time.time() - tf > 20: print('slow frame', fr.l, fr.D, fr.c, fr.s, st, round(time.time() - tf), flush=True)
        if sols:
            A = sols[0]
            rec = dict(d=d, r=r, l=fr.l, D=fr.D, c=fr.c, s=fr.s, e=fr.e, A=A, words=fr.words(A), spacing=spacing, legalonly=legal)
            print('HIT', json.dumps(rec), flush=True); hits.append(rec)
    print(json.dumps(dict(d=d, r=r, spacing=spacing, legalonly=legal, frames=n, stats=stats, hits=len(hits), sec=round(time.time() - t0))),
          flush=True)
