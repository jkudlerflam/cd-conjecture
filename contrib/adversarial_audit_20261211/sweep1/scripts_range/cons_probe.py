"""How many frames in codes/search.py are killed ONLY by the (non-monotone) CONS condition on the minimal gate?
Runs the pair-clause SAT (EXCL/FIELD/SPACING, monotone in the gate) without CONS. Frames that are pair-SAT but
logged 'unsat' rely on the minimal-gate restriction being WLOG for CONS, which is not argued."""
import sys
sys.path.insert(0, '/tmp/audit/pylib')
sys.path.insert(0, '/home/user/cd-conjecture/contrib/qubit_range_shrink_20261211/codes')
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from search import frames, pair_clauses
from frame import check

d, r = int(sys.argv[1]), int(sys.argv[2]); spacing = '--nospacing' not in sys.argv
n = 0; pairsat = 0; consfail_ex = []
for fr in frames(d, r):
    n += 1; l = fr.l
    if spacing and 2 * l > r: continue
    deltas = [x for x in range(1, r) if x < l or fr.field_bad(x) or (spacing and l < x < 2 * l)]
    cls = pair_clauses(fr, deltas); m = fr.m; P = 2 ** m; X = lambda a: a + 1; nl = len(fr.lit_info); Y = lambda i: P + 1 + i
    S = Cadical153()
    for i in range(nl):
        ms = fr.matches(i); S.add_clause([-Y(i)] + [X(a) for a in ms])
        for a in ms: S.add_clause([-X(a), Y(i)])
    if any(not c for c in cls): continue
    for c in cls: S.add_clause([-Y(i) for i in c])
    for c in CardEnc.equals(lits=[X(a) for a in range(P)], bound=d, top_id=P + nl, encoding=EncType.seqcounter).clauses: S.add_clause(c)
    k = 0
    while S.solve() and k < 50:
        k += 1
        A = [a for a in range(P) if S.get_model()[a] > 0]
        res = check(fr, A, spacing)
        if k == 1:
            pairsat += 1
        if res['ok']:
            print('FULL HIT', fr.l, fr.D, fr.c, fr.s, fr.e, fr.words(A), flush=True); break
        if len(consfail_ex) < 5 and k == 1: consfail_ex.append((fr.l, fr.D, fr.c, fr.s, fr.e, fr.words(A), res['wit'].get('CONS')))
        S.add_clause([-X(a) for a in A])
print(dict(d=d, r=r, spacing=spacing, frames=n, pair_sat_frames=pairsat))
for e in consfail_ex: print('pair-SAT but minimal-gate CONS fails:', e)
