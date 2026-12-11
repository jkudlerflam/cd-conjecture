"""For every frame of codes/search.frames(d,r) and EVERY alphabet A whose minimal gate passes the monotone pair
conditions (enumerated with codes' pair-clause SAT + blocking, each re-verified with mychk), search all larger
closure gates with gext. Reports any hit (would break 'optimal within F' modulo caveat 1)."""
import sys, time, json
sys.path.insert(0, '/tmp/audit/pylib'); sys.path.insert(0, '/tmp/audit/sweep2/c')
sys.path.insert(0, '/home/user/cd-conjecture/contrib/qubit_range_shrink_20261211/codes')
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from search import frames, pair_clauses
from mychk import gate_set, conditions
from gext import gext
d, r = int(sys.argv[1]), int(sys.argv[2]); spacing = '--nospacing' not in sys.argv
cap = 5000; t0 = time.time(); nfr = npf = nA = 0; hits = []; capped = 0
for fr in frames(d, r):
    nfr += 1; l = fr.l
    if spacing and 2 * l > r: continue
    deltas = [x for x in range(1, r) if x < l or fr.field_bad(x) or (spacing and l < x < 2 * l)]
    cls = pair_clauses(fr, deltas)
    if any(not c for c in cls): continue
    m = fr.m; P = 2 ** m; X = lambda a: a + 1; nl = len(fr.lit_info); Y = lambda i: P + 1 + i
    S = Cadical153()
    for i in range(nl):
        ms = fr.matches(i); S.add_clause([-Y(i)] + [X(a) for a in ms])
        for a in ms: S.add_clause([-X(a), Y(i)])
    for c in cls: S.add_clause([-Y(i) for i in c])
    for c in CardEnc.equals(lits=[X(a) for a in range(P)], bound=d, top_id=P + nl, encoding=EncType.seqcounter).clauses: S.add_clause(c)
    k = 0
    while S.solve():
        k += 1
        if k > cap: capped += 1; break
        A = [a for a in range(P) if S.get_model()[a] > 0]; S.add_clause([-X(a) for a in A])
        cst = dict(fr.const)
        res = conditions(l, list(fr.D), r, fr.s, gate_set(l, list(fr.D), cst, A, fr.s, fr.e), want=())
        assert res['EXCL'] and res['FIELD'] and (res['SPACING'] or not spacing), ('pair mismatch', fr.D, A)
        nA += 1
        sat, G, G0 = gext(l, fr.D, cst, A, fr.s, fr.e, spacing, return_model=True)
        if sat:
            hits.append(dict(l=l, D=fr.D, c=fr.c, s=fr.s, e=fr.e, words=fr.words(A), G=G, G0=G0)); print('HIT', hits[-1], flush=True)
    if k: npf += 1
print(json.dumps(dict(d=d, r=r, spacing=spacing, frames=nfr, pair_sat_frames=npf, alphabets_tested=nA, capped_frames=capped,
                      ext_gate_hits=len(hits), sec=round(time.time() - t0))), flush=True)
