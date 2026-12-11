"""Theorem-1 instances NOT in family F: field F1 with distinct residues mod l but span >= l ('interleaved'
fields: one symbol's bits spread over two word-periods). Exhaustive over l, F1 (min 0), constants, windows,
alphabets (cap on C(2^m,d)); minimal gate pair filter, then gext (all closure gates >= T(A))."""
import sys, itertools, json, time
from math import comb
sys.path.insert(0, '/tmp/audit/sweep2/c')
from mychk import gate_set, conditions
from gext import gext
d, r = int(sys.argv[1]), int(sys.argv[2]); spacing = '--nospacing' not in sys.argv
cap = int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3].isdigit() else 20000
mmin = max(1, (d - 1).bit_length()); t0 = time.time()
nfr = npair = 0; hits = []; skipped = 0
for l in range(1, r):
    for m in range(mmin, l + 1):
        # F1 = {0 < p1 < ...}, distinct residues, span >= l, l + span + 1 <= r
        for rest in itertools.combinations(range(1, r - l), m - 1):
            F1 = (0,) + rest
            if len({p % l for p in F1}) < m or max(F1) < l or l + max(F1) + 1 > r: continue
            nonR = [q for q in range(l) if q not in {p % l for p in F1}]
            for c in itertools.product((0, 1), repeat=len(nonR)):
                if c and c[0] == 1: continue
                cst = dict(zip(nonR, c))
                for s in range(l + max(F1) + 1 - r, 1):
                    e = s + r; nfr += 1
                    if spacing and 2 * l > r: continue
                    if comb(2 ** m, d) > cap: skipped += 1; continue
                    anyp = False
                    for A in itertools.combinations(range(2 ** m), d):
                        T = gate_set(l, list(F1), cst, A, s, e)
                        res = conditions(l, list(F1), r, s, T, want=())
                        if not (res['EXCL'] and res['FIELD'] and (res['SPACING'] or not spacing)): continue
                        anyp = True
                        sat, G, G0 = gext(l, F1, cst, list(A), s, e, spacing, return_model=True)
                        if sat: hits.append((l, F1, c, s, e, A, G, G0)); print('HIT', hits[-1], flush=True); break
                    npair += anyp
print(json.dumps(dict(d=d, r=r, spacing=spacing, interleaved_frames=nfr, pair_ok_frames=npair, skipped_by_cap=skipped,
                      hits=len(hits), sec=round(time.time() - t0))))
