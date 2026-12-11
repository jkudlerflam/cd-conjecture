"""Driver: python3 lbrun.py d8|d7 r [lmin lmax].
For each word length l: DFS (lbfam.search_all) over ALL letter->word assignments (labellings matter), with
(i) exact span pruning, (ii) partial necessary checks whose rejections are kept only when the residual linear form in
the couplings cannot vanish for ANY member of the family (all real coefficients of one sign; w, g, s=sqrt(lam U), hb,
lam and the unit pattern all have positive coefficients for every member).  Complete assignments that survive are
reported with the residual conditions they impose (kind 'chi' = only chi = 0 members; 'real-indefinite' = a
codimension >= 1 coupling condition), and re-checked with ../lowerbound/lb_linear.equations (mapped RHS)."""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lbfam, bonds
which, r = sys.argv[1], int(sys.argv[2])
lmin = int(sys.argv[3]) if len(sys.argv) > 3 else 1
lmax = int(sys.argv[4]) if len(sys.argv) > 4 else r - 1
if which == 'd8':
    pats, d, L = bonds.d8_patterns(), 8, bonds.L8
    order = [L.index(x) for x in ('0', '1', 'A', 'XA', 'B', 'XB', 'P', 'Q')]
else:
    pats, d, L = bonds.d7_patterns(), 7, bonds.L7
    order = [L.index(x) for x in ('0', '1', 'A', 'XA', 'B', 'XB', 'W')]
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lb_%s_r%d.jsonl' % (which, r))
for l in range(lmin, lmax + 1):
    t0 = time.time(); stats = {}; passed = []
    for W, kinds, res in lbfam.search_all(d, l, r, pats, order, stats=stats):
        full = lbfam.check(W, r, pats)
        passed.append(dict(words={L[c]: ''.join(map(str, W[c])) for c in range(d)}, kinds=sorted(map(str, kinds)),
                           residuals=[(list(E), k, {p: str(v) for p, v in rr.items()}) for E, k, rr in res[:6]],
                           lb_linear_generic_check=str(full)))
    rec = dict(bond=which, r=r, l=l, n_survive=len(passed), survivors=passed[:30],
               nodes_checked={str(k): v for k, v in stats.items()}, t=round(time.time() - t0, 1))
    print(json.dumps(rec), flush=True)
    with open(out, 'a') as f:
        f.write(json.dumps(rec) + '\n')
