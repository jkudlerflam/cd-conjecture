"""Driver: python3 lbrun.py d8|d7 r [lmin lmax]. For each word length l: DFS (lbfam.search) over all letter->word
assignments with span pruning and partial necessary checks (generic in the bond's parameter family); each surviving
complete assignment is re-checked with the full system built by ../lowerbound/lb_linear.equations (mapped RHS).
Also, every node rejected generically is NOT re-tried at the member point here; see lbpoint.py."""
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
    for W in lbfam.search(d, l, r, pats, order, stats=stats):
        full = lbfam.check(W, r, pats)
        passed.append(dict(words={L[c]: ''.join(map(str, W[c])) for c in range(d)}, full_check=full is None))
    rec = dict(bond=which, r=r, l=l, n_pass=len(passed), passed=passed[:20], nodes_checked=stats,
               t=round(time.time() - t0, 1))
    print(json.dumps(rec), flush=True)
    with open(out, 'a') as f:
        f.write(json.dumps(rec) + '\n')
