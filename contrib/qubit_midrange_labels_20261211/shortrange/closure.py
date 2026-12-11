"""Unbounded-length version of routes.py: since every anchored saturated leg has net cost j_a - j_b (first leg
3 - j, last leg 3 + j), EVERY path c -> ... -> c' in the leg graph has total order exactly 6.  So an order-6
saturated anchored route of any length exists iff c' is reachable.  BFS closure over intermediate states confined to
[lo-PAD, hi+PAD] with at most NMAX particles.
Usage: python closure.py q R PAD NMAX"""
import sys, os, json, time
sys.argv = sys.argv[:1] + [sys.argv[1], sys.argv[2], '1', sys.argv[4]] + [sys.argv[3]]
q = int(sys.argv[1]); R = int(sys.argv[2]); PAD = int(sys.argv[5])
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'routes.py')).read().split('ex = [e for e')[0])
ex = [e for e in exchanges(m, lev, 12, 2) if (e[1][1] - e[1][0]) % m != (e[1][0] - e[1][1]) % m][:6]
out = []
for s, c, cp in ex[:2]:
    lo = min(c[0], cp[0]) - PAD; hi = max(c[-1], cp[-1]) + PAD
    c = tuple(c); cp = tuple(cp)
    last = neighbours(cp, None, lo, hi)
    seen = set(neighbours(c, None, lo, hi)); front = list(seen)
    while front:
        new = []
        for a in front:
            for b in neighbours(a, lv(a), lo, hi):
                if b not in seen:
                    seen.add(b); new.append(b)
        front = new
    hit = sorted(seen & set(last))
    rec = dict(c=list(c), cp=list(cp), reachable=len(seen), connects=bool(hit), examples=[list(h) for h in hit[:5]])
    lvls = {}
    for b in seen:
        lvls[str(lv(b))] = lvls.get(str(lv(b)), 0) + 1
    rec['levels'] = lvls
    out.append(rec); print(q, R, PAD, NMAX, rec, round(time.time() - t0, 1), flush=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'closure_q%d_R%d_pad%d_n%d.json' % (q, R, PAD, NMAX)), 'w'), indent=1)
