"""[proved by enumeration] Minimal range of a DIRECT (single-term) label-exchange move on P4.
A move in -> out (same N) on a window of R sites must touch every site of in^out; its minimal range is
span(in ^ out).  We enumerate all P4-compatible local patterns (consecutive gaps allowed, |gaps| measured
inside the window) with N <= 4, and moves that keep every residue count N_a but change the ordered
residue word (= label exchange incl. passing).  Output: minimal span per branch and the minimal moves."""
import itertools, json
BR = {1: dict(m=4, ok=lambda g: g >= 4), 3: dict(m=3, ok=lambda g: g >= 3 and g != 4)}
out = {}
for q, br in BR.items():
    m, ok = br['m'], br['ok']
    W = 16
    pats = []
    for N in (2, 3, 4):
        for c in itertools.combinations(range(W), N):
            if all(ok(c[i+1]-c[i]) for i in range(N-1)):
                pats.append(c)
    best = None; moves = []
    byN = {}
    for p in pats:
        byN.setdefault(len(p), []).append(p)
    for N, ps in byN.items():
        for a in ps:
            if a[0] != 0:          # translate: in-pattern starts at 0 (out may extend left)
                continue
            for b in ps:
                for sh in range(-4, 5):
                    bb = tuple(x+sh for x in b)
                    if sorted(x % m for x in a) != sorted(x % m for x in bb):
                        continue
                    if [x % m for x in a] == [x % m for x in bb]:
                        continue
                    d = set(a) ^ set(bb)
                    span = max(d) - min(d) + 1
                    if best is None or span < best:
                        best = span; moves = []
                    if span == best:
                        moves.append((a, bb))
    mv = sorted(set(moves))
    out[q] = dict(m=m, min_span=best, moves=[list(map(list, x)) for x in mv if len(x[0]) == 2])
    print('q', q, 'm', m, 'minimal direct range', best, 'two-particle minimal moves', out[q]['moves'],
          'any N>2 at same span:', any(len(x[0]) > 2 for x in mv))
json.dump(out, open('kinematics.json', 'w'), indent=1)
