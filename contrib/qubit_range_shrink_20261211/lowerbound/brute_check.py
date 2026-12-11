"""Cross-check of lb_search.py's DFS (heredity pruning) by brute force: test EVERY d-subset of the candidate
lists (all l, all constant suffixes c) at range r with lb_linear.check and verify each certificate.
Usage: python3 brute_check.py r d"""
import itertools, sys, json, collections
from lb_linear import check
from verify_cert import verify

r, d = int(sys.argv[1]), int(sys.argv[2])
cnt = collections.Counter(); passing = []
for l in range(1, r):
    mreg = min(l, r - l)
    if 2 ** mreg < d:
        continue
    for c in itertools.product((0, 1), repeat=l - mreg):
        cand = [tuple(x) + c for x in itertools.product((0, 1), repeat=mreg)]
        for W in itertools.combinations(cand, d):
            W = list(W)
            res = check(W, r, want_cert=True)
            if res is None:
                passing.append([''.join(map(str, w)) for w in W]); cnt['pass'] += 1
            elif res[0] == 'span':
                cnt['span'] += 1
            else:
                assert verify(W, r, res[1], res[3]), W
                cnt[res[2]] += 1
print(json.dumps(dict(r=r, d=d, counts=cnt, passing=passing[:20], npassing=len(passing))))
