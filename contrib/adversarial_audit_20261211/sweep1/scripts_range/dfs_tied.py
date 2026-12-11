"""lb_search DFS with the real-symmetric (tied-symbol) version of the test: max d passing at range r."""
import sys, itertools, json
sys.path.insert(0, '/tmp/audit/range')
from tied import check_tied
r = int(sys.argv[1]); best_all = 0; Wbest = None
for l in range(1, r):
    mreg = min(l, r - l)
    for c in itertools.product((0, 1), repeat=l - mreg):
        cand = [tuple(x) + c for x in itertools.product((0, 1), repeat=mreg)]
        best = [0, None]
        def dfs(W, start):
            if len(W) > best[0]: best[0] = len(W); best[1] = W
            for i in range(start, len(cand)):
                if len(W) + (len(cand) - i) <= best[0]: return
                W2 = W + [cand[i]]
                if len(W2) == 1 or check_tied(W2, r) is None: dfs(W2, i + 1)
        dfs([], 0)
        if best[0] > best_all: best_all = best[0]; Wbest = best[1]
print(json.dumps(dict(r=r, tied_max_d=best_all, W=[''.join(map(str, w)) for w in Wbest])))
