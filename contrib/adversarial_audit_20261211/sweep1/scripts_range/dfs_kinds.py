"""Re-run lb_search's DFS at range r and classify every kill: 'span', 'duplicate-lhs', or 'combination'.
For duplicate-lhs, test robustness: evaluate the two RHS at a random REAL SYMMETRIC bond and compare MODULI
(robust to real-symmetric tying and to any diagonal-phase gauge of the encoding)."""
import sys, itertools, json
import numpy as np
sys.path.insert(0, '/home/user/cd-conjecture/contrib/qubit_range_shrink_20261211/lowerbound')
from lb_linear import check, equations, solve, shapes
r = int(sys.argv[1]); dtarget = int(sys.argv[2])
rng = np.random.default_rng(5)
def val(rhs, d, h):
    tot = 0
    for sym, c in rhs:
        if sym[0] == 'L': _, x, a, a2 = sym; tot += c * h[x*d+a2, x*d+a]
        elif sym[0] == 'R': _, a, z, a2 = sym; tot += c * h[a2*d+z, a*d+z]
        else: _, a, b, a2, b2 = sym; tot += c * h[a2*d+b2, a*d+b]
    return tot
stats = {}
nonrobust = []
def classify(W):
    res = check(W, r)
    if res is None: return None
    if res[0] == 'span': return 'span'
    E, kind = res[1], res[2]
    if kind == 'combination': return 'combination'
    # find the duplicate pair
    d = len(W); M = rng.normal(size=(d*d, d*d)); h = M + M.T
    seen = {}
    for v, rhs, desc in equations(W, r, E):
        if v in seen and seen[v] != rhs:
            a, b = abs(val(seen[v], d, h)), abs(val(rhs, d, h))
            return 'dup-robust' if abs(a - b) > 1e-9 else 'dup-NONROBUST'
        seen.setdefault(v, rhs)
    return 'dup-?'
best_all = 0
for l in range(1, r):
    mreg = min(l, r - l)
    for c in itertools.product((0, 1), repeat=l - mreg):
        cand = [tuple(x) + c for x in itertools.product((0, 1), repeat=mreg)]
        best = [0]
        def dfs(W, start):
            if len(W) > best[0]: best[0] = len(W)
            if best[0] >= dtarget: return True
            for i in range(start, len(cand)):
                if len(W) + (len(cand) - i) <= best[0]: return False
                W2 = W + [cand[i]]
                k = None if len(W2) == 1 else classify(W2)
                if k is None:
                    if dfs(W2, i + 1): return True
                else:
                    stats[k] = stats.get(k, 0) + 1
                    if k in ('combination', 'dup-NONROBUST', 'dup-?') and len(nonrobust) < 10: nonrobust.append((k, [''.join(map(str, w)) for w in W2]))
            return False
        dfs([], 0); best_all = max(best_all, best[0])
print(json.dumps(dict(r=r, max_d=best_all, kills=stats)))
for x in nonrobust: print(x)
