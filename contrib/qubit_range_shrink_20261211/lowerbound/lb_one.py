"""Run lb_search's DFS for a single (r, l, c). Usage: python3 lb_one.py r l c dtarget"""
import sys, itertools, json, time
from lb_search import dfs_best
r, l = int(sys.argv[1]), int(sys.argv[2]); c = tuple(int(x) for x in sys.argv[3]) if sys.argv[3] != '-' else ()
dt = int(sys.argv[4]); mreg = min(l, r - l)
cand = [tuple(x) + c for x in itertools.product((0, 1), repeat=mreg)]
stats = {'tests': 0, 'killed': 0, 'span': 0, 'duplicate-lhs': 0, 'combination': 0, 'maxcert': 0}
t = time.time(); best = dfs_best(cand, r, dt, stats)
print(json.dumps(dict(r=r, l=l, c=sys.argv[3], best=len(best), W=[''.join(map(str, w)) for w in best], **stats,
                      sec=round(time.time() - t, 1))), flush=True)
