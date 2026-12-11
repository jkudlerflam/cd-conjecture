"""Exhaustive search: largest alphabet d for which SOME word set W (any word length l) passes the exact necessary
condition of lb_linear.py at range r.  If the answer is d*, then no exact codeword compiler (class C_inv) of
range r exists for any d > d*.

Reduction (README, Lemma 3): rotate a constant prefix of the words to the end, so position 0 varies; then the
span of the varying positions is sp <= r - l (matching bound, Lemma 4), so every word = (data string of length
mreg = min(l, r-l)) + (constant suffix c of length l - mreg).  Feasibility is inherited by subsets (Lemma 2), so a
DFS that extends only sets passing the test visits every candidate set.
Usage: python3 lb_search.py r dtarget    -> prints, per (l, c), the largest passing set found (stops at dtarget)
"""
import itertools, sys, time, json
from lb_linear import check
from verify_cert import verify


def dfs_best(cand, r, dtarget, stats):
    best = []
    def dfs(W, start):
        nonlocal best
        if len(W) > len(best):
            best = list(W)
        if len(best) >= dtarget:
            return True
        for i in range(start, len(cand)):
            if len(W) + (len(cand) - i) <= len(best):
                return False
            W2 = W + [cand[i]]
            stats['tests'] += 1
            res = None if len(W2) == 1 else check(W2, r, want_cert=True)
            if res is None:
                if dfs(W2, i + 1):
                    return True
            else:
                stats['killed'] += 1
                if res[0] == 'span':
                    stats['span'] += 1
                else:
                    # independent verification of the infeasibility certificate (verify_cert.py)
                    if not verify(W2, r, res[1], res[3]):
                        raise RuntimeError('certificate failed %r' % (W2,))
                    stats[res[2]] += 1
                    stats['maxcert'] = max(stats['maxcert'], len(res[3]))
        return False
    dfs([], 0)
    return best


if __name__ == '__main__':
    r = int(sys.argv[1]); dtarget = int(sys.argv[2])
    out = []
    overall = 0
    for l in range(1, r):
        mreg = min(l, r - l)
        if 2 ** mreg < 2:
            continue
        for c in itertools.product((0, 1), repeat=l - mreg):
            cand = [tuple(x) + c for x in itertools.product((0, 1), repeat=mreg)]
            # symmetry: first word may be taken with first bit 0? (complement changes c) -- not used, keep exhaustive
            stats = {'tests': 0, 'killed': 0, 'span': 0, 'duplicate-lhs': 0, 'combination': 0, 'maxcert': 0}
            t = time.time()
            best = dfs_best(cand, r, dtarget, stats)
            overall = max(overall, len(best))
            rec = dict(r=r, l=l, c=''.join(map(str, c)), best=len(best),
                       W=[''.join(map(str, w)) for w in best], **stats,
                       sec=round(time.time() - t, 1))
            print(json.dumps(rec), flush=True)
            out.append(rec)
    print(json.dumps(dict(r=r, max_d_passing=overall)), flush=True)
