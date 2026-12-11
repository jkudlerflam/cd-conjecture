"""Search the largest word set satisfying SYNC (sufficient condition for class C_inv) for given (l, r).
DFS over word sets with monotone pruning (SYNC is inherited by subsets). Window offset o >= 0 (window starts o bits
before word start) and data region [0, r-o-l) of each word; bits outside are a fixed constant pattern.
Usage: python3 search_sync.py r [dmax]
"""
import itertools, sys, json
from common import concat


def phase_windows(W, r, l):
    nw = (r + l - 1) // l + 1
    d = len(W)
    ph = [set() for _ in range(l)]
    for seq in itertools.product(range(d), repeat=nw):
        s = concat(seq, W)
        for phi in range(l):
            ph[phi].add(s[phi:phi + r])
    return ph


def ok(W, r, l, o):
    ph = phase_windows(W, r, l)
    phi = (-o) % l
    for q in range(l):
        if q != phi and ph[q] & ph[phi]:
            return False
    return True


def best(l, r, o, dmax):
    m = r - o - l  # data region length
    if m < 1:
        return []
    m = min(m, l)
    bestW = []
    for c in itertools.product((0, 1), repeat=l - m):
        cand = [tuple(x) + c for x in itertools.product((0, 1), repeat=m)]
        # DFS
        def dfs(W, start):
            nonlocal bestW
            if len(W) > len(bestW):
                bestW = list(W)
            if len(bestW) >= dmax:
                return True
            for i in range(start, len(cand)):
                if len(W) + (len(cand) - i) <= len(bestW):
                    return False
                W2 = W + [cand[i]]
                if ok(W2, r, l, o):
                    if dfs(W2, i + 1):
                        return True
            return False
        if dfs([], 0):
            break
    return bestW


if __name__ == '__main__':
    r = int(sys.argv[1]); dmax = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    res = {}
    for l in range(1, r):
        for o in range(0, r - l):
            W = best(l, r, o, dmax)
            print(r, l, o, len(W), [''.join(map(str, w)) for w in W], flush=True)
