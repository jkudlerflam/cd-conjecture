"""Adversary: does lowerbound Theorem A (generic bonds) transfer to SPECIFIC bonds?  Brute force over all d-subsets of
the Lemma-3/4 candidate lists (note: Lemma 4 itself uses genericity, so this list is only indicative) with h = SWAP
(SU(d) Heisenberg bond).  Usage: python3 spec_bond.py r d"""
import sys, itertools, json, numpy as np
from lb_indep import solvable, candidates
r, d = int(sys.argv[1]), int(sys.argv[2])
S = np.zeros((d * d, d * d))
for a in range(d):
    for b in range(d): S[b * d + a, a * d + b] = 1
hits = []; n = 0
for l in range(1, r + 1):
    for m in range(1, l + 1):
        # no Lemma-4 reduction: all codes of length l with at most 2^m words, data anywhere: brute over all d-subsets of {0,1}^l (l<=4)
        pass
    if l > 5: break
    cand = [tuple(int(c) for c in f"{x:0{l}b}") for x in range(2 ** l)]
    for Wset in itertools.combinations(cand, d):
        n += 1
        ok, kind, E = solvable(list(Wset), r, None, return_detail=True, hs=[S.astype(complex)])
        if ok: hits.append([''.join(map(str, w)) for w in Wset])
print(json.dumps(dict(r=r, d=d, bond='SWAP', sets=n, passing=len(hits), ex=hits[:5])))
