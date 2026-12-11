"""Cross-check the SAT search against brute-force enumeration of all alphabets (frames with 2^m choose d small).
Usage: python3 xcheck_brute.py d r [--nospacing] [maxsubsets]"""
import sys, itertools, json
from math import comb
from frame import check
from search import frames, solve_frame
d, r = int(sys.argv[1]), int(sys.argv[2]); spacing = '--nospacing' not in sys.argv
cap = int(sys.argv[-1]) if sys.argv[-1].isdigit() and len(sys.argv) > 3 else 3000
n = agree = skipped = 0; hits = 0
for fr in frames(d, r):
    if spacing and 2 * fr.l > fr.r: continue
    if comb(2 ** fr.m, d) > cap: skipped += 1; continue
    brute = any(check(fr, A, spacing)['ok'] for A in itertools.combinations(range(2 ** fr.m), d))
    sat = bool(solve_frame(fr, d, spacing)[0])
    n += 1; agree += brute == sat; hits += brute
    if brute != sat: print('MISMATCH', fr.l, fr.D, fr.c, fr.s, brute, sat, flush=True)
print(json.dumps(dict(d=d, r=r, spacing=spacing, frames_compared=n, agree=agree, brute_hits=hits, skipped=skipped)))
