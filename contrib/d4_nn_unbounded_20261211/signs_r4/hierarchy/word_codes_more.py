"""Extend word_codes.py: r=2 s=6,7 and r=3 s=4 (greedy lower bounds if exhaustive is too slow)."""
import itertools, sys, random
from word_codes import code_ok, max_code
r, s, mode = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
words = [''.join(w) for w in itertools.product('abc'[:r], repeat=s)]
if mode == 'exact':
    C = max_code(words)
else:
    best = []
    rng = random.Random(0)
    for trial in range(int(sys.argv[4])):
        w = words[:]; rng.shuffle(w); C = []
        for x in w:
            if code_ok(C + [x]):
                C.append(x)
        if len(C) > len(best):
            best = C
    C = best
print(f'r={r} s={s} mode={mode}: size {len(C)}: {sorted(C)}', flush=True)
