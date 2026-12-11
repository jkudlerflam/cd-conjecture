"""Round-3 adversary: independent minimal span of each label swap on the final space 'allowed gaps = {m} u {>=9}'
(m=5,6; HIGHER_ORDER.md).  Moves of n<=4 particles (consecutive, positions within a window) whose residue word
differs from the original by one adjacent transposition of labels differing by +-k, with residue multiset kept.
Span = extent of changed sites (union of old and new occupied sites that differ)."""
import itertools
def ok(c, m):
    return all((b - a) == m or (b - a) >= 9 for a, b in zip(c, c[1:]))
def minspan(m, k, nmax, W):
    best = None
    for n in range(2, nmax + 1):
        for c in itertools.combinations(range(W), n):
            if c[0] != 0 or not ok(c, m): continue
            wd = [x % m for x in c]
            targets = []
            for i in range(n - 1):
                if (wd[i + 1] - wd[i]) % m in (k % m, (-k) % m):
                    w2 = wd[:]; w2[i], w2[i + 1] = w2[i + 1], w2[i]; targets.append(w2)
            if not targets: continue
            for cp in itertools.combinations(range(-W // 2, W), n):
                if not ok(cp, m) or [x % m for x in cp] not in targets: continue
                ch = set(c) ^ set(cp)
                s = max(ch) - min(ch) + 1
                if best is None or s < best[0]: best = (s, c, cp)
    return best
for m in (5, 6):
    for k in range(1, m // 2 + 1):
        print(m, k, [minspan(m, k, n, 22 if n < 4 else 20) for n in (2, 3)])
