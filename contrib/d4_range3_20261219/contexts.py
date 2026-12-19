"""All length-15 neutral contexts around a first contact or source move."""
from collections import Counter
from functools import lru_cache

from model import TABLE, S

N = "0AABB1"


@lru_cache(None)
def prefixes(n, marker=N):
    if n == 0:
        return [""]
    return [s[:n]+w for s in ("0", "1", marker)
            for w in prefixes(max(0, n-len(s)), marker)]


def three_counts(x):
    return [TABLE[x[k:k+3]][0] for k in range(13)]


def verify(x, left):
    # First move has support [6,8]. Second starts in [2,10].
    # Every preimage and output here is an actual factor on a sufficiently long ring.
    for name, y, _ in TABLE[x[6:9]][1]:
        if name not in ("source", "contact"):
            continue
        z = x[:6]+y+x[9:]
        high = sum(row[0] for row in three_counts(z))
        if name == "contact":
            want = 2 if left else 1
        else:
            u = S.index(y[0 if left else 2])
            want = 2+2*u
        assert high == want, (x, z, high, want)
        got = Counter()
        for k in range(2, 11):
            for op, y2, _ in TABLE[z[k:k+3]][1]:
                if op not in ("source", "contact"):
                    continue
                w = z[:k]+y2+z[k+3:]
                if not any(row[1] for row in three_counts(w)):
                    got[k, op, w] += 1
        expected = Counter({(6, name, x): 1})
        if name == "source":
            j = 9 if left else 3
            for i, s in enumerate(S):
                other = "A"+str(i)+s if left else s+str(i)+"B"
                expected[j, name, z[:j]+other+z[j+3:]] += 1
        assert got == expected, (x, z, got, expected)


if __name__ == "__main__":
    seen = set()
    for left in [False, True]:
        pre, post = (6, 3) if left else (3, 6)
        before = set(s[::-1] for s in prefixes(pre, N[::-1]))
        # Every possible suffix of length pre is a suffix of a neutral concatenation.
        for a in before:
            for b in prefixes(post):
                word = a+N+b
                verify(word, left)
                seen.add((word, left))
    print("neutral length-15 contexts checked", len(seen))
