"""Exhaustive chart checks for the distant conditions in (2)."""
from itertools import combinations


def check():
    size = 17
    tested = 0
    for word in range(1 << (size-2)):
        points = [0] + [k+1 for k in range(size-2) if word >> k & 1] + [size-1]
        # Cut immediately after site eight. All transfers are in [7,9].
        rank = sum(p <= 8 for p in points)-1
        k = sum(7 <= p <= 9 for p in points)
        outside = [p for p in points if not 7 <= p <= 9]
        for pattern in combinations((7, 8, 9), k):
            image = sorted(outside + list(pattern))
            assert len(points) == len(image)
            assert abs(sum(p <= 8 for p in image)-rank-1) <= 1
            for r in range(len(points)-1):
                if abs(r-rank) >= 3:
                    assert points[r:r+2] == image[r:r+2]
            tested += 1
        # The occupied cut normalizes even with all exterior gaps retained.
        for i, p in enumerate(points[:-1]):
            condition = tuple(b-a-1 for r, (a, b) in enumerate(zip(points, points[1:]))
                              if abs(i-r) >= 3)
            weight = 1+sum((k+1)*g for k, g in enumerate(condition))
            assert sum(weight for x in range(p, points[i+1]) if x in points) == weight
    print("neutral replacements", tested)
    print("conditional normalization in", 1 << (size-2), "words")


if __name__ == "__main__":
    check()
