"""Finite algebra check for the polarization gauge on integer height profiles."""
from collections import Counter
from itertools import combinations


def height(mask, b):
    h = [0]
    for m in mask:
        h.append(h[-1]+b*m-3)
    assert h[-1] == 0
    return h[1:]


def check(b, cells):
    length = b*cells
    target = 3*cells
    templates = [height([int((i-p) % b < 3) for i in range(length)], b)
                 for p in range(b)]
    # Use an integer radius satisfying 2*radius+1 < cells.
    radius = (cells-2)//2
    good = {}
    for positions in combinations(range(length), target):
        mask = [0]*length
        for j in positions:
            mask[j] = 1
        h = height(mask, b)
        for t in templates:
            diff = [a-z for a, z in zip(h, t)]
            offset, count = Counter(diff).most_common(1)[0]
            if length-count <= radius:
                assert tuple(mask) not in good
                good[tuple(mask)] = length*offset-sum(diff)
    walks = seam = 0
    for mask, bd in good.items():
        assert good[mask[-1:]+mask[:-1]] == bd
        for j in range(length):
            k = (j+1) % length
            if not mask[j] or mask[k]:
                continue
            changed = list(mask)
            changed[j], changed[k] = 0, 1
            if tuple(changed) in good:
                # Values stored above are b*L*D.
                assert good[tuple(changed)]-bd == b
                walks += 1
                seam += int(k == 0)
    assert walks == length*seam and seam > 0
    print(f"b={b} L={length} good={len(good)} right={walks} seam={seam}")


if __name__ == "__main__":
    check(5, 4)
