"""Test the two sign lifts and seam for all short parity moves."""
from itertools import product


def signs(p, initial):
    ans = []
    s = initial
    for v in p:
        s *= v
        ans.append(s)
    assert s == initial
    return ans


def test(J):
    count = changed = 0
    for p in product((1, -1), repeat=J):
        if p.count(-1) % 2:
            continue
        for x, r in product(range(J), (1, 2, 3)):
            for change in product((1, -1), repeat=r):
                if change.count(-1) % 2:
                    continue
                q = list(p)
                seam = 1
                for i, z in enumerate(change):
                    q[(x+i) % J] *= z
                    if x+i >= J:
                        seam *= z
                for initial in (-1, 1):
                    u = signs(p, initial)
                    for i in range(r-1):
                        k = (x+i) % J
                        u[k] = q[k]*u[k-1]
                    assert u == signs(q, initial*seam)
                    count += 1
                    changed += seam == -1
    print(J, count, changed)


if __name__ == '__main__':
    for L in range(7, 11):
        test(L)
