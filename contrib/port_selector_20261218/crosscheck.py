"""Cross-check certificate matrices and combinatorics against independent implementations."""
import sys
from itertools import product
from pathlib import Path

import numpy as np

from certificate import BOUNDS, CASES, S, build

CONTRIB = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(CONTRIB / p) for p in ['routeA_demonstrator', 'routeA_demonstrator_n2']]
import cell
import cell2


def reference(d, case, half):
    # Extract the actual blocks of the published 2-site bond, without the
    # chemical potential. Keep spectator registers fixed at zero.
    lam = (0.15 if d == 10 else 0.20)/(1+half)
    if d == 10:
        h = cell.bond(lam=lam, mu=0, K=2, Jp=2., Jz=-1., kap=0.6)
        p, b = 2, 2
        P = lambda x, y: x
        B = lambda y, c, right: 2 + 2*c + (y if right else 4*y)
    else:
        h = cell2.bond(lam=lam, mu=0, K=3, DCd=(0, -0.2))
        p, b = 3, 4
        P = lambda x, y: 3*x+y
        B = lambda y, c, right: 9+c

    def sub(pairs):
        ind = [d*x+y for x, y in pairs]
        return h[np.ix_(ind, ind)]

    def check(right):
        pairs = []
        for x, y, c in product(range(p), range(p), range(b)):
            pair = P(x, y), B(y, c, right)
            pairs.append(pair[::-1] if right else pair)
        return sub(pairs)

    if case == 'R1':
        # P and its two B neighbours.
        if d == 10:
            return (np.kron(check(False), np.eye(4)) +
                    np.kron(check(True), np.eye(4)).reshape([2]*10)
                    .transpose(0, 3, 4, 1, 2, 5, 8, 9, 6, 7).reshape(32, 32))
        return (np.kron(check(False), np.eye(4)) +
                np.kron(check(True), np.eye(4)).reshape([9, 4, 4]*2)
                .transpose(0, 2, 1, 3, 5, 4).reshape(144, 144))
    # In d=13 the partner y belongs to the P site. At d=10 it belongs
    # to B. In either case it is the middle spectator of the PP block.
    v = sub([(P(x, 0), P(y, 0)) for x, y in product(range(p), repeat=2)])
    return (np.kron(check(case == 'R'), np.eye(p)) +
            np.kron(v, np.eye(p*b)).reshape([p, p, p*b]*2)
            .transpose(0, 2, 1, 3, 5, 4).reshape((p*p*p*b,)*2))


def verify_words():
    # All rooted binary rings at multiples of three through L=15.
    for L in range(3, 16, 3):
        M = L//3
        counts = [0]*(L+1)
        for word in product(range(2), repeat=L):
            vertices = [i for i, bit in enumerate(word) if bit]
            n = len(vertices)
            if n == 0:
                counts[L] += 1
                continue
            gaps = [(vertices[(i+1) % n]-v-1) % L for i, v in enumerate(vertices)]
            D = sum(k+1 for k in gaps if k != 2)
            counts[D] += 1
            if not D:
                continue
            r = max(0, n-M)
            # Delete r successive vertices after a bad edge.
            start = next(i for i, k in enumerate(gaps) if k != 2)
            deleted = {(start+j+1) % n for j in range(r)}
            lost = [i for i, k in enumerate(gaps) if k == 2 and
                    (i in deleted or (i+1) % n in deleted)]
            assert len(lost) <= r and n-r <= M
            for d, (eps, left, right, hl, hr) in BOUNDS.items():
                # Milliunits multiplied by three.
                mu, K, v = (550, 2000, 150) if d == 10 else (1200, 3000, 400)
                def bound(k):
                    if k == 0:
                        return K
                    if k == 1:
                        return eps
                    return left+right-v*(k-3)+(100*((k-3)//2) if d == 13 else 0)
                delta = mu*(L-3*n) + 3*(hl+hr)*len(lost)
                delta += 3*sum(bound(k) for k in gaps if k != 2)
                assert 2*delta >= (15 if d == 10 else 30)*D
        from math import comb
        assert counts[0] == 3
        assert all(num <= comb(L, D)*2**D for D, num in enumerate(counts) if D)
        print(f'L={L}: {sum(counts)} words, 3 origins')


if __name__ == '__main__':
    for d, bounds in BOUNDS.items():
        for (case, half), m in zip(CASES, bounds):
            physical = reference(d, case, half)
            n = len(physical)
            A = np.array(build(d, case, half), float).mean(axis=2)/S
            err = np.max(abs(A[:n, :n] + 1j*A[n:, :n] - physical))
            lowest = np.linalg.eigvalsh(physical)[0]
            print(d, case, half, f'{lowest:.12f}   max entry error {err:.3g}')
            assert err < 2e-15 and lowest > m/1000
    verify_words()
