"""Compare the hopping graph and gap potential against full spin Schur elimination."""
from itertools import combinations
from pathlib import Path
import sys

import numpy as np

from weights import weights, potential

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'qubit_resonance_hierarchy_20261116'))
from model import hierarchy


def check(m, k, length, periodic, slope):
    q = np.tan(np.pi*k/m)**2
    a = (m-1).bit_length()
    radius = 1 << a
    assert not periodic or length > 2*radius+2
    t, eta = weights(m, q)
    w = potential(m, q)
    assert all((value > 1e-12) if d % m else (abs(value) < 1e-11)
               for d, value in w.items())
    words, result, _ = hierarchy(length, q, order=2*a+2, stop=2*a,
                                 periodic=periodic, q_slope=slope)
    ids = {int(word): i for i, word in enumerate(words)}
    expected = np.zeros(result[2].shape)
    allowed = []
    for n in range(length//m+2):
        for occupied in combinations(range(length), n):
            gaps = [y-x for x, y in zip(occupied, occupied[1:])]
            if periodic and n >= 2:
                gaps.append(length+occupied[0]-occupied[-1])
            if any(d <= radius and d != m for d in gaps):
                continue
            base = sum(1 << x for x in occupied)
            allowed.append(base)
            expected[ids[base], ids[base]] += sum(w.get(d, 0.) for d in gaps)
            for x in occupied:
                y = (x+m) % length if periodic else x+m
                if y in occupied:
                    group = [ids[base ^ (1 << y)], ids[base ^ (1 << x)], ids[base]]
                    b = np.array([1., -1., eta*slope])
                    expected[np.ix_(group, group)] += t*np.outer(b, b)
    assert sorted(allowed) == list(words)
    diff = np.max(np.abs(expected-result[2].toarray()))
    print(m, k, length, "ring" if periodic else "open", slope, len(words), f"{diff:.3g}", flush=True)
    assert diff < 1e-8


if __name__ == "__main__":
    for case in [(3, 1, 12, True, .5), (3, 1, 13, True, 0.),
                 (4, 1, 12, True, -.25), (4, 1, 13, False, .625),
                 (5, 1, 13, False, -.4), (6, 1, 14, False, .7),
                 (7, 1, 12, False, .2), (8, 1, 11, False, -.125)]:
        check(*case)
