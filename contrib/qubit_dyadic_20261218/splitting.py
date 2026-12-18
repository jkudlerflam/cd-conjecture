"""Check the two-step splitting with the project's literal-bond Schur matrices."""
import sys
from pathlib import Path
from math import gcd

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'qubit_resonance_hierarchy_20261116'))
from model import hierarchy


def check(length):
    m = 4
    g = gcd(length, m)
    words, series, _ = hierarchy(length, 1., order=8, stop=4, periodic=True)
    h, j, k = [b.toarray() for b in series[2:5]]
    values, basis = np.linalg.eigh(h)
    assert values.min() > -1e-9
    z = basis[:, values < 1e-9]
    assert z.shape[1] == (length+1 if g == m else g+1)
    assert np.max(np.abs(z.T.conj() @ j @ z)) < 1e-9
    reduced = z.T.conj() @ (k - j @ np.linalg.pinv(h, rcond=1e-10) @ j) @ z
    splitting = np.linalg.eigvalsh(reduced)
    assert splitting.min() > -1e-9
    assert (splitting < 1e-9).sum() == (length+1 if g == m else 2)
    print(length, len(words), z.shape[1], splitting[splitting > 1e-9], flush=True)


if __name__ == "__main__":
    for n in [12, 13, 14]:
        check(n)
