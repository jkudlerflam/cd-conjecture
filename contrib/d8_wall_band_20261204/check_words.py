"""Compare literal eight-letter words to the analytic hopping on the full code."""
from itertools import product

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from bond import CHARGE, DATA, HEADS, LETTERS, WALL, full_bond, rules, wall_map


def cell_matrices(n, a, w, D):
    raw_length = n + 1
    words = []
    for data, head, j in product(product(DATA, repeat=raw_length), HEADS,
                                 range(raw_length + 1)):
        words.append(data[:j] + (head,) + data[j:])
    index = {word: i for i, word in enumerate(words)}
    base = sp.lil_matrix((len(words),) * 2)
    interaction = sp.lil_matrix(base.shape)
    transitions = {}
    for src, dst, val, name in rules(w):
        if name == "wall":
            continue
        for x, y in ((src, dst), (dst, src)):
            transitions.setdefault(x, []).append((y, val, name))
    for j, word in enumerate(words):
        base[j, j] = a + D * any(s.startswith("X") for s in word)
        padded = ("P",) + word + ("P",)
        for k in range(len(padded) - 1):
            for y, val, name in transitions.get(padded[k:k+2], ()):
                final = (padded[:k] + y + padded[k+2:])[1:-1]
                target = base if name == "base" else interaction
                target[index[final], j] += val
    return index, base.tocsc(), interaction.tocsc()


def scalar_transfer(n, a, w, D):
    """Source, projectors and resolvent on two identical scalar trees."""
    m = n + 2
    h = np.diag([a] * m + [a + D] * m)
    for start, hop in ((0, w), (m, 1)):
        for j in range(start, start + m - 1):
            h[j, j+1] = h[j+1, j] = -hop
    h[0, m] = h[m, 0] = -1
    eye = sp.eye(2*m, format="csc")
    R = splu((sp.kron(h, eye) + sp.kron(eye, h)).tocsc())
    source = np.zeros((2*m, 2*m))
    source[-1, 0] = 1
    x = R.solve(source.ravel()).reshape(source.shape)
    u = np.zeros((x.size, n))
    v = np.zeros_like(u)
    for i in range(n):
        u[:, i].reshape(x.shape)[i+1, :] = x[i+1, :]
        v[:, i].reshape(x.shape)[:, i] = x[:, i]
    return -2 * u.T @ R.solve(v)


def fock_hopping(bits, T):
    index = {b: i for i, b in enumerate(bits)}
    n = T.shape[0]
    out = np.zeros((len(bits),) * 2)
    for col, state in enumerate(bits):
        for i, j in product(range(n), repeat=2):
            right = n + j
            if state[i] == state[right]:
                continue
            final = list(state)
            final[i], final[right] = final[right], final[i]
            sign = (-1) ** sum(state[i+1:right])
            out[index[tuple(final)], col] += sign * T[i, j]
    return out


def check(n):
    a, w, D = 4., 0.5, 1.
    pairs, C = wall_map()
    port = (-C.T @ C)[:, pairs.index(("0", "0"))]
    active = {p: c for p, c in zip(pairs, port) if c}
    assert active == {("0", "0"): -2, ("XA", "B"): -1, ("XB", "A"): 1}
    index, base, conversion = cell_matrices(n, a, w, D)
    unit = sp.eye(len(index), format="csc")
    solve = splu((sp.kron(unit, base) + sp.kron(base, unit)).tocsc()).solve
    flip = (sp.kron(unit, conversion) + sp.kron(conversion, unit)).tocsc()
    bits = list(product((0, 1), repeat=2*n))
    S = np.zeros((len(index)**2, len(bits)))
    for j, b in enumerate(bits):
        for (left, right), value in active.items():
            if left not in HEADS:
                continue
            lword = ("0",) + tuple(map(str, b[:n])) + (left,)
            rword = (right,) + tuple(map(str, b[n:])) + ("0",)
            S[len(index) * index[lword] + index[rword], j] = value
    x = solve(S)
    h0 = -S.T @ x
    cx = flip @ x
    h1 = x.T @ cx
    h2 = -cx.T @ solve(cx)
    T = scalar_transfer(n, a, w, D)
    predicted = fock_hopping(bits, T)
    scale = np.max(np.abs(T))
    err = np.max(np.abs(h2 - np.eye(len(bits)) * h2[0, 0] - predicted))
    assert np.max(np.abs(h0 - np.eye(len(bits)) * h0[0, 0])) < 2e-14
    assert np.max(np.abs(h1)) < 2e-14
    print(f"n={n}   Fock dimension={len(bits)}   largest |T|={scale:.6g}"
          f"   max residual / largest |T|={err/scale:.3g}")
    # The scalar energy is much larger than the transfer. Check the
    # cancellation separately from the off-diagonal fermion signs.
    hops = predicted != 0
    transfer_error = np.max(np.abs(h2[hops] - predicted[hops]))
    assert err < 5e-15 * np.max(np.abs(h2)) and transfer_error < 1e-11 * scale, (
        err, np.max(np.abs(h2)), transfer_error, scale)


if __name__ == "__main__":
    h = full_bond(w=0.5, D=1, g=0.2, lam=0.1, U=10)
    pairs = list(product(LETTERS, repeat=2))
    assert h.shape == (64, 64) and np.array_equal(h, h.T)
    for i, j in zip(*np.nonzero(h)):
        x, y = pairs[i], pairs[j]
        assert sum(CHARGE[t] for t in x) == sum(CHARGE[t] for t in y)
        assert tuple(t in WALL for t in x) == tuple(t in WALL for t in y)
    for n in (1, 2):
        check(n)
