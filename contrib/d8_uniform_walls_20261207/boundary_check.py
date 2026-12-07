"""Check the quadratic-port response against the literal eight-letter bond.

The one-head-per-cell solves use the Kronecker sum at fixed conversion g.
The small ring solves keep the full two-head space, including two heads in
one interval. All tests use ordinary double precision and NumPy only.
"""

import argparse
from itertools import combinations, product
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'd8_wall_band_20261204'))
from bond import DATA, HEADS, LETTERS, full_bond, wall_map


A, D, W, G = 4, 1, 0.5, 1 / 3
PAIRS = list(product(LETTERS, repeat=2))
FLANKS, WALL_MAP = wall_map()
WALL_TERM = -WALL_MAP.T @ WALL_MAP
ATOL = 2.e-13


def literal_matrix(words, edges, g):
    bond = full_bond(W, D, g, lam=0, U=0, a=A, termination=1)
    moves = {}
    for j, pair in enumerate(PAIRS):
        moves[pair] = [(PAIRS[i], bond[i, j]) for i in np.flatnonzero(bond[:, j])]
    indices = {word: i for i, word in enumerate(words)}
    matrix = np.zeros((len(words), len(words)))
    for col, word in enumerate(words):
        for left, right in edges:
            for (x, y), amp in moves[word[left], word[right]]:
                final = list(word)
                final[left], final[right] = x, y
                matrix[indices[tuple(final)], col] += amp
    assert np.array_equal(matrix, matrix.T)
    return matrix


def pair_channels(left, right):
    col = FLANKS.index((left, right))
    return [(pair, WALL_TERM[i, col]) for i, pair in enumerate(FLANKS)
            if pair[0] in HEADS and pair[1] in HEADS and WALL_TERM[i, col]]


def cell(m):
    words = []
    for data, head, j in product(product(DATA, repeat=m-1), HEADS, range(m)):
        words.append(('P',) + data[:j] + (head,) + data[j:] + ('P',))
    edges = [(i, i+1) for i in range(m+1)]
    base = literal_matrix(words, edges, 0)
    flip = literal_matrix(words, edges, 1) - base
    assert np.linalg.eigvalsh(base)[0] >= 2.5 - ATOL
    assert np.max(np.abs(flip).sum(axis=1)) <= 1
    return {word[1:-1]: i for i, word in enumerate(words)}, base, flip


def pair_solve(left, right, sources):
    el, ul = np.linalg.eigh(left)
    er, ur = np.linalg.eigh(right)
    rotated = (ul.T @ sources @ ur) / (el[:, None] + er)
    return ul @ rotated @ ur.T


def contract(first, second):
    return first.reshape(len(first), -1) @ second.reshape(len(second), -1).T


def tree(m):
    h = np.diag([float(A)] * m + [float(A+D)] * m)
    h[m, m] += 1
    h[0, m] = h[m, 0] = -1
    for start, amp in ((0, -W), (m, -1)):
        for i in range(start, start+m-1):
            h[i, i+1] = h[i+1, i] = amp
    return h


def tree_prediction(m, l):
    ml, ll = 2*m, 2*l
    k = np.kron(tree(m), np.eye(ll)) + np.kron(np.eye(ml), tree(l))
    src = np.zeros((ml, ll))
    src[-1, 0] = 1
    x = np.linalg.solve(k, src.ravel()).reshape(src.shape)
    u = np.zeros((m-1, ml, ll))
    v = np.zeros((l-1, ml, ll))
    for j in range(m-1):
        u[j, j, :] = x[j, :]
    for j in range(l-1):
        v[j, :, j] = x[:, j]
    u = u.reshape(m-1, ml*ll).T
    v = v.reshape(l-1, ml*ll).T
    ru, rv = np.linalg.solve(k, u), np.linalg.solve(k, v)
    same_side = -(np.sum(u*ru) + np.sum(v*rv))
    return x[-1, 0], same_side, -2*u.T @ rv


def hopping_on_words(data_words, T):
    index = {data: i for i, data in enumerate(data_words)}
    nl, nr = T.shape
    h = np.zeros((len(data_words), len(data_words)))
    for col, data in enumerate(data_words):
        for i, k in product(range(nl), range(nr)):
            j = nl + k
            if data[i] != data[j]:
                swapped = list(data)
                swapped[i], swapped[j] = data[j], data[i]
                h[index[tuple(swapped)], col] += (-1)**data[i+1:j].count('1') * T[i, k]
    return h


def rounded(x):
    return float(f'{x:.10g}')


def junction(m, l):
    li, hl, vl = cell(m)
    ri, hr, vr = cell(l)
    words = list(product(DATA, repeat=m+l-2))  # All unconsumed endpoints are free.
    src = np.zeros((len(words), len(li), len(ri)))
    for idx, data in enumerate(words):
        for (x, y), sign in pair_channels('0', '0'):
            src[idx, li[data[:m-1] + (x,)], ri[(y,) + data[m-1:]]] = sign
    identity = np.eye(len(words))
    assert np.array_equal(contract(src, src), 2*identity)
    x = pair_solve(hl, hr, src)
    k0 = -contract(src, x)
    vx = vl @ x + x @ vr.T
    k1 = contract(x, vx)
    k2 = -contract(vx, pair_solve(hl, hr, vx))
    f, scalar2, tblock = tree_prediction(m, l)
    hopping = hopping_on_words(words, tblock)
    assert np.max(np.abs(k0 + 2*f*identity)) < ATOL
    assert np.max(np.abs(k1)) < ATOL
    assert np.max(np.abs(k2 - scalar2*identity - hopping)) < ATOL
    if np.any(hopping):
        mask = hopping != 0
        assert np.max(np.abs(k2[mask] / hopping[mask] - 1)) < 1.e-7
    kg = -contract(src, pair_solve(hl+G*vl, hr+G*vr, src))
    km = -contract(src, pair_solve(hl-G*vl, hr-G*vr, src))
    assert np.max(np.abs(kg - km)) < ATOL
    eig2 = np.linalg.eigvalsh(k2)
    eigj = np.linalg.eigvalsh(kg-k0)
    rho = 2*G / 5
    assert eig2[-1] <= ATOL and -eig2[0] <= 8/125 + ATOL
    assert eigj[-1] <= ATOL and -eigj[0] <= 2/5*rho**2/(1-rho**2) + ATOL
    assert np.linalg.norm(kg-k0-G**2*k2, ord=2) <= 2/5*rho**4/(1-rho**2) + ATOL
    pinned = [j for j, bits in enumerate(words)
              if (m == 1 or bits[0] == '0') and (l == 1 or bits[-1] == '0')]
    return {'lengths': [m, l], 'active_words': len(words), 'pinned_words': len(pinned),
            'two_head_dimension': len(li)*len(ri), 'F': rounded(f),
            'g2_same_side_scalar': rounded(scalar2), 'g2_norm': rounded(-eig2[0]),
            'g2_max_pinned_hop': rounded(np.max(np.abs(hopping[np.ix_(pinned, pinned)]))),
            'finite_g_change_norm': rounded(np.linalg.norm(kg-k0, ord=2))}


def ring(lengths):
    skeleton = tuple(x for m in lengths for x in ('P',) + ('0',)*m)
    walls = [i for i, x in enumerate(skeleton) if x == 'P']
    bulk = [i for i, x in enumerate(skeleton) if x == '0']
    L = len(skeleton)

    def letters(replacements):
        word = list(skeleton)
        for i, letter in replacements:
            word[i] = letter
        return tuple(word)

    vacuum = [letters(zip(bulk, word)) for word in product(DATA, repeat=len(bulk))]
    two_heads = []
    for pair in combinations(bulk, 2):
        state = [HEADS if k in pair else DATA for k in bulk]
        two_heads.extend(letters(zip(bulk, word)) for word in product(*state))
    idx = {word: i for i, word in enumerate(two_heads)}
    k = literal_matrix(two_heads, [(i, (i+1) % L) for i in range(L)], 0)
    assert np.linalg.eigvalsh(k)[0] >= 5 - ATOL
    sources = np.zeros((len(walls), len(two_heads), len(vacuum)))
    for w, site in enumerate(walls):
        left, right = (site-1) % L, (site+1) % L
        if left in walls or right in walls:
            continue
        for col, word in enumerate(vacuum):
            for (x, y), amp in pair_channels(word[left], word[right]):
                emitted = list(word)
                emitted[left], emitted[right] = x, y
                sources[w, idx[tuple(emitted)], col] = amp
    solved = np.linalg.solve(k, sources)
    cross = max((np.max(np.abs(sources[i].T @ solved[j]))
                for i, j in combinations(range(len(walls)), 2)), default=0.)
    if len(walls) >= 3:
        assert cross < ATOL
        for i, site in enumerate(walls):
            m, l = lengths[i-1], lengths[i]
            f = tree_prediction(m, l)[0] if m and l else 0
            predicted = [2*f*(word[(site-1) % L] == word[(site+1) % L] == '0')
                         for word in vacuum]
            assert np.max(np.abs(sources[i].T @ solved[i] - np.diag(predicted))) < ATOL
    if len(walls) == 2:
        assert cross > 1.e-8
    joint = np.linalg.norm(sources.sum(axis=0).T @ solved.sum(axis=0), ord=2)
    assert joint <= 2*len(walls)**2/5 + ATOL
    return {'lengths': lengths, 'two_head_dimension': len(two_heads),
            'max_cross_wall_entry': rounded(cross), 'joint_g0_response_norm': rounded(joint)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    assert dict(pair_channels('0', '0')) == {('XA', 'B'): -1, ('XB', 'A'): 1}
    assert all(not pair_channels(x, y) for x, y in product(DATA, repeat=2) if '1' in (x, y))
    report = {'method': 'literal physical-word matrices, double precision',
              'a': A, 'D': D, 'w': W, 'test_g': '1/3',
              'junctions': [junction(m, l) for m, l in ((1, 1), (1, 3), (2, 1), (2, 3),
                                                        (3, 4), (4, 3))],
              'rings': [ring(lengths) for lengths in ([3], [1, 2], [1, 1, 1], [0, 1, 2])]}
    encoded = json.dumps(report, indent=2) + '\n'
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end='')


if __name__ == '__main__':
    main()
