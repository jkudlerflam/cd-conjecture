"""Reconstruct the order-lambda^2 g^2 off-diagonal hops on an open wall segment.

The conversion-free motion preserves the order and values of all data, and
the order of the two charged heads. A diagonal sign removes every A-hop
sign. This permits a single sparse factorization for all payloads and for an
unrestricted wall displacement. See README.md for the derivation.
"""

import argparse
from itertools import pairwise
import json
from math import cos, pi, sin, sqrt

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu


RULES = {
    "WR": ("LW",), "LW": ("WR",),
    "WC": ("CW",), "CW": ("WC",),
    "CR": ("LC", "RC"), "LC": ("CR",), "RC": ("CR",),
}


def port_terms(n):
    words = ["L" * p + "W" + "R" * (n - p) for p in range(n + 1)]
    for a, left in enumerate(words):
        for b, right in enumerate(words):
            neutral = "RW" + left + "W" + right + "W"
            for k, pair in enumerate(pairwise(neutral)):
                if pair == ("W", "W"):
                    yield neutral[:k] + "CC" + neutral[k + 2:], a, b


def sources(n):
    """Neutral product clock after either orientation of the port (unsigned)."""
    wave = [sqrt(2 / (n + 2)) * sin(pi * (p + 1) / (n + 2)) for p in range(n + 1)]
    initial = {}
    for word, a, b in port_terms(n):
        assert word not in initial
        initial[word] = wave[a] * wave[b]
    return initial


def graph(n, cutoff):
    initial = sources(n)
    homes = (1, n + 3, 2 * n + 5)
    words = list(initial)
    index = {s: i for i, s in enumerate(words)}
    rows, cols = [], []
    for i, state in enumerate(words):
        for k in range(len(state) - 1):
            for repl in RULES.get(state[k:k + 2], ()):
                nxt = state[:k] + repl + state[k + 2:]
                if "LR" in nxt or "RL" in nxt:
                    continue
                if cutoff is not None:
                    head_pos = [q for q, x in enumerate(nxt) if x in "CW"]
                    if any(abs(q - h) > cutoff for q, h in zip(head_pos[::2], homes)):
                        continue
                if nxt not in index:
                    index[nxt] = len(words)
                    words.append(nxt)
                rows.append(i)
                cols.append(index[nxt])
    hops = coo_matrix((-np.ones(len(rows)), (rows, cols)), shape=(len(words),) * 2).tocsc()
    assert not (hops - hops.T).nnz
    return initial, words, index, hops


def geometry(n, cutoff):
    initial, words, index, hops = graph(n, cutoff)
    nbits = 1 + 2 * n
    source = np.zeros((len(words), nbits))
    cuts = np.zeros((len(words), 2), dtype=int)
    active = np.zeros_like(cuts, dtype=bool)
    wall = np.zeros_like(active)
    diagonal = np.empty(len(words), dtype=int)
    penalty = np.empty(len(words), dtype=int)
    for idx, word in enumerate(words):
        diagonal[idx] = 8 + 6 * word.count("LC")
        penalty[idx] = sum(x == "C" and y in "CW" for x, y in pairwise(word))
        positions = [k for k, x in enumerate(word) if x == "C"]
        for s, k in enumerate(positions):
            cuts[idx, s] = sum(x in "RL" for x in word[:k])
            active[idx, s] = k > 0 and word[k - 1] == "R"
            wall[idx, s] = (k - cuts[idx, s]) % 2 == 0
    for s, weight in initial.items():
        idx = index[s]
        assert cuts[idx, 0] == cuts[idx, 1]
        source[idx] = np.where(np.arange(nbits) < cuts[idx, 0], -weight, weight)
    return hops, diagonal, penalty, source, cuts, active, wall


def vertex(input_bit, flip, cuts, active):
    """Signs from the initial port and the changes of the diagonal sign gauge."""
    create = input_bit != flip
    coeff = np.zeros(len(cuts), dtype=int)
    for carrier in (0, 1):
        initial_a = 1 - carrier if create else carrier
        parity = (input_bit < cuts[:, initial_a]).astype(int)
        if create:
            parity += (input_bit < cuts).sum(axis=1) + (flip < cuts).sum(axis=1)
        signed = (2 * initial_a - 1) * np.where(parity % 2, -1, 1)
        can_flip = active[:, carrier] & (cuts[:, carrier] == flip + 1)
        coeff += signed * can_flip
    return coeff


def hoppings(n, geom, db):
    hops, diagonal, penalty, source, cuts, allowed, walls = geom
    matrix = (hops + diags(diagonal + 4 * cos(pi / (n + 2)) + db * penalty)).tocsc()
    separation = float(np.min(np.asarray(matrix.sum(axis=1))))
    assert separation > 0
    lu = splu(matrix)
    x = lu.solve(source)
    source_error = np.max(abs(matrix @ x - source))
    pairs = {"edge": (0, 1), "internal_last_to_first": (n, n + 1),
             "aligned_first_to_first": (1, n + 1)}
    outputs = {}
    for control, active in (("physical", allowed), ("wall_conversion_disabled", allowed & ~walls)):
        result = {}
        for desc, (a, b) in pairs.items():
            amplitudes = []
            for flip_a, flip_b in ((a, b), (b, a)):
                ya = x[:, a] * vertex(a, flip_a, cuts, active)
                yb = x[:, b] * vertex(b, flip_b, cuts, active)
                amplitudes.append(float(-ya @ lu.solve(yb)))
            result[desc] = sum(amplitudes)
        result["internal_over_aligned"] = abs(result["internal_last_to_first"] /
                                              result["aligned_first_to_first"])
        outputs[control] = result
    return dict(db=db, geometries=len(cuts), energy_lower_bound=separation,
                source_max_residual=source_error, **outputs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("--cutoff", type=int, default=None)
    parser.add_argument("--db", nargs="+", type=float, default=[50., 800.])
    args = parser.parse_args()
    geom = geometry(args.n, args.cutoff)
    for db in args.db:
        row = hoppings(args.n, geom, db)
        print(json.dumps(dict(n=args.n, cutoff=args.cutoff, **row)), flush=True)


if __name__ == "__main__":
    main()
