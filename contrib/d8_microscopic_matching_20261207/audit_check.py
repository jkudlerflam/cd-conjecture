"""Independent finite-field tree, physical charge, endpoint and cyclic sign checks."""

import argparse
from collections import defaultdict
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import sys

import numpy as np
from flint import fmpz_mat

WALL = Path(__file__).resolve().parent.parent / "d8_wall_band_20261204"
sys.path.insert(0, str(WALL / "chirality"))
from certify_chiral import chiral_bond
from bond import LETTERS


def check_physical_charge():
    pairs = list(product(LETTERS, repeat=2))
    charge = dict(zip(LETTERS, (0, 2, -1, 1, -1, 1, 0, 1)))
    h = chiral_bond(0.5, 64, 0.5, 0.125, 8, 1, 1, termination=1)
    rows = []
    for i, j in zip(*np.triu(h, 1).nonzero()):
        src, dst = pairs[j], pairs[i]
        assert tuple(x in ("P", "Q") for x in src) == tuple(x in ("P", "Q") for x in dst)
        rows.append([dst.count(a) - src.count(a) for a in LETTERS])
    rank = fmpz_mat(rows).rank()
    charges = fmpz_mat([[int(a not in ("P", "Q")), int(a in ("P", "Q")), charge[a]]
                        for a in LETTERS])
    assert rank == 5 and charges.rank() == 3 and (fmpz_mat(rows) * charges).is_zero()

    history = [("P", "0", "1", "0"), ("Q", "A", "1", "0"), ("Q", "B", "0", "0"),
               ("Q", "0", "B", "0"), ("P", "B", "B", "0")]
    for src, dst in zip(history, history[1:]):
        allowed = any(src[:k] == dst[:k] and src[k+2:] == dst[k+2:]
                      and h[pairs.index(dst[k:k+2]), pairs.index(src[k:k+2])] != 0
                      for k in range(len(src) - 1))
        assert allowed
    total = [sum(charge[a] for a in word) for word in history]
    assert total == [2] * len(history)
    return {"undirected_offdiagonal_bond_edges": len(rows),
            "rank_of_additive_charge_constraints": rank,
            "letter_order": list(LETTERS),
            "charges_in_letter_order": list(charge.values()),
            "four_site_virtual_history": [list(word) for word in history],
            "physical_charge": total, "data_ones": [word.count("1") for word in history]}


def check_endpoints():
    """Isolate the physical exchange with all-data endpoints still present."""
    pairs = list(product(LETTERS, repeat=2))
    args = (0.5, 64, 0.5, 0.125, 8, 1)
    # The test weights and tau are dyadic. The resulting imaginary entries are integers.
    exchange = ((chiral_bond(*args, 1) - chiral_bond(*args, 0)).imag / (0.5 * 0.125)**2)
    assert np.array_equal(exchange.astype(int), exchange)
    direct = exchange.astype(int)
    checks = []
    for n in (1, 2, 3, 4):
        data = list(product(("0", "1"), repeat=n+2))
        pinned = [w for w in data if w[0] == w[-1] == "0"]
        defects = [w for w in data if w not in pinned]
        # D records the real coefficient of i in p W Z. Its image has pin cost one.
        d = np.zeros((len(defects), len(pinned)), dtype=int)
        for col, word in enumerate(pinned):
            for k in range(n+1):
                src = pairs.index(word[k:k+2])
                for row in direct[:, src].nonzero()[0]:
                    dst = word[:k] + pairs[row] + word[k+2:]
                    if dst in defects:
                        assert int(dst[0]) + int(dst[-1]) == 1
                        d[defects.index(dst), col] += direct[row, src]
        predicted = [int(w[1]) + int(w[-2]) for w in pinned]
        assert np.array_equal(d.T @ d, np.diag(predicted))
        checks.append({"n": n, "pinned_words": len(pinned),
                       "nonzero_pin_leakage_entries": int(np.count_nonzero(d)),
                       "exchange_only_return_at_tau2_over_lambda": [-x for x in predicted]})
    return checks


def check_cyclic_jordan_wigner():
    """Compare the two-cell word parity with canonical Fock creation/annihilation."""
    n, cells = 2, 3
    size = n * cells
    correct = uncorrected_failures = 0
    for bits in product((0, 1), repeat=size):
        for x, i, j in product(range(cells), range(n), range(n)):
            left_start = n*x
            right_start = n*((x+1) % cells)
            a = left_start+i
            b = right_start+j
            if bits[a] == bits[b]:
                continue
            # Annihilate the occupied orbital first, then create the empty orbital.
            src, dst = (a, b) if bits[a] else (b, a)
            empty_src = list(bits)
            empty_src[src] = 0
            canonical = (-1)**(sum(bits[:src]) + sum(empty_src[:dst]))
            local_word = bits[left_start:left_start+n] + bits[right_start:right_start+n]
            spin_sign = (-1)**sum(local_word[i+1:n+j])
            wrap = x == cells-1
            twist = (-1)**(sum(bits)-1) if wrap else 1
            assert spin_sign == canonical * twist
            correct += 1
            if wrap and canonical != spin_sign:
                uncorrected_failures += 1
    assert uncorrected_failures > 0
    return {"cells": cells, "orbitals_per_cell": n, "legal_moves": correct,
            "periodic_untwisted_sign_disagreements": uncorrected_failures}


PRIME = 1009
M = 4
SIZE = 2*M


def tree_inverse_mod_prime():
    """One gauge-fixed scalar pair tree at a=4, D=64, w=1/2, V=1."""
    h = np.diag([4]*M + [68]*M)
    h[M, M] += 1
    for rail, hop in ((0, pow(2, -1, PRIME)), (M, 1)):
        for j in range(rail, rail+M-1):
            h[j, j+1] = h[j+1, j] = -hop
    h[0, M] = h[M, 0] = -1
    eye = np.eye(SIZE, dtype=np.int64)
    k = (np.kron(h, eye) + np.kron(eye, h)) % PRIME
    dim = k.shape[0]
    unit = np.eye(dim, dtype=np.int64)
    aug = np.hstack((k, unit))
    for j in range(dim):
        pivot = next(r for r in range(j, dim) if aug[r, j])
        aug[[j, pivot]] = aug[[pivot, j]]
        aug[j] = aug[j] * pow(int(aug[j, j]), -1, PRIME) % PRIME
        col = aug[:, j].copy()
        col[j] = 0
        aug = (aug - col[:, None] * aug[j]) % PRIME
    inverse = aug[:, dim:]
    assert np.array_equal(k @ inverse % PRIME, unit)
    return inverse


def tree_solve(vectors, inverse):
    return {key: (inverse @ v.ravel() % PRIME).reshape(SIZE, SIZE)
            for key, v in vectors.items()}


def converters(vectors):
    """D_j acts on ordered bit j with its prefix parity at each A↔B switch."""
    out = defaultdict(lambda: np.zeros((SIZE, SIZE), dtype=np.int64))
    for (ls, rs, lbits, rbits), val in vectors.items():
        for j in range(M-1):
            bit = 1 << j
            if bool(lbits & bit) == ls:
                sign = (-1)**(lbits & (bit-1)).bit_count()
                out[not ls, rs, lbits ^ bit, rbits][j, :] += sign * val[j, :]
            if bool(rbits & bit) == rs:
                sign = (-1)**(rbits & (bit-1)).bit_count()
                out[ls, not rs, lbits, rbits ^ bit][:, j] += sign * val[:, j]
    return {key: val % PRIME for key, val in out.items() if np.any(val % PRIME)}


def tree_diagonal(bits, inverse):
    # Gauged A heads acquire a prefix sign, all left data precede a left source.
    lbits = (bits[0] << 1) + (bits[1] << 2)
    rbits = bits[2] + (bits[3] << 1)
    src = np.zeros((SIZE, SIZE), dtype=np.int64)
    src[-1, 0] = 1
    v = {(True, False, lbits, rbits): -(-1)**lbits.bit_count() * src,
         (False, True, lbits, rbits): src}
    diagonal = []
    for order in (0, 2, 4):
        solved = tree_solve(v, inverse)
        diagonal.append(-sum(int((v[key] * solved[key]).sum()) for key in v) % PRIME)
        if order < 4:
            v = converters(solved)
    return diagonal


def check_quartic():
    inv = tree_inverse_mod_prime()
    words = ("0000", "1000", "0010", "1010")
    data = {word: tree_diagonal(tuple(map(int, word)), inv) for word in words}
    mixed = [(data["1010"][j] - data["1000"][j] - data["0010"][j] + data["0000"][j]) % PRIME
             for j in range(3)]
    assert mixed == [0, 0, 851]
    return {"n": 2, "D": 64, "w": "1/2", "termination": 1, "prime": PRIME,
            "diagonal_g0_g2_g4_mod_prime": data,
            "mixed_diagonal_g0_g2_g4_mod_prime": mixed}


def check_resonances():
    # Momentum units of 2π/101. All six fields in the triple relation are distinct.
    k = (-1, 1, 5, 13, 29, 39)
    sums = [(i+j) % 101 for i, j in combinations_with_replacement(k, 2)]
    assert len(sums) == len(set(sums)) == 21
    assert k[0]+k[1] == 0 and k[0]+k[2]+k[5] == k[1]+k[3]+k[4] == 43
    return {"angles_times_101_over_2pi": list(k), "distinct_pair_sums": len(set(sums)),
            "anomalous_pair_sum": 0, "neutral_equal_triple_sum": 43}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    opt = parser.parse_args()
    results = {"charge": check_physical_charge(), "endpoint": check_endpoints(),
               "periodic_jordan_wigner": check_cyclic_jordan_wigner(),
               "pair_tree": check_quartic(), "nonresonance_logic": check_resonances()}
    report = json.dumps(results, indent=2) + "\n"
    if opt.output:
        opt.output.write_text(report)
    else:
        print(report, end="")
