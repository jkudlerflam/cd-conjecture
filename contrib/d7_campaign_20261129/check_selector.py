"""Exhaustive finite-ring corroboration of the nonzero-port sector comparison.

Use the archived physical bond. Find irreducible components by its actual
nonzero transitions before classifying them by their frozen cell pattern.
Run with Python, NumPy and SciPy on one BLAS thread.
"""

import argparse
import json
import math
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
import scipy.linalg
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

CONTRIB = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CONTRIB / "unbounded_smaller_d_20261128" / "candidate_checks"))
from bond7_background import LET, full_bond


def diagnostic_parameters(b):
    def a(length):
        return 4 * math.sin(math.pi / (2 * (length + 1))) ** 2

    def d(length):
        return (length + 1) * a(length) - length * a(length + 1)

    sigma = (a(b - 1) - 2 * a(b) + a(b + 1)) / 2
    gamma = sigma / (b + 1)
    nu = 2 - (d(b - 1) + d(b)) / 2
    left, right = gamma / 11, -gamma / 13
    swap_left, swap_right = gamma * (1 + 2j) / 24, gamma * (-2 + 1j) / 28
    epsilon = max(abs(left), abs(right)) + max(abs(swap_left), abs(swap_right))
    lam = sigma / (16 * math.sqrt(2))
    parameters = dict(nu=nu, Delta=0.5, g=0.125, lam=lam, K=0.0,
                      mu=right, eta=left - right, kappaL=swap_left, kappaR=swap_right)
    margin = sigma * (1 - epsilon / gamma) - 2 * math.sqrt(2) * abs(lam)
    assert 0 < epsilon < gamma and margin > 0
    return parameters, margin, (nu - 2 + a(b)) / b, epsilon


def literal_ring(length, parameters):
    d = len(LET)
    powers = d ** np.arange(length - 1, -1, -1)
    words = np.arange(d**length)
    digits = (words[:, None] // powers) % d
    bond = full_bond(parameters)
    diagonal = np.zeros(len(words), dtype=complex)
    rows, columns, values = [], [], []
    offdiag = np.nonzero(bond - np.diag(np.diag(bond)))
    for i in range(length):
        j = (i + 1) % length
        local = d * digits[:, i] + digits[:, j]
        diagonal += bond[local, local]
        for target, source in zip(*offdiag):
            col = words[local == source]
            shift = ((target // d - source // d) * powers[i]
                     + (target % d - source % d) * powers[j])
            rows.append(col + shift)
            columns.append(col)
            values.append(np.full(len(col), bond[target, source]))
    rows.append(words)
    columns.append(words)
    values.append(diagonal)
    matrix = sp.coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))),
                           shape=(len(words), len(words))).tocsr()
    matrix.eliminate_zeros()
    discrepancy = matrix - matrix.getH()
    assert not discrepancy.nnz or np.max(np.abs(discrepancy.data)) < 1e-13
    return matrix, digits


@lru_cache(maxsize=None)
def wrong_cells(length, b, boundaries, forbidden):
    cuts = [i for i in range(length) if boundaries & (1 << i)]
    if not cuts:
        assert not forbidden
        return -1
    wrong = 0
    for first, last in zip(cuts, cuts[1:] + cuts[:1]):
        size = (last - first) % length or length
        internal = [((first + j) % length) for j in range(1, size)]
        dead = any(forbidden & (1 << j) for j in internal)
        wrong += int(dead or size != b)
    return wrong


def check(length, b):
    assert length % b == 0 and length >= 2
    params, margin, e_star, epsilon = diagnostic_parameters(b)
    matrix, digits = literal_ring(length, params)
    left = np.array([s.startswith("L") for s in LET])[digits]
    right = np.array([s.startswith("R") for s in LET])[digits]
    bits = 1 << np.arange(length)
    boundaries = (~left & ~np.roll(right, -1, axis=1)) @ bits
    forbidden = (left & np.roll(right, -1, axis=1)) @ bits
    number, labels = connected_components(matrix, directed=False)
    groups = np.split(np.argsort(labels, kind="stable"), np.cumsum(np.bincount(labels))[:-1])
    diagonal = matrix.diagonal().real
    minima = defaultdict(lambda: float("inf"))
    max_block = 0
    for group in groups:
        first = group[0]
        assert np.all(boundaries[group] == boundaries[first])
        assert np.all(forbidden[group] == forbidden[first])
        wrong = wrong_cells(length, b, int(boundaries[first]), int(forbidden[first]))
        if len(group) == 1:
            energy = diagonal[first]
        else:
            block = matrix[group][:, group].toarray()
            energy = scipy.linalg.eigh(block, subset_by_index=[0, 0], eigvals_only=True,
                                       check_finite=False)[0]
        minima[wrong] = min(minima[wrong], float(energy))
        max_block = max(max_block, len(group))
    selected = minima[0]
    assert selected <= length * e_star + 1e-11
    assert minima[-1] >= -length * epsilon - 1e-11
    gaps = {k: v - selected for k, v in minima.items() if k > 0}
    least_slack = min(gap - k * margin for k, gap in gaps.items())
    assert least_slack >= -1e-11 and minima[-1] > selected
    return dict(length=length, selected_cell_length=b, physical_states=matrix.shape[0],
                transition_components=int(number), largest_component=max_block,
                selection_margin_per_wrong_cell=margin, least_slack_over_bound=least_slack,
                selected_energy=selected, lowest_competing_gap=min(*gaps.values(), minima[-1]-selected),
                lowest_gap_by_number_of_wrong_cells=dict(sorted(gaps.items())),
                no_boundary_gap=minima[-1]-selected, lambda_physical=params["lam"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = dict(scope="Full literal finite rings with K=0, independent real fields and complex swaps, for a selection diagnostic",
                  cases=[check(4, 2), check(4, 4), check(6, 3)])
    output = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(output)
    print(output, end="")
