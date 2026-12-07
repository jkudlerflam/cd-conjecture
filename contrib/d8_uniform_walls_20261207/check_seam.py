"""Test one exact seam edit on small physical rings at the prescribed U(t)."""

from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigvalsh, solve
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "d8_wall_band_20261204"))
from bond import BULK, CHARGE, LETTERS, WALL, full_bond, rules, wall_map
from boundary_check import tree_prediction


def seam_test(lengths, wall_index, t):
    # Only the total-charge-zero block is used for this diagnostic.
    skeleton = [letters for length in lengths for letters in [WALL] + [BULK] * length]
    words = [word for word in product(*skeleton) if sum(CHARGE[x] for x in word) == 0]
    index = {word: k for k, word in enumerate(words)}
    wall_sites = [j for j, alphabet in enumerate(skeleton) if alphabet == WALL]
    site = wall_sites[wall_index]
    size = len(skeleton)
    dim = len(words)
    w, detuning, u, chi = 0.5, 1, -0.25, 0.25
    lam, upper = t**5, t**-30
    tau = lam**2 * t**2
    pairs = list(product(LETTERS, repeat=2))
    h = full_bond(w, detuning, t, 0, 0, field=u*tau, termination=1).astype(complex)
    left, right = pairs.index(("1", "0")), pairs.index(("0", "1"))
    h[left, right] += 1j * chi * tau
    h[right, left] -= 1j * chi * tau
    bounded_moves = {pair: [(pairs[i], h[i, j]) for i in np.flatnonzero(h[:, j])]
                     for j, pair in enumerate(pairs)}
    ports = {src: (dst, amp) for src, dst, amp, tag in rules(w) if tag == "wall"}
    flanks, emission = wall_map()
    cross = -emission.T @ emission
    np.fill_diagonal(cross, 0)  # Same-flank terms are exactly diagonal.

    bounded = 2 * lam * len(lengths) * np.eye(dim, dtype=complex)
    wall_hops = np.zeros((dim, dim))
    seam = np.zeros((dim, dim))
    gate_pairs = {j: [] for j in range(size)}
    for col, word in enumerate(words):
        def after(sites, target):
            new = list(word)
            for j, letter in zip(sites, target):
                new[j] = letter
            return index[tuple(new)]

        for j in range(size):
            k = (j+1) % size
            src = word[j], word[k]
            for dst, amp in bounded_moves[src]:
                bounded[after((j, k), dst), col] += amp
            if src in ports:
                dst, amp = ports[src]
                row = after((j, k), dst)
                gate_pairs[j].append((col, row, amp))
                wall_hops[row, col] += amp
                wall_hops[col, row] += amp
        neighbours = ((site-1) % size, (site+1) % size)
        flank_col = flanks.index(tuple(word[j] for j in neighbours))
        for row in np.flatnonzero(cross[:, flank_col]):
            seam[after(neighbours, flanks[row]), col] += cross[row, flank_col]

    # Form the Strang circuit from the literal P -> Q transitions on each bond.
    rotation = np.eye(dim)
    angle = np.sqrt(lam / upper)
    for side, fraction in (("L", 0.5), ("R", 1), ("L", 0.5)):
        cosine, sine = np.cos(angle*fraction), np.sin(angle*fraction)
        for j, edges in gate_pairs.items():
            if not edges or (skeleton[j] == WALL) != (side == "R"):
                continue
            for p, q, amp in edges:
                rp, rq = rotation[p].copy(), rotation[q].copy()
                rotation[p] = cosine * rp - amp * sine * rq
                rotation[q] = cosine * rq + amp * sine * rp
    assert np.max(np.abs(rotation.T @ rotation - np.eye(dim))) < 3.e-15

    # D H D - E D^2 is a congruence of the exact physical pencil. Separating
    # the mass diagonal avoids losing the head/port scales when U is large.
    nq = np.array([word.count("Q") for word in words])
    scale = np.where(nq, upper**-0.5, 1.)
    scaled = scale[:, None] * scale[None, :]
    physical = np.diag(nq) + scaled * bounded + (scaled * np.sqrt(lam*upper)) * wall_hops
    removed_term = lam * scaled * (rotation.T @ seam @ rotation)
    vac = index[tuple("P" if alphabet == WALL else "0" for alphabet in skeleton)]
    active = np.arange(dim) != vac

    def bottom(pencil):
        assert np.allclose(pencil, pencil.conj().T, rtol=0, atol=1.e-15)
        high = pencil[np.ix_(active, active)]
        assert eigvalsh(high, subset_by_index=(0, 0))[0] > 0.5
        coupling = pencil[active, vac]
        weights = np.diag(scale[active]**2)

        def scalar(energy):
            inverse_source = solve(high - energy*weights, coupling, assume_a="pos")
            return (pencil[vac, vac] - np.vdot(coupling, inverse_source)).real - energy

        return brentq(scalar, -0.25, 0.25, xtol=1.e-27)

    on = bottom(physical)
    off = bottom(physical - removed_term)
    m, ell = lengths[wall_index-1], lengths[wall_index]
    scalar, second_order, _ = tree_prediction(m, ell)
    expected = 2 * scalar
    measured = (off - on) / lam**2
    return dim, expected, measured, -second_order


def main():
    rows = []
    for lengths, wall_index in (((1, 1, 1), 0), ((0, 1, 2), 2)):
        differences = []
        for t in (0.25, 0.125, 0.0625):
            dim, expected, measured, coefficient = seam_test(lengths, wall_index, t)
            differences.append(abs(measured - expected))
            rows.append(dict(intervals=lengths, wall_index=wall_index, t=t, dimension=dim,
                             scalar_prediction=round(expected, 9), measured=round(measured, 9),
                             g_squared_prediction=round(coefficient, 9),
                             measured_excess_over_g_squared=round((measured-expected)/t**2, 9)))
        assert differences[-1] < differences[0] and differences[-1] < 1.e-4
        assert abs((measured-expected)/t**2 - coefficient) < 2.e-5
    print(json.dumps(dict(method="physical charge-zero seam edit, rescaled Schur pencil",
                          a=4, D=1, w=0.5, u=-0.25, chi=0.25, nu=0, tests=rows), indent=2))


if __name__ == "__main__":
    main()
