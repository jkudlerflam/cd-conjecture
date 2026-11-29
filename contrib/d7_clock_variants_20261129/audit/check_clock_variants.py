"""Small independent seven-state audit. Run from any directory with NumPy/SciPy.

The literal calculation enumerates physical words and bond matrix units. The
comparison uses a separate scalar clock formula and CAR on the full payload.
Only one- and two-bit cells enter the literal two-cell calculation.
"""

from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu


def words(n, species):
    return {
        tuple([f"L{x}" for x in bits[:j]] + [head] + [f"R{x}" for x in bits[j:]]):
            (bits, j, head)
        for bits in product((0, 1), repeat=n)
        for j in range(n + 1)
        for head in species
    }


def local_rules(walk, right, left):
    walks = {
        (head, f"R{x}"): ((f"L{x}", head), -walk * (-1 if head == "A" and x else 1))
        for head in ("A", "B") for x in (0, 1)
    }
    conversions = {("A", "R1"): (("B", "R0"), right),
                   ("L1", "A"): (("L0", "B"), left)}
    for rules in (walks, conversions):
        rules.update({dst: (src, np.conj(value)) for src, (dst, value) in rules.items()})
    return walks, conversions


def physical_reduction(n, mass, walk, right, left, p, q):
    cells = words(n, ("A", "B"))
    cells_sorted = list(cells)
    basis = [a + b for a, b in product(cells_sorted, repeat=2)]
    index = {word: i for i, word in enumerate(basis)}
    payloads = list(product((0, 1), repeat=2 * n))
    payload_index = {b: i for i, b in enumerate(payloads)}
    rules = local_rules(walk, right, left)
    edges = ([], [])
    source = np.zeros((len(basis), len(payloads)), dtype=complex)
    for col, word in enumerate(basis):
        edges[0].append((col, col, 2 * mass))
        for pos in range(len(word) - 1):
            for move_table, entries in zip(rules, edges):
                match = move_table.get(word[pos:pos + 2])
                if match is not None and match[1]:
                    target, value = match
                    row = index[word[:pos] + target + word[pos + 2:]]
                    entries.append((row, col, value))
        bits1, pos1, head1 = cells[word[:n + 1]]
        bits2, pos2, head2 = cells[word[n + 1:]]
        if pos1 == n and pos2 == 0:
            source[col, payload_index[bits1 + bits2]] = {
                ("A", "B"): p, ("B", "A"): q,
            }.get((head1, head2), 0)

    operators = []
    for entries in edges:
        rows, cols, values = zip(*entries)
        mat = csc_matrix((values, (rows, cols)), shape=(len(basis),) * 2, dtype=complex)
        assert (mat - mat.conj().T).nnz == 0
        operators.append(mat)
    pair, conv = operators
    solver = splu(pair)
    x = solver.solve(source)
    y = conv @ x
    u = solver.solve(y)
    residual = max(np.max(abs(pair @ x - source)), np.max(abs(pair @ u - y)))
    return -source.conj().T @ x, x.conj().T @ y, -y.conj().T @ u, residual


def scalar_blocks(n, mass, walk, right, left, p, q):
    s = n + 1
    one = np.diag(np.full(s, mass)) - walk * (np.eye(s, k=1) + np.eye(s, k=-1))
    pair = np.kron(one, np.eye(s)) + np.kron(np.eye(s), one)
    inverse = np.linalg.inv(pair)
    source = n * s
    x = inverse[:, source]
    # The minus on P_(i+1) includes the crossed occupied bit in A's sign.
    rung = right * np.eye(s)[:, :n] - left * np.eye(s)[:, 1:]
    u = x[:, None] * np.repeat(rung, s, axis=0)
    v = x[:, None] * np.tile(rung, (s, 1))
    a = u.conj().T @ inverse @ u
    b = v.conj().T @ inverse @ v
    cross = u.conj().T @ inverse @ v
    t = 2 * np.conj(p) * q * cross
    imbalance = abs(q) ** 2 - abs(p) ** 2
    one_payload = np.block([[imbalance * a, t], [t.conj().T, -imbalance * b]])
    const = -abs(q) ** 2 * np.trace(a) - abs(p) ** 2 * np.trace(b)
    zero_order = -(abs(p) ** 2 + abs(q) ** 2) * inverse[source, source]
    return zero_order, const, one_payload


def car_basis(m):
    configs = list(product((0, 1), repeat=m))
    index = {bits: i for i, bits in enumerate(configs)}
    operators = []
    for i in range(m):
        annihilate = np.zeros((len(configs), len(configs)))
        for col, bits in enumerate(configs):
            if bits[i]:
                row = index[bits[:i] + (0,) + bits[i + 1:]]
                annihilate[row, col] = (-1) ** sum(bits[:i])
        operators.append(annihilate)
    return operators


def fock_check(n, mass, walk, right, left, p, q):
    k0, k1, k2, residual = physical_reduction(n, mass, walk, right, left, p, q)
    e0, energy, h = scalar_blocks(n, mass, walk, right, left, p, q)
    ids = np.eye(k2.shape[0])
    operators = car_basis(2 * n)
    expected = energy * ids + sum(
        h[i, j] * (ci.T @ cj) for i, ci in enumerate(operators) for j, cj in enumerate(operators)
    )
    err = float(np.max(abs(k2 - expected)))
    assert max(err, residual, np.max(abs(k1)), np.max(abs(k0 - e0 * ids))) < 2e-13
    if abs(p) == abs(q):
        assert np.max(abs(h[:n, :n])) == np.max(abs(h[n:, n:])) == 0
    return {
        "n": n, "mass": mass, "walk": walk,
        "right_rung": as_pair(right), "left_rung": as_pair(left),
        "AB_port": as_pair(p), "BA_port": as_pair(q),
        "physical_active_states": 4 * (n + 1) ** 2 * 4 ** n,
        "payload_states": len(ids), "solve_max_abs_residual": float(residual),
        "K0_scalar_max_abs_error": float(np.max(abs(k0 - e0 * ids))),
        "K1_max_abs": float(np.max(abs(k1))), "K2_full_Fock_max_abs_error": err,
        "K2_vacuum": as_pair(energy),
        "hopping": [[as_pair(x) for x in row] for row in h[:n, n:]],
        "bulk_onsite_max_abs": float(np.max(abs(h[:n, :n] + h[n:, n:]))),
    }


def exact_square():
    # Unit walk on path_2, mass 2; R entries depend on Hamming distance.
    f = Fraction
    distance = (f(7, 24), f(1, 12), f(1, 24))
    square = list(product(range(2), repeat=2))
    r = [[distance[sum(x != y for x, y in zip(i, j))] for j in square] for i in square]
    for i, vi in enumerate(square):
        nei = [k for k, vk in enumerate(square) if sum(x != y for x, y in zip(vi, vk)) == 1]
        assert all(4 * r[i][j] - sum(r[k][j] for k in nei) == int(i == j) for j in range(4))
    x = [row[square.index((1, 0))] for row in r]
    u = [xx if i == 0 else f(0) for xx, (i, j) in zip(x, square)]
    v = [xx if j == 0 else f(0) for xx, (i, j) in zip(x, square)]
    def contract(a, b):
        return sum(a[i] * r[i][j] * b[j] for i, j in product(range(4), repeat=2))
    aa, bb, ab = contract(u, u), contract(v, v), contract(u, v)
    assert (aa, bb, ab) == (f(43, 13824), f(427, 13824), f(67, 13824))
    assert 3 * (aa - bb) == -f(1, 12) and 4 * ab == f(67, 3456)
    return {"A": str(aa), "B": str(bb), "X": str(ab), "bulk_onsite": "-1/12",
            "hopping": "67 i / 3456", "port": "p=1 on AB, q=2i on BA"}


def direct_swap(n, v):
    # Enumerate physical W words to project only the directed R0 L1 -> R1 L0.
    cells = words(n, ("W",))
    payloads = list(product((0, 1), repeat=2 * n))
    index = {bits: i for i, bits in enumerate(payloads)}
    literal = np.zeros((len(payloads),) * 2)
    for word1, (bits1, j1, _) in cells.items():
        for word2, (bits2, j2, _) in cells.items():
            if word1[-1] == "R0" and word2[0] == "L1":
                out1 = cells[word1[:-1] + ("R1",)][0]
                out2 = cells[("L0",) + word2[1:]][0]
                literal[index[out1 + out2], index[bits1 + bits2]] += abs(v[j1] * v[j2]) ** 2
    c = car_basis(2 * n)
    factor = (1 - abs(v[n]) ** 2) * (1 - abs(v[0]) ** 2)
    err = np.max(abs(literal - factor * c[n - 1].T @ c[n]))
    assert err < 1e-14
    return {"n": n, "clock": v.tolist(), "factor": float(factor), "full_Fock_max_abs_error": float(err)}


def as_pair(value):
    return [float(np.real(value)), float(np.imag(value))]


def main():
    imbalanced = fock_check(1, 2, 1, 1, 0, 1, 2j)
    assert abs(imbalanced["hopping"][0][0][1] - 67 / 3456) < 1e-14
    assert abs(imbalanced["bulk_onsite_max_abs"] - 1 / 12) < 1e-14
    result = {
        "scope": "two-cell lambda^2 g^2 coefficient stripped of |v_n v_0|^2; complete payload Fock spaces",
        "exact_n1_imbalanced": exact_square(),
        "literal_Fock_controls": [
            imbalanced, fock_check(2, 2, 0.7, 1 + 0.25j, -0.4 + 0.7j, -1, 1j),
            fock_check(2, 2, 0.7, 1 + 0.25j, -0.4 + 0.7j, 1 - 0.5j, 1.75j),
        ],
        "direct_RL_exchange": [direct_swap(n, v / np.linalg.norm(v)) for n, v in (
            (1, np.ones(2)), (2, np.array([4, 2, 1])), (3, np.array([8, 4, 2, 1])),
        )],
    }
    destination = Path(__file__).with_name("clock_variant_checks.json")
    destination.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"max_Fock_residual": max(r["K2_full_Fock_max_abs_error"] for r in result["literal_Fock_controls"]),
                      "max_direct_RL_residual": max(r["full_Fock_max_abs_error"] for r in result["direct_RL_exchange"])}))


if __name__ == "__main__":
    main()
