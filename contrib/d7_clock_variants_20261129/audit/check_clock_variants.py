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
from scipy.linalg import eig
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


def rational_inverse(matrix):
    dim = len(matrix)
    work = [row.copy() + [Fraction(i == j) for j in range(dim)] for i, row in enumerate(matrix)]
    for j in range(dim):
        pivot = next(i for i in range(j, dim) if work[i][j])
        work[j], work[pivot] = work[pivot], work[j]
        work[j] = [x / work[j][j] for x in work[j]]
        for i in range(dim):
            if i != j:
                scale = work[i][j]
                work[i] = [x - scale * y for x, y in zip(work[i], work[j])]
    result = [row[dim:] for row in work]
    assert all(sum(a * b for a, b in zip(matrix[i], (row[j] for row in result))) == int(i == j)
               for i, j in product(range(dim), repeat=2))
    return result


def exact_corner():
    # p=q=g_R=1, g_L=-1; mass=2, walk=1/2. C_i=P_i+P_(i+1).
    square = list(product(range(3), repeat=2))
    pair = [[Fraction(4 * (a == b)) - Fraction(sum(abs(u - v) for u, v in zip(a, b)) == 1, 2)
             for b in square] for a in square]
    r = rational_inverse(pair)
    x = [row[square.index((2, 0))] for row in r]
    t = [[2 * sum(x[u] * r[u][v] * x[v] for u, a in enumerate(square) if a[0] in (i, i + 1)
                for v, b in enumerate(square) if b[1] in (j, j + 1))
          for j in range(2)] for i in range(2)]
    s = t[::-1]
    a, off = s[0]
    b = s[1][1]
    assert s[1][0] == off and a > 0 and b > 0 and off > 0 and a * b - off ** 2 > 0
    beta = -a - b
    assert t[1][0] + beta == -b and t == [[off, b], [a, off]]
    return {"scope": "Leading hopping T=JS, with AB and BA port coefficients +1",
            "mass": "2", "walk": "1/2", "right_rung": "1", "left_rung": "-1",
            "S": [[str(v) for v in row] for row in s], "beta": str(beta),
            "energies": "2(s cos(k) ± b sin(k)), s=S01>0, b=S11>0",
            "linear_root_count": 4, "opposite_pair_sums_collide": True}


def numerical_corner():
    n, mass, walk = 4, 2, 0.9
    _, _, h = scalar_blocks(n, mass, walk, 1, 1, -1, 1)
    t = h[:n, n:].real
    s = t[::-1]
    err = np.linalg.norm(s - s.T, 2)
    assert err < 1e-14 and np.min(np.linalg.eigvalsh(s)) > 0
    beta = -1.5 / np.linalg.inv(s)[0, 0]
    qmat = s.copy()
    qmat[0, 0] += beta
    bmat = qmat[::-1, ::-1]
    vals, vecs = eig(qmat, bmat)
    errs = [np.linalg.norm(qmat @ u - v * (bmat @ u)) for v, u in zip(vals, vecs.T)]
    unit = [v for v in vals if abs(abs(v) - 1) < 1e-10]
    assert len(unit) == 2 and min(abs(np.imag(v)) for v in unit) > 0.3
    hopping = qmat[::-1, :]
    slopes, roots = [], []
    for xi in unit:
        for branch in (0, 1):
            k = (np.pi - np.angle(xi)) / 2 - np.pi * branch
            phase = np.exp(1j * k)
            symbol = phase * hopping + np.conj(phase) * hopping.T
            levels, modes = np.linalg.eigh(symbol)
            near = np.argmin(abs(levels))
            assert abs(levels[near]) < 1e-13 and np.sort(abs(levels))[1] > 1e-6
            u = modes[:, near]
            velocity = np.vdot(u, (1j * phase * hopping - 1j * np.conj(phase) * hopping.T) @ u).real
            assert abs(velocity) > 1e-6
            roots.append(float(k))
            slopes.append(float(velocity))
    return {"n": n, "mass": mass, "walk": walk, "right_rung": 1, "left_rung": 1,
            "AB_port": -1, "BA_port": 1, "beta_recipe": "-1.5/(S^-1)00", "beta": float(beta),
            "S_symmetry_residual": float(err), "eigenvalues": [as_pair(v) for v in vals],
            "pencil_max_abs_residual": float(max(errs)), "unit_root_angles": roots,
            "orthonormal_bloch_slopes": slopes}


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
        "matched_real_rungs_extra_RL_exchange_n2": exact_corner(),
        "matched_real_rungs_extra_RL_exchange_n4": numerical_corner(),
    }
    destination = Path(__file__).with_name("clock_variant_checks.json")
    destination.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"max_Fock_residual": max(r["K2_full_Fock_max_abs_error"] for r in result["literal_Fock_controls"]),
                      "max_direct_RL_residual": max(r["full_Fock_max_abs_error"] for r in result["direct_RL_exchange"])}))


if __name__ == "__main__":
    main()
