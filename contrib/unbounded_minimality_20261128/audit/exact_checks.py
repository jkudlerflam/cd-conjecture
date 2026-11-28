#!/usr/bin/env python3
"""Tiny independent algebra checks; standard library only, no eigensolver.

The proofs are in REFLECTION.md and FREE_RANGE.md. The rational and exact
binary-arithmetic checks here exercise conventions and concrete examples,
not extrapolations in system size. Output stays in this owned audit folder.
"""

from fractions import Fraction as F
from pathlib import Path
import json
import math
import time


def matadd(*matrices):
    return [[sum(a[i][j] for a in matrices) for j in range(len(matrices[0][0]))]
            for i in range(len(matrices[0]))]


def scale(s, a):
    return [[s * x for x in row] for row in a]


def mm(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]


def adj(a):
    return [[a[j][i].conjugate() for j in range(len(a))]
            for i in range(len(a[0]))]


def kron(a, b):
    return [[a[i][j] * b[u][v] for j in range(len(a[0])) for v in range(len(b[0]))]
            for i in range(len(a)) for u in range(len(b))]


def kron_many(matrices):
    out = [[1]]
    for a in matrices:
        out = kron(out, a)
    return out


def rank_exact(a):
    a = [[F(x) for x in row] for row in a]
    row = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(row, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[row], a[pivot] = a[pivot], a[row]
        p = a[row][col]
        a[row] = [x / p for x in a[row]]
        for i in range(len(a)):
            if i != row:
                p = a[i][col]
                a[i] = [x - p * y for x, y in zip(a[i], a[row])]
        row += 1
        if row == len(a):
            break
    return row


def laurent_add(*polys):
    out = {}
    for p in polys:
        for r, c in p.items():
            out[r] = out.get(r, 0) + c
    return {r: c for r, c in out.items() if c != 0}


def laurent_mul(p, q):
    out = {}
    for r, c in p.items():
        for s, d in q.items():
            out[r + s] = out.get(r + s, 0) + c * d
    return {r: c for r, c in out.items() if c != 0}


def check_tilted_jw():
    ident = [[1, 0], [0, 1]]
    x = [[0, 1], [1, 0]]
    y = [[0, -1j], [1j, 0]]
    z = [[1, 0], [0, -1]]
    annihilate = [[0, 1], [0, 0]]
    bond = scale(0.5, matadd(kron(y, y), kron(x, y), scale(-1, kron(y, x))))
    h_spin = matadd(kron(bond, ident), kron(ident, bond))
    cs = [kron_many([z] * j + [annihilate] + [ident] * (2 - j))
          for j in range(3)]
    h_fermion = [[0j] * 8 for _ in range(8)]
    for j in range(2):
        piece = matadd(scale(0.5 - 1j, mm(adj(cs[j]), cs[j + 1])),
                       scale(-0.5, mm(adj(cs[j]), adj(cs[j + 1]))))
        h_fermion = matadd(h_fermion, piece, adj(piece))
    discrepancy = max(abs(h_spin[i][j] - h_fermion[i][j])
                      for i in range(8) for j in range(8))
    assert discrepancy == 0
    # Every coefficient is binary-exact; this equality has no rounding budget.
    h00 = {1: 0.5 - 1j, -1: 0.5 + 1j}
    h11 = {1: -0.5 - 1j, -1: -0.5 + 1j}
    h01 = {1: -0.5, -1: 0.5}
    h10 = {1: 0.5, -1: -0.5}
    determinant = laurent_add(laurent_mul(h00, h11),
                              {r: -c for r, c in laurent_mul(h01, h10).items()})
    assert determinant == {-2: -1, 0: 1, 2: -1}
    ks = [-5 * math.pi / 6, -math.pi / 6, math.pi / 6, 5 * math.pi / 6]
    slopes = [2 * math.cos(k) for k in ks]
    return dict(literal_open_three_site_matrix_discrepancy=discrepancy,
                laurent_determinant={str(r): float(c.real) for r, c in sorted(determinant.items())},
                root_momenta_over_pi=[-5 / 6, -1 / 6, 1 / 6, 5 / 6],
                slopes=slopes, nambu_roots=4, right=2, left=2,
                nonchiral_c=1, literal_nonzero_pauli_terms=3,
                nonzero_coefficient_ratio=1)


def check_reflection():
    # The field counterexample's determinant is checked at rational points
    # on the unit circle, avoiding irrational floating matrix arithmetic.
    f = F(4, 5)
    rational_cases = 0
    for j in range(-25, 26):
        u = F(j, 7)
        cosine = (1 - u * u) / (1 + u * u)
        sine = 2 * u / (1 + u * u)
        determinant = (f + 2 * cosine) ** 2 - 9 * cosine ** 2 - sine ** 2
        expected = f * f - 1 + 4 * f * cosine - 4 * cosine ** 2
        assert determinant == expected
        rational_cases += 1
    ranks = []
    for n in range(1, 13):
        jmat = [[int(i + j == n - 1) for j in range(n)] for i in range(n)]
        diag_s = [[(i + 1) * int(i == j) for j in range(n)] for i in range(n)]
        t = mm(jmat, diag_s)
        skew = [[t[i][j] - t[j][i] for j in range(n)] for i in range(n)]
        rank = rank_exact(skew)
        assert rank == 2 * (n // 2)
        commuting_s = [[2 * int(i == j) + jmat[i][j] for j in range(n)] for i in range(n)]
        commuting_t = mm(jmat, commuting_s)
        commuting_skew = [[commuting_t[i][j] - commuting_t[j][i] for j in range(n)] for i in range(n)]
        assert rank_exact(commuting_skew) == 0
        ranks.append(dict(n=n, diagonal_S_skew_rank=rank,
                          diagonal_S_zero_field_modes=n-rank,
                          commuting_S_zero_field_modes=n))
    cosines = [(4 - math.sqrt(7)) / 10, (4 + math.sqrt(7)) / 10]
    roots = sorted([sign * math.acos(c) for c in cosines for sign in (-1, 1)])
    slopes = [-math.sin(k) * (2 - 8 * math.cos(k) / math.sqrt(1 + 8 * math.cos(k) ** 2))
              for k in roots]
    assert all(abs(s) > 0 for s in slopes)
    assert sum(s > 0 for s in slopes) == sum(s < 0 for s in slopes) == 2
    return dict(rational_determinant_identity_cases=rational_cases,
                zero_field_rank_cases=ranks,
                robust_counterexample_f=str(f),
                robust_counterexample_cosines=cosines,
                robust_counterexample_momenta=roots,
                robust_counterexample_slopes=slopes,
                robust_counterexample_nonchiral_c=2)


def check_blocking():
    checks = 0
    for support in range(2, 41):
        for block in range(1, 41):
            touched = max((start + support - 1) // block + 1 for start in range(block))
            expected = 1 + (support - 2 + block) // block
            assert touched == expected
            assert (touched <= 2) == (block >= support - 1)
            checks += 1
    return dict(support_range=[2, 40], block_range=[1, 40],
                enumerated_cases=checks, minimal_block_formula="b=A-1",
                minimal_full_hilbert_dimension="2^(A-1)")


def check_velocity():
    rows = []
    for denominator in (10, 100, 10000, 100000000):
        mu = F(2) - F(1, denominator)
        kappa_squared = F(1, 2) + mu * mu / 4
        speed_squared = 4 - mu * mu
        normalized_speed_squared = speed_squared / kappa_squared
        assert normalized_speed_squared > 0
        rows.append(dict(mu=str(mu), normalized_speed_squared=str(normalized_speed_squared),
                         normalized_speed=math.sqrt(float(normalized_speed_squared)),
                         nonzero_pauli_coefficient_ratio=float(mu)))
    return dict(central_charge_each_member=1, limiting_endpoint="z=2, nonconformal",
                rows=rows)


def main():
    start = time.perf_counter()
    result = dict(status="all assertions passed", method="standard-library exact algebra plus analytic-formula decimal displays",
                  tilted_nearest_neighbour=check_tilted_jw(), reflection=check_reflection(),
                  contiguous_blocking=check_blocking(), normalized_velocity=check_velocity())
    result["runtime_seconds"] = time.perf_counter() - start
    destination = Path(__file__).with_name("checks.json")
    destination.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(dict(status=result["status"], output=str(destination),
                          runtime_seconds=result["runtime_seconds"]), indent=2))


if __name__ == "__main__":
    main()
