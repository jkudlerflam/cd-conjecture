"""Exact reachable-control and CAR cancellation audit; no heavy numerics.

All candidate comparisons use owned snapshots. Imported numerical helpers
are local Team B standard-library rational arithmetic, not Team A code.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib
import json
import math
import time
from seven_state_checks import solve
from checks import add, annihilator, eye, kron, mul, scale, tr


def qp(a=0, b=0):
    return F(a), F(b)


def qadd(x, y):
    return x[0]+y[0], x[1]+y[1]


def qneg(x):
    return -x[0], -x[1]


def qmul(x, y):
    return x[0]*y[0]+5*x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def qinv(x):
    denominator = x[0]*x[0]-5*x[1]*x[1]
    assert denominator
    return x[0]/denominator, -x[1]/denominator


def qdiv(x, y):
    return qmul(x, qinv(y))


def qvalue(x):
    return float(x[0])+math.sqrt(5)*float(x[1])


def qprint(x):
    return dict(rational=str(x[0]), sqrt5_coefficient=str(x[1]), decimal=qvalue(x))


def reachable_controls():
    p = qp(F(1, 4), F(-1, 20))
    half = qp(F(1, 2))
    center, slope = qp(F(-8417, 250000)), qp(F(1057, 125000))
    gamma = [qadd(qp(1), qneg(p)), half, p]
    eta = qdiv(slope, qadd(gamma[0], qneg(half)))
    mu = qadd(center, qneg(qmul(half, eta)))
    det = qadd(qp(F(1, 4)), qneg(qmul(p, p)))
    assert det == qp(F(7, 40), F(1, 40))
    target_a = [qp(F(-22573, 1000000)), qp(F(1, 500000))]
    target_b = [qp(F(6031, 500000)), qp(F(1, 250000))]
    kl, kr = [], []
    for a, b in zip(target_a, target_b):
        left = qdiv(qadd(qmul(half, a), qneg(qmul(p, b))), det)
        right = qdiv(qadd(qmul(half, b), qneg(qmul(p, a))), det)
        assert qadd(qmul(half, left), qmul(p, right)) == a
        assert qadd(qmul(p, left), qmul(half, right)) == b
        kl.append(left)
        kr.append(right)
    target_diagonal = [qp(F(-6303, 250000)), center, qp(F(-10531, 250000))]
    assert [qadd(mu, qmul(eta, g)) for g in gamma] == target_diagonal
    endpoint_weight = qmul(p, p)
    assert endpoint_weight == qp(F(3, 40), F(-1, 40))
    primitive_background = [qvalue(qadd(mu, eta)), qvalue(mu),
                            qvalue(kl[0]), qvalue(kl[1]), qvalue(kr[0]), qvalue(kr[1])]
    return dict(exact_profile_determinant=qprint(det),
                exact_control_reconstruction=True,
                mu=qprint(mu), eta=qprint(eta),
                kappaL=dict(real=qprint(kl[0]), imag=qprint(kl[1])),
                kappaR=dict(real=qprint(kr[0]), imag=qprint(kr[1])),
                tau_prefactor=qprint(endpoint_weight),
                tau="lambda^2*g^2*(3-sqrt(5))/40",
                largest_to_smallest_background_Hermitian_coefficient_ratio=max(abs(x) for x in primitive_background)/min(abs(x) for x in primitive_background),
                full_microscopic_ratio="Not a fixed number until lambda, g, nu, Delta are chosen",
                matched_swaps_suffice=False)


def gauge_checks():
    move_count = conversion_count = source_count = 0
    def literal_word(head, clock, bits):
        return tuple(["L"+str(b) for b in bits[:clock]]+[head]
                     +["R"+str(b) for b in bits[clock:]])
    def phase(word):
        return (-1)**word.count("L1") if "A" in word else 1
    def index(bits):
        return sum(b*2**(len(bits)-1-j) for j, b in enumerate(bits))
    for n in range(1, 7):
        words = list(product((0, 1), repeat=n))
        fermions = [annihilator(n, j) for j in range(n)]
        for bits in words:
            for j in range(n):
                for head in ("A", "B"):
                    gauge_in = phase(literal_word(head, j, bits))
                    gauge_out = phase(literal_word(head, j+1, bits))
                    literal = -(-1)**bits[j] if head == "A" else -1
                    assert gauge_out*literal*gauge_in == -1
                    move_count += 1
                # Each directed conversion's transformed matrix element is
                # the creation/annihilation CAR sign for orbital j.
                if bits[j] == 0:
                    out = bits[:j]+(1,)+bits[j+1:]
                    transformed = phase(literal_word("A", j, out))*phase(literal_word("B", j, bits))
                    assert tr(fermions[j])[index(out), index(bits)] == transformed
                else:
                    out = bits[:j]+(0,)+bits[j+1:]
                    transformed = phase(literal_word("B", j, out))*phase(literal_word("A", j, bits))
                    assert fermions[j][index(out), index(bits)] == transformed
                conversion_count += 1
        for left in words:
            for right in words:
                # The right head is at clock zero: A carries no prefix.
                gauge_BA = phase(literal_word("B", n, left))*phase(literal_word("A", 0, right))
                gauge_AB = phase(literal_word("A", n, left))*phase(literal_word("B", 0, right))
                assert gauge_BA == 1 and -gauge_AB == -(-1)**sum(left)
                source_count += 1
    return dict(payload_lengths=[1, 6], exact_walk_gauge_checks=move_count,
                exact_conversion_gauge_checks=conversion_count,
                exact_two_cell_source_gauge_checks=source_count,
                gauged_source="|BA> tensor I - |AB> tensor P_L")


def kernels_and_cancellation():
    n = 3
    positions = list(product(range(n+1), repeat=2))
    a = [[F(4 if p == q else -int((p[0] == q[0] and abs(p[1]-q[1]) == 1)
                                  or (p[1] == q[1] and abs(p[0]-q[0]) == 1)))
          for q in positions] for p in positions]
    x = solve(a, [F(p == (n, 0)) for p in positions])
    us = [[value*F(p[0] == j) for p, value in zip(positions, x)] for j in range(n)]
    vs = [[value*F(p[1] == j) for p, value in zip(positions, x)] for j in range(n)]
    ru, rv = [solve(a, u) for u in us], [solve(a, v) for v in vs]
    dot = lambda u, v: sum(x*y for x, y in zip(u, v))
    kl = [[dot(u, v) for v in ru] for u in us]
    kr = [[dot(u, v) for v in rv] for u in vs]
    cross = [[dot(u, v) for v in rv] for u in us]
    f = [annihilator(n, i) for i in range(n)]
    for kernel in (kl, kr):
        assert kernel == [list(row) for row in zip(*kernel)]
        generated = {}
        for i in range(n):
            for j in range(n):
                operators = add(mul(f[i], tr(f[j])), mul(tr(f[i]), f[j]))
                generated = add(generated, scale(operators, kernel[i][j]))
        assert generated == scale(eye(2**n), sum(kernel[i][i] for i in range(n)))
    parity = {(i, i): F((-1)**i.bit_count()) for i in range(2**n)}
    # Compare the raw two-port source-parity cross operators with global CAR.
    global_f = [annihilator(2*n, i) for i in range(2*n)]
    source_cross = {}
    fermion_cross = {}
    for i in range(n):
        for j in range(n):
            forward = scale(kron(mul(parity, tr(f[i])), f[j], 2**n), F(-1))
            backward = scale(kron(mul(f[i], parity), tr(f[j]), 2**n), F(-1))
            source_cross = add(source_cross, scale(add(forward, backward), -2*cross[i][j]))
            hop = mul(tr(global_f[i]), global_f[n+j])
            fermion_cross = add(fermion_cross, scale(add(hop, tr(hop)), -2*cross[i][j]))
    assert source_cross == fermion_cross
    return dict(payload_length=n, carrier_vertices=n+1,
                scalar_product_matrix_dimension=len(positions),
                real_symmetric_onsite_kernels_exact=True,
                full_one_cell_Fock_dimension=2**n,
                exact_same_cell_CAR_cancellation=True,
                scalar_left_trace=str(sum(kl[i][i] for i in range(n))),
                scalar_right_trace=str(sum(kr[i][i] for i in range(n))),
                full_two_cell_Fock_dimension=2**(2*n),
                exact_source_parity_cross_hopping_check=True,
                exact_T=[[str(-2*x) for x in row] for row in cross])


def main():
    started = time.monotonic()
    result = dict(physical_controls=reachable_controls(), literal_gauge=gauge_checks(),
                  leading_coefficient=kernels_and_cancellation())
    folder = Path(__file__).resolve().parent
    candidate_path = folder/"inputs"/"team_a_n3_snapshot.json"
    candidate = json.loads(candidate_path.read_text())
    assert result["leading_coefficient"]["exact_T"] == candidate["T"]
    result["input_snapshot"] = "inputs/team_a_n3_snapshot.json"
    result["original_candidate_source"] = "contrib/unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.json"
    result["candidate_snapshot_sha256"] = hashlib.sha256(candidate_path.read_bytes()).hexdigest()
    result["source_sha256"] = {name: hashlib.sha256((folder/name).read_bytes()).hexdigest()
                                for name in ("n3_controls.py", "checks.py", "seven_state_checks.py")}
    result["elapsed_seconds"] = time.monotonic()-started
    result["scope"] = "Exact leading coefficient and physical-control map; no all-n band, thermodynamic matching or CFT claim"
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
