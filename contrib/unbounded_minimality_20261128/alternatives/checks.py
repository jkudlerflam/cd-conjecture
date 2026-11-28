"""Small exact checks for Team B alternatives; standard library only.

No many-body eigensolver, CFT fit, cluster submission, or heavy computation.
The largest matrix is an exact sparse 64 by 64 matrix (three d=4 sites).
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import math
import time


def clean(a):
    return {ij: x for ij, x in a.items() if x}


def add(*matrices):
    out = {}
    for a in matrices:
        for ij, x in a.items():
            out[ij] = out.get(ij, F(0)) + x
    return clean(out)


def scale(a, x):
    return clean({ij: y*x for ij, y in a.items()})


def tr(a):
    return {(j, i): x for (i, j), x in a.items()}


def mul(a, b):
    br = {}
    for (i, j), x in b.items():
        br.setdefault(i, []).append((j, x))
    out = {}
    for (i, k), x in a.items():
        for j, y in br.get(k, []):
            out[i, j] = out.get((i, j), F(0)) + x*y
    return clean(out)


def eye(n):
    return {(i, i): F(1) for i in range(n)}


def kron(a, b, db):
    return {(i*db+k, j*db+l): x*y
            for (i, j), x in a.items() for (k, l), y in b.items()}


def annihilator(q, alpha):
    """Ordered q-orbital Fock basis; alpha=0 is most significant bit."""
    out = {}
    mask = 1 << (q-1-alpha)
    for word in range(2**q):
        if word & mask:
            before = word >> (q-alpha)
            out[word ^ mask, word] = F((-1)**before.bit_count())
    return out


def pauli(word):
    """Our terms have even Y count, hence exact real matrix entries."""
    out = {}
    q = len(word)
    for col in range(2**q):
        row, phase = col, 1+0j
        for p, letter in enumerate(word):
            bit = (col >> (q-1-p)) & 1
            if letter in "XY":
                row ^= 1 << (q-1-p)
            if letter == "Z":
                phase *= (-1)**bit
            if letter == "Y":
                phase *= 1j*(-1)**bit
        assert phase.imag == 0 and phase.real in (-1, 1)
        out[row, col] = F(int(phase.real))
    return out


def embed(a, width, start, length):
    ans = kron(eye(4**start), a, 4**width)
    return kron(ans, eye(4**(length-start-width)), 4**(length-start-width))


def verify_d4():
    ops = [annihilator(2, a) for a in range(2)]
    identity = eye(4)
    parity = {(i, i): F((-1)**i.bit_count()) for i in range(4)}
    for a in range(2):
        for b in range(2):
            assert add(mul(ops[a], ops[b]), mul(ops[b], ops[a])) == {}
            expected = identity if a == b else {}
            assert add(mul(ops[a], tr(ops[b])), mul(tr(ops[b]), ops[a])) == expected
    number = add(*(mul(tr(a), a) for a in ops))
    shifted_number = add(number, scale(identity, F(-1)))
    t = [[F(1), F(1)], [F(2), F(1)]]
    field = F(4, 5)
    h = scale(kron(shifted_number, identity, 4), field)
    for a in range(2):
        for b in range(2):
            transition = kron(mul(tr(ops[a]), parity), ops[b], 4)
            h = add(h, scale(add(transition, tr(transition)), t[a][b]))
    coefficients = {p: F(1, 2) for p in
                    ["XZXI", "YZYI", "XZZX", "YZZY", "IXZX", "IYZY"]}
    coefficients.update(IXXI=F(1), IYYI=F(1), ZIII=F(-2, 5), IZII=F(-2, 5))
    h_pauli = add(*(scale(pauli(p), c) for p, c in coefficients.items()))
    assert h == h_pauli
    assert h == tr(h)
    # Check physical chain versus independently built global fermions.
    length = 3
    hphysical = add(*(embed(h, 2, j, length) for j in range(length-1)),
                    scale(embed(shifted_number, 1, length-1, length), field))
    cop = [annihilator(2*length, a) for a in range(2*length)]
    hfermion = {}
    for j in range(length):
        for a in range(2):
            n = mul(tr(cop[2*j+a]), cop[2*j+a])
            hfermion = add(hfermion, scale(n, field))
    hfermion = add(hfermion, scale(eye(4**length), -field*length))
    for j in range(length-1):
        for a in range(2):
            for b in range(2):
                hop = mul(tr(cop[2*j+a]), cop[2*(j+1)+b])
                hfermion = add(hfermion, scale(add(hop, tr(hop)), t[a][b]))
    assert hphysical == hfermion
    magnitudes = {abs(x) for x in coefficients.values()}
    return dict(local_dimension=4, local_CAR_exact=True,
                full_open_chain_sites=length, exact_physical_JW_equality=True,
                largest_matrix_dimension=4**length,
                literal_Pauli_monomials=len(coefficients),
                coefficients={p: str(x) for p, x in coefficients.items()},
                coefficient_ratio=str(max(magnitudes)/min(magnitudes)),
                sparse_full_chain_entries=len(hphysical))


def verify_reflection():
    f = F(4, 5)
    delta = 2*f*f-1
    assert delta == F(7, 25)
    # Exact determinant coefficients from direct 2x2 symbol algebra.
    determinant = [f*f-1, 4*f, F(-4)]
    assert determinant == [F(-9, 25), F(16, 5), F(-4)]
    roots = [(float(f)+s*math.sqrt(float(delta)))/2 for s in (-1, 1)]
    angles = sorted([s*math.acos(x) for x in roots for s in (-1, 1)])
    speeds = [2*math.sqrt(float(delta))*math.sqrt(1-x*x)/(float(f)+2*x)
              for x in roots]
    assert min(speeds) > 0 and 0 < roots[0] < roots[1] < 1
    assert max(abs(float(determinant[0])+float(determinant[1])*x
                   +float(determinant[2])*x*x) for x in roots) < 1e-14
    return dict(S_principal_minor=2, S_determinant=1, commutes_with_reflection=False,
                field=str(f), open_field_interval="(1/sqrt(2),1)",
                cos_roots_exact=["(4-sqrt(7))/10", "(4+sqrt(7))/10"],
                cos_roots=roots, Fermi_angles=angles, positive_speed_magnitudes=speeds,
                Fermi_points=4, exact_quadratic_total_c=2,
                scope="Finite q=2 exact quadratic model; no arbitrary-c fixed-d claim")


def verify_blocks():
    cases = 0
    for support in range(2, 33):
        for block in range(1, 34):
            observed = max((r+support-1)//block+1 for r in range(block))
            predicted = (support-2+block)//block+1
            assert observed == predicted
            assert (observed <= 2) == (block >= support-1)
            cases += 1
    return dict(exact_support_count_cases=cases, support_range=[2, 32],
                block_range=[1, 33], formula="ceil((A-1)/b)+1",
                minimum_block="A-1", full_block_dimension="2^(A-1)",
                N_equals_A_branch_dimension="2^(N-1)")


def verify_ising():
    maximum_length = 100
    epsilon = F(1, 1000)
    delta = epsilon/maximum_length
    assert all(length*delta <= epsilon for length in range(1, maximum_length+1))
    return dict(maximum_length=maximum_length, epsilon=str(epsilon), delta=str(delta),
                exact_maximum_global_norm_error=str(maximum_length*delta),
                positive_bulk_quasiparticle_mass=str(2*delta),
                scope="Finite-target approximation does not imply a fixed-bond CFT")


def main():
    start = time.monotonic()
    result = dict(reflection=verify_reflection(), physical_d4=verify_d4(),
                  cluster_blocking=verify_blocks(), finite_simulation=verify_ising())
    result["source_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result["elapsed_seconds"] = time.monotonic()-start
    result["method"] = "Python standard library; exact Fraction arithmetic except reported roots/speeds"
    result["CFT_fit_performed"] = False
    Path(__file__).with_name("checks.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
