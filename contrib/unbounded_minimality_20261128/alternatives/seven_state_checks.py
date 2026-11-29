"""Independent exact audit of Team A's finite n=2 seven-state symbol.

Reconstructs a path-product resolvent by linear solves, projects literal
word operators on all four payload states, and certifies the chiral
quartic using rational rectangle arithmetic. No Team A module is imported.
No full microscopic CFT or arbitrary-n result is tested.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib
import json
import math
import time


def solve(matrix, rhs):
    size = len(rhs)
    m = [[F(x) for x in row]+[F(rhs[i])] for i, row in enumerate(matrix)]
    for col in range(size):
        row = next(row for row in range(col, size) if m[row][col])
        m[col], m[row] = m[row], m[col]
        pivot = m[col][col]
        m[col] = [x/pivot for x in m[col]]
        for row in range(size):
            if row == col:
                continue
            factor = m[row][col]
            m[row] = [x-factor*y for x, y in zip(m[row], m[col])]
    x = [row[-1] for row in m]
    assert all(sum(F(a)*b for a, b in zip(row, x)) == F(y)
               for row, y in zip(matrix, rhs))
    return x


def path_hopping():
    # n=2; retain the inactive endpoint at position 2.
    states = list(product(range(3), repeat=2))
    generator = [[F(4 if p == q else -int(
        (p[0] == q[0] and abs(p[1]-q[1]) == 1)
        or (p[1] == q[1] and abs(p[0]-q[0]) == 1)))
                  for q in states] for p in states]
    source = [F(p == (2, 0)) for p in states]
    x = solve(generator, source)
    left = [[value*F(p[0] == a) for p, value in zip(states, x)] for a in range(2)]
    right = [[value*F(p[1] == b) for p, value in zip(states, x)] for b in range(2)]
    resolvent_right = [solve(generator, v) for v in right]
    t = [[-2*sum(a*b for a, b in zip(u, v)) for v in resolvent_right] for u in left]
    return t


def determinant(m):
    return m[0][0]*m[1][1]-m[0][1]*m[1][0]


def gram_data(t):
    s = [[(t[i][j]+t[j][i])/2 for j in range(2)] for i in range(2)]
    a = (t[0][1]-t[1][0])/2
    ds, dt = determinant(s), determinant(t)
    assert a == F(1, 128)
    assert ds < 0 and ds+a*a == dt < 0
    rho = a*a/(-ds)
    center, radius = F(1, 5), F(2, 3)
    x0 = (1-rho)*center
    eps2 = 4*(rho+(1-rho)*(radius*radius-rho*center*center))
    trace = s[0][0]+s[1][1]
    discriminant = trace*trace-4*ds
    assert trace < 0 and x0 > 0 and eps2*discriminant > 4*trace*trace
    # Exact matching of determinant coefficients, highest power first.
    lhs = [4*ds*(1-rho), -8*ds*x0,
           -ds*(eps2-4*x0*x0-4*rho)]
    c = -4*dt
    rhs = [-c, 2*c*center, c*(radius*radius-center*center)]
    assert lhs == rhs
    return dict(t=t, s=s, a=a, ds=ds, dt=dt, rho=rho, center=center,
                radius=radius, x0=x0, eps2=eps2, c=c)


def poly_eval(p, q):
    value = F(0)
    for x in p:
        value = value*q+x
    return value


def plus(a, b):
    return (a[0]+b[0], a[1]+b[1])


def minus(a, b):
    return (a[0]-b[1], a[1]-b[0])


def times(a, b):
    v = [x*y for x in a for y in b]
    return (min(v), max(v))


def square(a):
    lo, hi = a
    return (F(0) if lo <= 0 <= hi else min(lo*lo, hi*hi), max(lo*lo, hi*hi))


def divide_positive(a, b):
    assert b[0] > 0
    return times(a, (1/b[1], 1/b[0]))


def unit_circle_rectangle(qbox):
    q2 = square(qbox)
    den = plus((F(1), F(1)), q2)
    real = divide_positive(minus((F(1), F(1)), q2), den)
    imag = divide_positive(times((F(2), F(2)), qbox), den)
    return real, imag


def complex_multiply_rect(z, w):
    return (minus(times(z[0], w[0]), times(z[1], w[1])),
            plus(times(z[0], w[1]), times(z[1], w[0])))


def certify_chiral(data):
    c, a, m, r = (data[k] for k in ("c", "a", "center", "radius"))
    delta = F(1, 10000)
    # Directly expand C[r²-(cos k-m)²]-4 a delta sin k-delta²,
    # using cos k=(1-q²)/(1+q²), sin k=2q/(1+q²).
    p = [c*(r*r-(1+m)**2)-delta*delta, -8*a*delta,
         2*c*(r*r+1-m*m)-2*delta*delta, -8*a*delta,
         c*(r*r-(1-m)**2)-delta*delta]
    assert p[0] != 0
    brackets = [(-F(2), -F(1)), (-F(1, 2), F(0)),
                (F(0), F(1, 2)), (F(1), F(2))]
    for i, (lo, hi) in enumerate(brackets):
        assert poly_eval(p, lo)*poly_eval(p, hi) < 0
        for _ in range(42):
            middle = (lo+hi)/2
            if poly_eval(p, lo)*poly_eval(p, middle) < 0:
                hi = middle
            else:
                lo = middle
        assert poly_eval(p, lo)*poly_eval(p, hi) < 0
        brackets[i] = lo, hi
    zboxes = [unit_circle_rectangle(box) for box in brackets]
    pairs = [(i, j) for i in range(4) for j in range(i, 4)]
    product_boxes = [complex_multiply_rect(zboxes[i], zboxes[j]) for i, j in pairs]
    squared_distances = []
    for i in range(10):
        for j in range(i):
            dr = minus(product_boxes[i][0], product_boxes[j][0])
            di = minus(product_boxes[i][1], product_boxes[j][1])
            bound = square(dr)[0]+square(di)[0]
            assert bound > F(1, 16)
            squared_distances.append(bound)
    return dict(delta=str(delta), antisymmetric_carrier_entry=str(a),
                rational_quartic=[str(x) for x in p],
                rational_half_angle_brackets=[[str(x) for x in box] for box in brackets],
                exact_four_simple_roots=True, exact_all_ten_pair_products_separate=True,
                pair_product_comparisons=len(squared_distances),
                certified_min_pair_chord_lower_bound="1/4",
                diagnostic_min_rectangular_chord_bound=math.sqrt(float(min(squared_distances))),
                approximate_root_angles=[2*math.atan(float((a+b)/2)) for a, b in brackets],
                pair_center_derivative_difference=str(8*a/(c*r)),
                method="Exact rational rectangle propagation; no imported candidate code")


def word_profiles():
    # Full n=2 vacuum code. W at j=0,1,2 with probabilities 1/4,1/2,1/4.
    probabilities = [F(1, 4), F(1, 2), F(1, 4)]
    basis = list(product((0, 1), repeat=2))
    word_to_payload = {}
    for bi, bits in enumerate(basis):
        for clock in range(3):
            word = tuple(["L"+str(x) for x in bits[:clock]]+["W"]
                         +["R"+str(x) for x in bits[clock:]])
            word_to_payload[word] = bi, clock
    matrices = {key: [[F(0) for _ in range(4)] for _ in range(4)]
                for key in ("N", "NL", "oriented_swap")}
    for word, (col, clock) in word_to_payload.items():
        matrices["N"][col][col] += probabilities[clock]*sum(s in ("L1", "R1") for s in word)
        matrices["NL"][col][col] += probabilities[clock]*word.count("L1")
        for pos in range(2):
            for side in ("L", "R"):
                if word[pos:pos+2] == (side+"0", side+"1"):
                    target = word[:pos]+(side+"1", side+"0")+word[pos+2:]
                    row, other_clock = word_to_payload[target]
                    assert other_clock == clock
                    matrices["oriented_swap"][row][col] += probabilities[clock]
    expected_n = [[F((i == j)*sum(basis[i])) for j in range(4)] for i in range(4)]
    expected_l = [[F(i == j)*(F(3, 4)*basis[i][0]+F(1, 4)*basis[i][1])
                   for j in range(4)] for i in range(4)]
    expected_q = [[F(1, 2) if (i, j) == (2, 1) else F(0) for j in range(4)] for i in range(4)]
    assert matrices == dict(N=expected_n, NL=expected_l, oriented_swap=expected_q)
    return dict(physical_words=len(word_to_payload), full_payload_dimension=4,
                projected_number_diagonal=[str(matrices["N"][i][i]) for i in range(4)],
                projected_left_diagonal=[str(matrices["NL"][i][i]) for i in range(4)],
                projected_oriented_swap="(1/2) |10><01|",
                all_four_Fock_states_exact=True,
                physical_controls="diag(mu+3 eta/4,mu+eta/4); upper offdiag kappa/2",
                full_Hermitian_2x2_controllability=True)


def local_contexts():
    letters = ("L0", "L1", "R0", "R1", "W", "A", "B")
    heads = ("W", "A", "B")
    charge = dict(L0=0, L1=2, R0=0, R1=2, W=0, A=-1, B=1)
    transitions = [((h, "R"+str(b)), ("L"+str(b), h))
                   for h in heads for b in (0, 1)]
    transitions += [(('W', 'W'), ('B', 'A')), (('W', 'W'), ('A', 'B')),
                    (('A', 'R1'), ('B', 'R0')),
                    (('L0', 'L1'), ('L1', 'L0')), (('R0', 'R1'), ('R1', 'R0'))]
    transitions += [(b, a) for a, b in transitions]
    count = 0
    for inp, out in transitions:
        assert sum(charge[x] for x in inp) == sum(charge[x] for x in out)
        assert sum(x in heads for x in inp) == sum(x in heads for x in out)
        for l, r in product(letters, repeat=2):
            before, after = (l,)+inp+(r,), (l,)+out+(r,)
            for p in range(3):
                lr = lambda w: w[p].startswith("L") and w[p+1].startswith("R")
                bd = lambda w: not w[p].startswith("L") and not w[p+1].startswith("R")
                assert lr(before) == lr(after) and bd(before) == bd(after)
            count += 1
    return dict(directed_transitions=len(transitions), exact_contexts=count,
                conserved="Every LR indicator, every B_i, total head count, total charge")


def main():
    started = time.monotonic()
    t = path_hopping()
    data = gram_data(t)
    result = dict(exact_T=[[str(x) for x in row] for row in t],
                  exact_detS=str(data["ds"]), exact_detT=str(data["dt"]),
                  exact_rho_squared=str(data["rho"]), exact_x0=str(data["x0"]),
                  exact_epsilon_squared=str(data["eps2"]),
                  nonchiral_root_cosines=["-7/15", "13/15"],
                  literal_background_projection=word_profiles(),
                  local_context_audit=local_contexts(), chiral=certify_chiral(data))
    source = Path(__file__).resolve().parent/"inputs"/"team_a_exact_seed7_snapshot.json"
    # Source artifact comparison is secondary: the calculations above use no imports/data from A.
    candidate = json.loads(source.read_text())
    assert result["exact_T"] == candidate["T"]
    assert result["chiral"]["rational_quartic"] == candidate["chiral_certificate"]["quartic_descending"]
    result["compared_candidate_artifact"] = "inputs/team_a_exact_seed7_snapshot.json"
    result["original_candidate_artifact"] = "contrib/unbounded_smaller_d_20261128/compression_rules/exact_seed7.json"
    result["candidate_artifact_sha256"] = hashlib.sha256(source.read_bytes()).hexdigest()
    result["source_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result["elapsed_seconds"] = time.monotonic()-started
    result["scope"] = "Finite n=2 leading coefficient and background projection; not all-n or a microscopic CFT"
    Path(__file__).with_name("seven_state_checks.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
