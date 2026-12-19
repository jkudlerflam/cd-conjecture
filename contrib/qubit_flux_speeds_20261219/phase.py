"""Two measured fluxes. Exact phase maximum and reflected-metric deficit."""
from collections import defaultdict
from itertools import permutations
import json
from speed import HERE, N, combine, constant, pos, join, bracket


def phase_det(U, V, M, R, b):
    """Determinant in increasing powers of cos(theta) of a 4 by 4 Hermitian test."""
    plus = combine(M, N, R, N)
    minus = combine(M, N, R, -N)
    P = [[{0: 2*b*x} for x in U[i]]+
         [{0: plus[i][j], 1: minus[i][j]} for j in range(2)] for i in range(2)]
    P += [[{0: plus[j][i], -1: minus[j][i]} for j in range(2)]+
          [{0: 2*b*x} for x in V[i]] for i in range(2)]
    out = defaultdict(int)
    for perm in permutations(range(4)):
        term = {0: (-1)**sum(i > j for h, i in enumerate(perm) for j in perm[h+1:])}
        for row, col in enumerate(perm):
            q = defaultdict(int)
            for s, a in term.items():
                for r, v in P[row][col].items():
                    q[s+r] += a*v
            term = q
        for s, a in term.items():
            out[s] += a
    assert out[-2] == out[2] and out[-1] == out[1]
    return out[0]-2*out[2], 2*out[1], 4*out[2]


def phase_ok(U, V, M, R, b):
    if not pos(join([[b*x for x in row] for row in U],
                    [[b*x for x in row] for row in V], M, N)):
        return False
    c, d, f = phase_det(U, V, M, R, b)
    assert c+d+f > 0 and c-d+f != 0
    if c-d+f < 0:
        return False
    if abs(d) < 2*f:
        assert 4*c*f-d*d != 0
        return 4*c*f-d*d > 0
    return True


def direct_ok(A, U, B, V, b):
    return all(pos(constant(combine(X, b, Y, -N))) for X, Y in ((A, U), (B, V)))


def defect(data):
    A, U, B, W, D, V, E, T, _, _ = data
    def bad(d):
        return not all(pos(constant(combine(G, N+d, X, s*N)))
                       for G, X in [(A, B), (U, W), (D, E), (V, T)] for s in [-1, 1])
    return bracket(bad, hi=3*N)+1


def report(data):
    A, U, _, _, B, V, _, _, M, R = data
    f = bracket(lambda b: not phase_ok(U, V, M, R, b))+1
    d = bracket(lambda b: not direct_ok(A, U, B, V, b))+1
    return f, d, max(f, d), defect(data)


if __name__ == "__main__":
    print("denominator", N, "all upper grid endpoints")
    print("strip set | phase direct combined reflected_deficit")
    for label, data in json.loads((HERE/"inputs.json").read_text()).items():
        print(label, *report(data))
    # Strictly interior maximizer despite smaller real-axis flux norms
    I = [[10, 0], [0, 10]]
    J = [[0, 10], [-10, 0]]
    assert phase_ok(I, I, I, J, 15*N//10)
    assert not phase_ok(I, I, I, J, 14*N//10)
