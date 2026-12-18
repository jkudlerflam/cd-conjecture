"""Rational d=8 junction calculation, n=2. Run from any directory."""
import json
import sys
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isclose
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'd8_wall_band_20261204'))
from bond import BULK, DATA, HEADS, LETTERS, full_bond, wall_map  # noqa: E402

M, R = 4, 8
WORDS = list(product(DATA, repeat=4))
I = range(R)
VEC = range(16)


def tree():
    h = sp.diag(4, 4, 4, 4, 69, 68, 68, 68)
    for i in range(M - 1):
        h[i, i + 1] = h[i + 1, i] = -sp.Rational(1, 2)
        h[i+M, i+M+1] = h[i+M+1, i+M] = -1
    h[0, M] = h[M, 0] = -1
    k = sp.kronecker_product(h, sp.eye(R)) + sp.kronecker_product(sp.eye(R), h)
    a, d = (2*k).to_DM().inv_den()
    G = [[int(2*x) for x in row] for row in a.to_list()]
    d = int(d)
    if d < 0:
        G, d = [[-x for x in row] for row in G], -d
    assert k*sp.Matrix(G) == sp.eye(R*R)*d
    return G, d


def transitions():
    base = full_bond(0.5, 64, 0, 0, 4, termination=1)
    conv = full_bond(0.5, 64, 1, 0, 4, termination=1) - base
    pairs = list(product(LETTERS, repeat=2))
    table = {}
    for name, mat in [('2H', 2*base), ('V', conv)]:
        tr = defaultdict(list)
        for i, j in zip(*mat.nonzero()):
            assert int(mat[i, j]) == mat[i, j]
            tr[pairs[j]].append((pairs[i], int(mat[i, j])))
        table[name] = tr
    flanks, c = wall_map()
    port = -c.T @ c
    tr = defaultdict(list)
    for i, j in zip(*port.nonzero()):
        tr[flanks[j]].append((flanks[i], int(port[i, j])))
    for xy in flanks:
        tr[xy].append((xy, 2))
    table['junction'] = tr
    return table


def basis(table):
    by_tag, by_word = {}, {}
    moves = {label: defaultdict(list) for label in ['2H', 'V']}
    for tag in product(('A', 'B'), product(DATA, repeat=M-1)):
        s, tape = tag
        words = []
        for i in I:
            j = i % M
            sign = (-1)**(tape[:j].count('1') * int(s == 'A'))
            head = s if i < M else 'X'+s
            word = tape[:j] + (head,) + tape[j:]
            by_word[word] = (tag, i, sign)
            words.append((word, sign))
            padded = ('P',)+word+('P',)
            for label, adj in moves.items():
                for k in range(M+1):
                    for dst, coeff in table[label][padded[k:k+2]]:
                        nxt = (padded[:k]+dst+padded[k+2:])[1:-1]
                        adj[word].append((nxt, coeff))
        by_tag[tag] = words
    return by_tag, by_word, moves


def apply(moves, v):
    out = defaultdict(int)
    for (l, r), a in v.items():
        for x, b in moves[l]:
            out[x, r] += a*b
        for x, b in moves[r]:
            out[l, x] += a*b
    return {k: a for k, a in out.items() if a}


def solve(G, d, basis_data, v):
    """Return d K^{-1} v. Verify via literal, untransformed bond words."""
    by_tag, by_word, moves = basis_data
    grouped = defaultdict(list)
    for (l, r), a in v.items():
        t, i, sig = by_word[l]
        u, j, rho = by_word[r]
        grouped[t, u].append((R*i+j, sig*rho*a))
    out = {}
    for (t, u), rhs in grouped.items():
        for i, (l, sig) in enumerate(by_tag[t]):
            for j, (r, rho) in enumerate(by_tag[u]):
                c = sum(G[R*i+j][k]*b for k, b in rhs)
                if c:
                    out[l, r] = c*sig*rho
    assert apply(moves['2H'], out) == {k: 2*d*a for k, a in v.items()}
    return out


def source(junction, bits):
    out = defaultdict(int)
    for (s, t), c in junction['0', '0']:
        out[('0',)+bits[:2]+(s,), (t,)+bits[2:]+('0',)] += c
    out = {k: a for k, a in out.items() if a}
    assert len(out) == 2 and all(l[-1] in HEADS and r[0] in HEADS for l, r in out)
    return out


def middle(junction, psi):
    """All three incident ports. Project exterior cells on unchanged data."""
    out = defaultdict(int)
    for (l, r), a in psi.items():
        for (s, t), c in junction[l[-1], r[0]]:
            out[l[:-1]+(s,), (t,)+r[1:]] += c*a
        for (s, t), c in junction['0', l[0]]:
            if s == '0':
                out[(t,)+l[1:], r] += c*a
        for (s, t), c in junction[r[-1], '0']:
            if t == '0':
                out[l, r[:-1]+(s,)] += c*a
    return out


def gram(left, right, den):
    return [[Q(sum(a*y.get(k, 0) for k, a in x.items()), den) for y in right] for x in left]


def coefficients():
    G, d = tree()
    table = transitions()
    basis_data = basis(table)
    motion, junc = basis_data[2]['V'], table['junction']
    psi, a2, b2, a4, b4 = [], [], [], [], []
    for bits in WORDS:
        y = solve(G, d, basis_data, source(junc, bits))
        psi.append(y)
        a2.append(apply(motion, y))
        b2.append(solve(G, d, basis_data, a2[-1]))
        a4.append(apply(motion, b2[-1]))
        b4.append(solve(G, d, basis_data, a4[-1]))
    z = gram(psi, [middle(junc, v) for v in psi], d*d)
    h2, h4 = gram(a2, b2, -d**3), gram(a4, b4, -d**5)

    def base(i):
        return 2*int(i % M in (0, M-1)) - int(i in (0, R-1))

    scalar = first = last = Q()
    for i, j in product(I, repeat=2):
        w = Q(G[R*i+j][R*(R-1)], d)**2
        scalar += (base(i)+base(j))*w
        last += 2*w*(i % M != M-1)
        first += 2*w*(j % M != 0)
    for i, j in product(VEC, repeat=2):
        e = scalar + int(WORDS[i][1])*last + int(WORDS[i][2])*first
        assert z[i][j] == (e if i == j else 0)
        assert h2[i][j] == h2[j][i] and h4[i][j] == h4[j][i]
    one = [8, 4, 2, 1]
    T = [[h2[i][j] for j in one[2:]] for i in one[:2]]
    scale = abs(T[0][0])
    archive = json.loads((HERE.parent / 'd8_rg_matching_20261211' / 'numerics'
                          / 'model_n2.json').read_text())
    assert isclose(float(scale), archive['abs_T00_physical_units_of_t12'], rel_tol=1e-14)
    for i, j in product(range(2), repeat=2):
        assert isclose(float(T[i][j]/scale), archive['T_over_absT00'][i][j], rel_tol=1e-14)
    for i, j in product(VEC, repeat=2):
        assert isclose(float(h4[i][j]/scale), archive['H4_over_absT00'][i][j], rel_tol=1e-14)
    h = [[(h4[i][j] - h4[0][0]*(i == j))/scale for j in one] for i in one]
    # N-particle kinetic cost and relative norm per two-cell interaction.
    assert max(sum(abs(T[i][j])+abs(T[j][i]) for j in range(2))
               for i in range(2)) < Q('2.04')*scale
    assert max(sum(abs(h4[i][j]-h4[0][0]*(i == j)) for j in VEC)
               for i in VEC) < 458000*scale
    assert h4[0][0] and all(h4[0][j] == 0 for j in range(1, 16))
    assert last > first > 339900000000*scale
    assert first/scale*Q('2e-4')**3 - 916000*Q('2e-4')**2 - Q('2.04') > Q('0.64')
    return T, h, first, last, scalar, scale


def symbol(T, H, first, last, scale, t, p=5, tune='fixed'):
    t = Q(t)
    a = [[T[i][j]/scale+t**2*H[i][2+j] for j in range(2)] for i in range(2)]
    b = [[t**2*(H[i][j]+H[i+2][j+2]) for j in range(2)] for i in range(2)]
    u = Q(1, 10**6)
    chi = u*Q(101, 100)
    b[0][0] += t**(p-2)*first/scale
    b[1][1] += t**(p-2)*last/scale
    if tune == 'center':
        u -= (b[0][0]+b[1][1])/2
    elif tune == 'orb1':
        u -= b[1][1]
    else:
        assert tune == 'fixed'
    b[0][0] += u
    b[1][1] += u
    return a, b, chi


def determinant(a, b, chi, z=0):
    x = sp.Symbol('x')
    d, c, s = 1+x*x, 1-x*x, 2*x

    def real(i, j):
        return (b[i][j]+(z if i == j else 0))*d + (a[i][j]+a[j][i])*c
    imag = chi*d + (a[0][1]-a[1][0])*s
    f = sp.Poly(real(0, 0)*real(1, 1)-real(0, 1)**2-imag**2, x)
    return f


def count(a, b, chi):
    f = determinant(a, b, chi)
    assert f.degree() == 4 and f.gcd(f.diff()).degree() == 0
    return f.count_roots(-sp.oo, sp.oo)


def all_fields(a, b, chi):
    z, x = sp.symbols('z x')
    f = determinant(a, b, chi, z)
    critical = sp.Poly(sp.discriminant(f.as_expr(), x)*f.LC(), z)
    primitive = critical.clear_denoms(convert=True)[1].primitive()[1]
    assert primitive.degree() == 10
    iv = [p for p, mult in sp.intervals(primitive, eps=sp.Rational(1, 10**28), strict=True)]
    assert all(u[1] < v[0] for u, v in zip(iv, iv[1:]))
    samples = ([iv[0][0]-1] + [(u[1]+v[0])/2 for u, v in zip(iv, iv[1:])]
               + [iv[-1][1]+1])
    return [int(sp.Poly(f.as_expr().subs(z, shift), x).count_roots(-sp.oo, sp.oo))
            for shift in samples]


def main():
    T, H, first, last, scalar, scale = coefficients()
    for name, q in [('scale', scale), ('scalar', scalar), ('first', first),
                    ('last', last), ('pin ratio', first/last)]:
        print(f'{name:10} {float(q):.13g}')
    print('t        fixed   center   orb1   balanced+center   p7+center')
    for t in ['0', '1e-7', '1e-6', '2e-6', '3e-6', '4e-6', '5e-6', '1e-5',
              '2e-5', '4e-5', '8e-5', '1e-4', '1.5e-4', '2e-4', '3e-4']:
        results = []
        for p, tune, ell in [(5, 'fixed', last), (5, 'center', last), (5, 'orb1', last),
                             (5, 'center', first), (7, 'center', last)]:
            results.append(int(count(*symbol(T, H, first, ell, scale, t, p, tune))))
        print(f'{t:8}', ' '.join(f'{v:7}' for v in results))
    for t in ['4e-5', '8e-5', '1e-4', '2e-4']:
        counts = all_fields(*symbol(T, H, first, last, scale, t))
        assert counts == ([0, 2, 2, 4, 4, 2, 0] if t in ['4e-5', '8e-5']
                          else [0, 2, 2, 0, 2, 2, 0])
        print('field scan', t, counts)


if __name__ == '__main__':
    main()
