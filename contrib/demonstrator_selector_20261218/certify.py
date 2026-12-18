"""Exact Sylvester tests over the Eisenstein integers. Standard library only.

python3 certify.py           Prove the local bounds.
python3 certify.py --cross   Also compare with the original numerical builders.
"""
import itertools
import sys
from fractions import Fraction as F
from pathlib import Path

# (a,b) represents a+b*w, w^2+w+1=0. All arithmetic uses Python integers.
def mul(x, y):
    a, b = x
    c, d = y
    return (a*c - b*d, a*d + b*c - b*d)


def adj(x):
    a, b = x
    return a-b, -b


def components(A):
    """Split by actual nonzero graph, with no symmetry assumptions."""
    unseen = set(range(len(A)))
    while unseen:
        block = [unseen.pop()]
        for i in block:
            new = {j for j in unseen if A[i][j] != (0, 0)}
            unseen -= new
            block.extend(sorted(new))
        yield [[A[i][j] for j in block] for i in block]


def sylvester(matrix):
    """Fraction-free Schur complements. Diagonals tested are leading minors."""
    n = len(matrix)
    a = [row[:] for row in matrix]
    assert all(a[i][j] == adj(a[j][i]) for i in range(n) for j in range(n))
    prev = 1
    for k in range(n):
        pivot, b = a[k][k]
        assert not b and pivot > 0, (k, pivot, b)
        for i in range(k+1, n):
            for j in range(i, n):
                u, v = mul(adj(a[k][i]), a[k][j])
                x, y = a[i][j]
                x, rx = divmod(pivot*x-u, prev)
                y, ry = divmod(pivot*y-v, prev)
                assert rx == ry == 0
                a[i][j] = x, y
        prev = pivot


def assemble(d, kind, k, lam, bound):
    """Construct 30000 S (A-bound I) S directly from words.

    P ports first, active partners next, then logical registers.
    For d=10 each end has a separate partner, even if k=1.
    For d=13 the two ends share y if k=1. Ignore idle partners.
    """
    left = kind == 'left'
    if left:
        kind = 'half'  # reflected order, check on x1
    q = 2 if d == 10 else 3
    ends = {'run': 2, 'half': 1, 'bare': 0}[kind]
    partners = ends if d == 10 else min(k, ends)
    dims = [q]*(k+partners) + [2**(q-1)]*ends
    words = list(itertools.product(*map(range, dims)))
    index = {w: i for i, w in enumerate(words)}
    n = len(words)
    A = [[(0, 0)]*n for _ in range(n)]
    scale2 = []
    for w in words:
        s = 1
        for c in w[k+partners:]:
            for a, den in enumerate((2, 6)[:q-1], 1):
                if c & (1 << (q-1-a)):
                    s *= den
        scale2.append(s)

    def put(i, j, coeff, phase=0):
        # 'coeff' already includes the two congruence factors.
        t = F(30000)*coeff
        assert t.denominator == 1
        a, b = A[i][j]
        u, v = ((1, 0), (0, 1), (-1, -1))[phase % 3]
        A[i][j] = a+u*t.numerator, b+v*t.numerator

    for i, w in enumerate(words):
        s = scale2[i]
        put(i, i, -bound*s)
        for h in range(k-1):
            weight = lam[h] if isinstance(lam, tuple) else lam
            x, z = w[h:h+2]
            if d == 10:
                diag, hop = (1 if x != z else -1), 2
            else:
                diag, hop = (2 if x == z else -1), 1
            put(i, i, weight*diag*s)
            if x != z and min(x, z) == 0:
                j = index[w[:h] + (z, x) + w[h+2:]]
                put(i, j, weight*hop*s)

        for end in range(ends):
            p = 0 if end == 0 else k-1
            yidx = k + min(end, partners-1)
            cidx = k + partners + end
            x, y, c = w[p], w[yidx], w[cidx]
            ph = int(d == 13 and end == 0 and not left)  # first check is H_R

            if x == y:
                # Neutral projector 1-|Phi><Phi| within x=y.
                put(i, i, s)
                for z in range(q):
                    v = list(w)
                    v[p] = v[yidx] = z
                    put(i, index[tuple(v)], -F(s, q), ph*(x-z))
                continue

            cost = F(4, 5) if (x, y) == (0, 2) else F(1)
            put(i, i, cost*s)
            if min(x, y) != 0:
                continue
            a = max(x, y)
            bit = 1 << (q-1-a)
            create = (y == 0)
            if bool(c & bit) == create:
                continue
            vec, den = ((1, -1, 0), 2) if a == 1 else ((1, 1, -2), 6)
            # The check flips one occupation. S_i S_j/sqrt(den)
            # equals the squared scale of the state with smaller occupation.
            sign = (1 if create else -1) * (-1 if d == 10 else 1)
            for z in range(q):
                v = list(w)
                v[p] = v[yidx] = z
                v[cidx] ^= bit
                j = index[tuple(v)]
                assert max(s, scale2[j]) == den*min(s, scale2[j])
                coeff = F(3, 5)*sign*vec[z]*min(s, scale2[j])
                put(j, i, coeff, ph*z)
                put(i, j, coeff, -ph*z)
    return A, scale2, words


# Each tuple means A > bound times the identity at the indicated endpoint.
TESTS = [
    (10, 'run', 1, '0', '.228'),
    (10, 'half', 2, '.075', '-.04'),
    (10, 'half', 2, '.15', '-.0855'),
    (10, 'run', 3, '.15', '-.1473'),
    (13, 'run', 1, '0', '.461'),
    (13, 'half', 2, '.1', '-.052'),
    (13, 'left', 2, '.1', '-.061'),
    (13, 'left', 2, '.2', '-.201'),
    (13, 'half', 2, '.2', '-.174'),
    (13, 'half', 3, ('.16', '.04'), '-.169'),
    (13, 'left', 3, ('.16', '.04'), '-.183'),
    (13, 'half', 3, ('.2', '.1'), '-.313'),
    (13, 'left', 3, ('.2', '.1'), '-.326'),
    (13, 'bare', 3, '1', '-3.5'),
]


def cross(d, kind, k, lam, bound, A, scale2, words):
    """Non-proof sanity check against the existing operators after permutation."""
    import numpy as np
    parent = Path(__file__).resolve().parent.parent
    for path in ('routeA_demonstrator', 'routeA_demonstrator_n2'):
        sys.path.insert(0, str(parent / path))
    import selector, selector2, cell, cell2, effective2

    w = np.exp(2j*np.pi/3)
    B = np.array([[x+y*w for x,y in row] for row in A])
    B /= 30000*np.sqrt(np.outer(scale2, scale2))
    B += float(bound)*np.eye(len(A))
    if d == 10:
        full = selector.run_operator(k, float(lam), 1, 1, .6, 2, -1)
        if kind == 'half':
            full -= cell.perm_op(np.kron(cell.h_pair(1,1,.6), np.eye(8)),
                                 6, [3,4,5,0,1,2])
            perm = [(s, c, a, b, 0, 0) for a,b,s,c in words]
        else:
            perm = [(v[k], v[k+2], *v[:k], v[k+1], v[k+3]) for v in words]
        idx = np.ravel_multi_index(np.array(perm).T, (2,)*(4+k))
        ref = full[np.ix_(idx, idx)]
    elif k == 3 and kind in ('half', 'left'):
        # Active variables in word order are x1,x2,x3,y1,B.
        par = effective2.DEFAULT
        side = 'L' if kind == 'left' else 'R'
        chk = cell2.h_pair(side, par['DN'], par['DC'], par['kap'],
                           par['sg'], par['DCd'])
        # Construct in x1,y1,B,x2,x3 then permute.
        V = cell2.port_V()
        ref0 = np.kron(chk, np.eye(9))
        ref0 += float(lam[0])*np.kron(np.einsum(
            'acbd,ef->aecbfd', V.reshape(3,3,3,3), np.eye(12)
        ).reshape(108,108), np.eye(3))
        ref0 += float(lam[1])*np.kron(np.eye(36), V)
        idx = np.ravel_multi_index(
            np.array([(x,y,b,z,t) for x,z,t,y,b in words]).T, (3,3,4,3,3))
        ref = ref0[np.ix_(idx, idx)]
    elif kind == 'bare':
        V = cell2.port_V()
        ref = np.kron(V, np.eye(3)) + np.kron(np.eye(3), V)
    else:
        full = selector2.run_operator(k, float(lam), effective2.DEFAULT,
                                      with_right=(kind != 'half'), with_left=(kind != 'left'))
        if kind == 'left':
            perm = [(0, 3*z, 3*x+y, c) for x,z,y,c in words]
        elif kind == 'half':
            perm = [(c, 3*x+y, 3*z, 0) for x,z,y,c in words]
        else:
            perm = [(l, 3*x+y, r) for x,y,l,r in words]
        idx = np.ravel_multi_index(np.array(perm).T, (4,)+(9,)*k+(4,))
        ref = full[idx, :][:, idx].toarray()
    error = np.max(np.abs(B-ref))
    assert error < 1e-13, error
    print(f'   numerical minimum {np.linalg.eigvalsh(B)[0]:.12f}, builder error {error:.1e}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    for d, kind, k, lam, b in TESTS:
        args = d, kind, k, tuple(map(F, lam)) if isinstance(lam, tuple) else F(lam), F(b)
        matrices = assemble(*args)
        A = matrices[0]
        assert all(x == adj(A[j][i]) for i, row in enumerate(A) for j, x in enumerate(row))
        for block in components(A):
            sylvester(block)
        print(f'PASS d={d}, {kind} k={k}, lambda={lam}, bound={b}, size={len(matrices[0])}')
        if '--cross' in sys.argv:
            cross(*args, *matrices)
