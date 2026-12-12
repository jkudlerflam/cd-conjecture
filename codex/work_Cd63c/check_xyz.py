"""Random and special XYZ doublings by direct spin diagonalization.

For even sizes use the positive ground sector of the staggered bond.
Translation, reflection and global spin flip reduce the 24-site matrix.
Odd sizes keep the original signs and all momenta. No Bethe input.
"""
import argparse
import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh

K = 550*np.pi


def parity(x):
    y = x.copy()
    for shift in (16, 8, 4, 2, 1):
        y ^= y >> shift
    return y & 1


def orbit(x, n, size=False):
    # Minimum word under cyclic shifts, bit reversal and complementation.
    mask = (1 << n)-1
    y = np.zeros_like(x)
    for j in range(n):
        y = (y << 1) | ((x >> j) & 1)
    m = x.copy()
    if size:
        stabilizer = np.zeros_like(x)
    for w in (x, y):
        for _ in range(n):
            if size:
                stabilizer += (w == x)
                stabilizer += ((mask ^ w) == x)
            np.minimum(m, w, out=m)
            np.minimum(m, mask ^ w, out=m)
            w = ((w << 1) & mask) | (w >> (n-1))
    if size:
        assert np.array_equal(x, m)
        return 4*n//stabilizer
    return m


def even_basis(n):
    cap = 1 << (n-1)  # most significant bit zero by complementation
    parts = []
    for start in range(0, cap, 1 << 17):
        x = np.arange(start, min(start+(1 << 17), cap), dtype=np.int32)
        x = x[parity(x) == (n//2) % 2]
        parts.append(x[orbit(x, n) == x])
    words = np.concatenate(parts)
    sizes = orbit(words, n, True)
    assert int(sizes.sum()) == cap
    return words, sizes


def matrices(n, full=False):
    if full:
        x = np.arange(1 << n, dtype=np.int32)
        sizes = np.ones(x.size)
    elif n % 2:
        # X^N exchanges parity sectors on odd rings.
        x = np.arange(1 << n, dtype=np.int32)
        x = x[parity(x) == 0]
        sizes = np.ones(x.size)
    else:
        x, sizes = even_basis(n)
    dim = x.size
    zz = np.zeros(dim)
    cols, coeffs = [], []
    for j in range(n):
        k = (j+1) % n
        s = 1-2*(((x >> j) ^ (x >> k)) & 1)
        zz += s
        y = x ^ (1 << j) ^ (1 << k)
        if not full and not n % 2:
            y = orbit(y, n)
        idx = np.searchsorted(x, y)
        assert np.array_equal(x[idx], y)
        cols.append(idx.astype(np.int32))
        coeffs.append(s)
    row = np.tile(np.arange(dim, dtype=np.int32), n)
    col = np.concatenate(cols)
    v = np.sqrt(sizes[row]/sizes[col])
    def build(w):
        mat = csr_matrix((w, (row, col)), shape=(dim, dim))
        assert np.max(np.abs((mat-mat.T).data), initial=0.) < 1.e-11
        return mat
    return build(v), build(-v*np.concatenate(coeffs)), diags(zz, format='csr')


def energy(n, mats, j, rng, full=False):
    if not n % 2 and not full:
        a, b, c = sorted(np.abs(j), reverse=True)
        j = (-a, -b, c*np.sign(np.prod(j)))
    H = sum(t*m for t, m in zip(j, mats))
    if H.shape[0] <= 50:
        return np.linalg.eigvalsh(H.toarray())[0]
    w, v = eigsh(H, which='SA', k=1, v0=rng.standard_normal(H.shape[0]), tol=1.e-12)
    assert np.linalg.norm(H @ v[:, 0]-w[0]*v[:, 0]) < 1.e-8
    return w[0]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--max-L', type=int, default=12, choices=range(2,13))
    parser.add_argument('--samples', type=int, default=6)
    args = parser.parse_args()
    rng = np.random.default_rng(6303)
    starts = np.random.default_rng(12606)
    bonds = rng.uniform(-1, 1, (args.samples, 3))
    controls = [(1,1,1), (-1,-1,-1), (1,1,0), (1,0,0), (-1,-.7,-.25),
                (.63,1,-.41), (-1,.75,-.4)]
    cases = np.vstack([bonds, controls])
    peak = (-np.inf, None)
    count = 0
    for n in range(2, args.max_L+1):
        small = matrices(n)
        large = matrices(2*n)
        raw = matrices(n, True)
        vals = []
        for i, j in enumerate(cases):
            m = sum(sorted(np.abs(j))[1:])
            en = energy(n,small,j,starts)
            ref = energy(n,raw,j,starts,True)
            assert abs(ref-en) < 1.e-8*m, (n,j,en,ref)
            e2 = energy(2*n,large,j,starts)
            q = n*(e2-2*en)/m
            assert q <= K + 1.e-7
            if i == args.samples+1:
                assert abs(q) < 1.e-7
            if i == args.samples and n == 2:
                assert abs(q-4) < 1.e-9
            if i < args.samples and q > peak[0]:
                peak = q, (n,j)
            count += 1
            vals.append(q)
        print(f'L={n:2d}, dim(2L)={large[0].shape[0]:6d}, '
              f'max random {max(vals[:args.samples]): .9f}, '
              f'max control {max(vals[args.samples:]): .9f}', flush=True)
    print(count, 'doublings, random maximum', peak)


if __name__ == '__main__':
    main()
