"""Integer certificate. NumPy proposes candidates only, all tests use Python integers."""
from math import lcm
import numpy as np
from six import read_moves, direct, channels
from local import check

REFLECTIONS = ((0, 0, 1, 2, -2), (-2, 2, 2, -1, -1), (2, 0, -1, 2, -1))
D = 10**32
BD = 10**12
LC = 27720
REAL = tuple((i, j) for i in range(25) for j in range(i, 25))
IMAG = tuple((i, j) for i, j in REAL if i < j)


def basis():
    """Columns of the product of three Householder reflections."""
    u = [[int(i == j) for j in range(5)] for i in range(5)]
    den = 1
    for v in reversed(REFLECTIONS):
        d = sum(t*t for t in v)
        den *= d
        for x in u:
            a = 2*sum(t*z for t, z in zip(x, v))
            x[:] = [d*t-a*z for t, z in zip(x, v)]
    for i, x in enumerate(u):
        for j, y in enumerate(u):
            assert sum(t*z for t, z in zip(x, y)) == (den**2 if i == j else 0)
    return u, den


def target():
    (_, _, a, b, w), den = basis()
    x = [s*t for s in a for t in b]
    y = [b[i]*w[j]+w[i]*a[j] for i in range(5) for j in range(5)]
    return [x[i]*x[j]+y[i]*y[j] for i, j in REAL], den**4


def matrices(a, rows, charges):
    """Return positive Gram in units 1/(LC*D^2) and both Jacobians in 1/(LC*D)."""
    gram = dict.fromkeys(REAL, 0)
    jr = {k: [0]*len(a) for k in REAL}
    ji = {k: [0]*len(a) for k in IMAG}
    for s, terms in rows.items():
        t, r = divmod(LC, charges[s])
        assert not r
        for i, p in terms:
            for j, q in terms:
                if i > j:
                    continue
                k = i, j
                gram[k] += t*a[p]*a[q]
                jr[k][p] -= t*a[q]
                jr[k][q] -= t*a[p]
                if i < j:
                    ji[k][p] += t*a[q]
                    ji[k][q] -= t*a[p]
    for (j, x, y), pairs in direct():
        for k in REAL:
            jr[k].append(LC*D if k in pairs else 0)
        if x < y:
            for k in IMAG:
                ji[k].append(LC*D if k in pairs else 0)
    return list(gram.values()), list(jr.values()), list(ji.values())


def error(gram, jr, f):
    tar, td = target()
    den = lcm(LC*D*D, td)
    e = [(t*(den//td)+(g-sum(r*z for r, z in zip(row[-len(f):], f)))
          *(den//(LC*D*D))) for t, g, row in zip(tar, gram, jr)]
    return e, den


def numeric(j):
    return np.asarray(j, dtype=float)/(LC*D)


def guess_inverse(j):
    return np.rint(BD*np.linalg.pinv(numeric(j))).astype(np.int64).tolist()


def check_inverse(j, b):
    n = len(j)
    assert len(b) == len(j[0]) and all(len(r) == n for r in b)
    norm = max(sum(map(abs, r)) for r in b)
    gap = 0
    for k, row in enumerate(j):
        r = [0]*n
        r[k] = -LC*D*BD
        for z, col in zip(row, b):
            if z:
                r = [x+z*y for x, y in zip(r, col)]
        gap = max(gap, sum(map(abs, r)))
    print('rows', n, 'variables', len(b), 'norm ceiling', (norm+BD-1)//BD,
          'inverse error x 10^9 ceiling', (gap*10**9+LC*D*BD-1)//(LC*D*BD))
    assert norm <= 10000*BD and 8*gap <= LC*D*BD


def certificate():
    moves, nums = read_moves()
    assert len(moves) == len(nums) == 217
    charges = check(moves)
    rows = channels(moves)
    a = [p*(D//10**16) for p in nums]
    gram, jr, ji = matrices(a, rows, charges)
    e, den = error(gram, jr, [0]*113)
    f = [round(x*D) for x in np.linalg.lstsq(
        numeric(jr)[:, len(a):], np.asarray(e, dtype=float)/den, rcond=None)[0].tolist()]
    br, bi = guess_inverse(jr), guess_inverse(ji)
    # Improve the rational proposal once, then certify it from scratch.
    e, den = error(gram, jr, f)
    center = [x+(D*sum(z*r for z, r in zip(col, e)))//(BD*den)
              for x, col in zip(a+f, br)]
    a, f = center[:len(nums)], center[len(nums):]
    gram, jr, ji = matrices(a, rows, charges)
    e, den = error(gram, jr, f)
    residual = max(map(abs, e))
    print('residual x 10^24 ceiling', (10**24*residual+den-1)//den)
    assert 10**17*residual <= den
    check_inverse(jr, br)
    check_inverse(ji, bi)
    return moves, rows, charges, center, br, bi


if __name__ == '__main__':
    certificate()
