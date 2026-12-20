"""Direct column tests of the two penalty reductions, using the physical terms."""
from collections import defaultdict
from itertools import product

from model import ABC, BITS, np, terms, words

G, ETA, NU = 0.041, 0.026, 0.37
WALL = "00CCC11"


def first(w):
    t = w+w[:4]
    return all(t[i:i+5] == "00CCC" for i in range(len(w))
               if t[i+2:i+5] == "CCC") and all(
        t[i:i+5] == "CCC11" for i in range(len(w)) if t[i:i+3] == "CCC")


def allowed(w):
    return first(w) and "C00CCC" not in w+w[:5]


def table(x):
    out = {k: {s: [] for s in words(5)} for k in [0, 1, 2, 3, 4, 6, "beta"]}
    for k, record in out.items():
        for (src, dst), a in terms(x, G, ETA, NU, 1., 4., k).items():
            if a:
                for tail in words(5-len(src)):
                    record[src+tail].append((dst+tail, a))
    return out


def column(T, k, w):
    values = defaultdict(complex)
    for i in range(len(w)):
        t = w[i:]+w[:i]
        for dst, a in T[k][t[:5]]:
            r = dst+t[5:]
            v = r[-i:]+r[:-i] if i else r
            values[v] += a
    return dict(values)


def check_equal(a, b, w):
    for y in a.keys() | b.keys():
        assert abs(a.get(y, 0)-b.get(y, 0)) < 5.e-12, (w, y, a.get(y), b.get(y))


def inverse(T, w, k, outputs):
    # Close the column over the diagonal-in-C-position penalties.
    start = column(T, k, w)
    if not start:
        return
    open_set = set(start)
    data = {}
    while open_set:
        s = open_set.pop()
        assert not first(s)
        data[s] = {j: column(T, j, s) for j in (6, 4, 2)}
        for col in data[s].values():
            for y in col:
                if y not in data:
                    open_set.add(y)
    for y in data:
        assert not first(y)
    basis = np.eye(len(data))
    b = np.array([start.get(y, 0) for y in data])
    for j in ([6] if k == 3 else [6, 4, 2]):
        mat = np.array([[data[y][j].get(z, 0) for y in data] for z in data])
        assert np.allclose(mat, mat.T.conjugate())
        lam, U = np.linalg.eigh(basis.T.conjugate() @ mat @ basis)
        assert min(lam, default=0) >= -1.e-12
        if j == 2*k:
            ids = lam > 1.e-10
            vectors = basis @ U[:, ids]
            if j == 2:
                assert np.all(ids)
            else:
                assert np.linalg.norm(b - vectors @ (vectors.T.conjugate() @ b)) < 1.e-11
            v = vectors @ ((vectors.T.conjugate() @ b)/lam[ids])
            break
        basis = basis @ U[:, lam < 1.e-10]
    for s, weight in zip(data, v):
        if weight:
            for z, c in column(T, k, s).items():
                if allowed(z):
                    outputs[z] -= weight*c


def effective(T, w):
    assert allowed(w)
    out = defaultdict(complex)
    for k in (6, 4, 2):
        assert not any(column(T, k, w).values())
    for z, c in column(T, 0, w).items():
        if allowed(z):
            out[z] += c
    for k in (1, 3):
        inverse(T, w, k, out)
    return out


def insert(w, j, s):
    return w[:j]+"C"+s+w[j:]


def active(left, right, record, i, a, j, b):
    return "CC"+record+insert(right, j, b)+WALL+insert(left, i, a)


def neutral(T, x, left, right):
    w = "CCC11"+right+WALL+left+"00"
    expected = {w: 2*x**8*NU}
    for s in BITS:
        expected[active(left, right, s, len(left), s, 0, s)] = -x**4
        t = active(right, left, s, len(right), s, 0, s)
        p = 7+len(right)
        expected[t[-p:]+t[:-p]] = -x**4
    check_equal(effective(T, w), expected, w)
    wanted = {}
    for start, u in [(5, right), (12+len(right), left)]:
        for k in range(start, start+len(u)-1):
            wanted[w[:k]+flip(w[k])+flip(w[k+1])+w[k+2:]] = -1j*(-1)**int(w[k+1])*x**8*G**4
    got = {t: c for t, c in column(T, "beta", w).items() if allowed(t)}
    check_equal(got, wanted, w)


def flip(b):
    return str(1-int(b))


def mobile(T, l, r, record, i, a, j, b):
    args = [l, r, record, i, a, j, b]
    w = active(*args)
    expected = {w: 8 + ETA*((i == len(l))-(j == 0))
                - 4*G*(i == 0) + G*(j == len(r))}
    for side, u, k, s in [(0, l, i, a), (1, r, j, b)]:
        p = 3+2*side
        for v in (k-1, k+1):
            if not 0 <= v <= len(u):
                continue
            row = args.copy()
            row[p] = v
            expected[active(*row)] = 1 if s == "0" and u[min(k,v)] == "1" else -1
        row = args.copy()
        row[p+1] = flip(s)
        if (side == 0 and k == 0) or (side == 1 and k == len(u)):
            expected[active(*row)] = G*(1 if side == 0 else 1j*(-1)**int(s))
        if k < len(u):
            row[side] = u[:k]+flip(u[k])+u[k+1:]
            expected[active(*row)] = G
    check_equal(effective(T, w), expected, w)


def run(limit=4):
    x = .24
    T, T0 = table(x), table(0)
    neutral_count = mobile_count = 0
    for n in range(limit+1):
        for i in range(n+1):
            for payload in words(n, BITS):
                l, r = payload[:i], payload[i:]
                neutral(T, x, l, r)
                neutral_count += 1
                for rec, a, b in product(BITS, repeat=3):
                    for j in range(i+1):
                        for k in range(len(r)+1):
                            mobile(T0, l, r, rec, j, a, k, b)
                            mobile_count += 1
        print(n, "cumulative columns", neutral_count, mobile_count, flush=True)


if __name__ == "__main__":
    run()
