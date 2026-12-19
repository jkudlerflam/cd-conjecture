"""Sign tests for the noisy rectangular first derivative pencil."""
from flint import arb, arb_mat, ctx
from wave import dataset, BRANCHES


def mat(a):
    return arb_mat([[arb(float(x)) for x in row] for row in a])


def norm(a):
    return sum(x*x for x in a.entries()).sqrt()


def positive(a):
    return all(arb_mat([r[:i] for r in a.tolist()[:i]]).det() > 0 for i in range(1, 5))


def check(key, rank=2):
    w, data = dataset(key, rank)
    A, B, C, D, E = map(mat, data)
    L = A.transpose()
    AA, AB = L*A, L*B
    T = AA.solve(AB)
    print(key, w, "fit residual and predictions",
          *((norm(P-Q)/norm(Q)).str(8) for P,Q in ((A*T,B), (C*T,D), (E*T*T,D))))
    a, b = norm(A), norm(B)
    I = mat([[int(i == j) for j in range(4)] for i in range(4)])
    assert positive(AA)
    # Find outward endpoints, in thousandths, where determinant signs survive
    # all perturbations at the given budget on the two input arrays.
    def test(k, eps):
        v = arb(k)/1000
        radius = eps*(b+abs(v)*a)
        M = AB-AA*v
        if positive(M*M.transpose()-AA*(radius*radius)):
            return 1 if M.det() > 0 else -1 if M.det() < 0 else 0
        return 0
    for ppm in (5000, 10000, 15000, 17500):
        eps = arb(ppm)/1000000
        def scan(start, stop, step, sign):
            for k in range(start, stop, step):
                if all(test(d*k, eps) == sign for d in (-1, 1)):
                    return k
        lo = scan(65, 0, -1, 1)
        hi = scan(52, 249, 1, -1)
        a1 = scan(320, 132, -1, -1)
        b1 = scan(280, 700, 1, 1)
        if None in (lo, hi, a1, b1):
            print(ppm, "inconclusive")
            continue
        assert 0 < lo < hi < a1 < b1
        print(ppm, "signs + - - + at +/-", lo, hi, a1, b1, "/1000")


if __name__ == '__main__':
    ctx.prec = 192
    for key in BRANCHES:
        for rank in (1, 2):
            check(key, rank)
