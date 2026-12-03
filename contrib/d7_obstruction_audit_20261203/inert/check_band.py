"""Rebuild the inert-wall transfers by path cofactors, then check the stored root brackets."""

from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx, fmpq, fmpq_mat, fmpq_poly


CONTRIB = Path(__file__).resolve().parents[2]
CERTIFICATES = CONTRIB / "small_d_unbounded_20261130" / "certificates"


def continuants(diagonals, hoppings):
    """Prefix determinants of zI+h in ascending powers of z."""
    prefixes = [fmpq_poly([1])]
    for i, diagonal in enumerate(diagonals):
        new = fmpq_poly([diagonal, 1]) * prefixes[-1]
        if i:
            new -= hoppings[i - 1] ** 2 * prefixes[-2]
        assert new[0] > 0
        prefixes.append(new)
    return prefixes


def loop_transfer(n, mass, penalty, walk, transit):
    """Integral of tip and root loop kernels using a common rational denominator."""
    root = 0 if penalty is None else n - 1
    diagonals = [mass + penalty] * root + [mass] * n if root else [mass] * n
    hops = [transit] * root + [walk] * (n - 1)
    prefixes = continuants(diagonals, hops)
    tails = continuants(diagonals[::-1], hops[::-1])
    q = prefixes[-1] ** 2
    d = q.degree()

    # The companion controllability Gramian has entries (-1)^i moment[i+j].
    # Odd moments vanish. The last-column Lyapunov equations fix the even ones.
    equations = fmpq_mat(d, d)
    for i in range(d):
        for j in range(d):
            if 0 <= 2*j - i <= d:
                equations[i, j] = q[2*j - i]
    target = fmpq_mat(d, 1)
    target[d-1, 0] = fmpq((-1)**(d-1), 2)
    moments = equations.solve(target)
    gram = fmpq_mat(d, d)
    for i in range(d):
        for j in range(i % 2, d, 2):
            gram[i, j] = (-1)**i * moments[(i+j)//2, 0]

    tip = fmpq_mat(n-1, d)
    base = fmpq_mat(n-1, d)
    for i in range(n-1):
        distance = i + 1
        tail = tails[n - 1 - distance] * walk**distance
        numer_tip = (tail * transit**root) ** 2
        numer_base = (tail * prefixes[root]) ** 2
        for j in range(d):
            tip[i, j] = numer_tip[j]
            base[i, j] = numer_base[j]
    return -(tip * gram * base.transpose())


def positive_pivots(matrix):
    for size in range(1, matrix.nrows() + 1):
        corner = fmpq_mat([[matrix[i, j] for j in range(size)] for i in range(size)])
        assert corner.det() > 0


def verify(n):
    cert = json.loads((CERTIFICATES / f"cert_n{n}.json").read_text())
    m = n - 1
    mass, penalty, walk, transit = map(fmpq, (cert["Delta"], cert["D"], cert["w"], cert["wt"]))
    bare = -loop_transfer(n, mass, None, walk, transit)
    assert bare == bare.transpose()
    positive_pivots(bare)
    transfer = loop_transfer(n, mass, penalty, walk, transit)
    positive_pivots(-transfer - transfer.transpose())
    unit = -transfer[0, 0]
    assert unit > 0
    hopping = [[arb(transfer[i, j] / unit) for j in range(m)] for i in range(m)]
    mu = arb(fmpq(cert["mu"]))
    assert mu > 0
    exchange = acb(arb(fmpq(cert["kappa_re"])), arb(fmpq(cert["kappa_im"])))
    onsite = acb_mat(n, n)
    probability = arb(0)
    for i in range(n):
        onsite[i, i] = mu
        if i < n-1:
            probability += 2 * (arb.pi() * (i+1) / (n+2)).sin()**2 / (n+2)
            onsite[i, i+1] = exchange * probability
            onsite[i+1, i] = onsite[i, i+1].conjugate()

    def sign_at(t):
        z = acb(1-t**2, 2*t) / (1+t**2)
        full = acb_mat(onsite)
        for i in range(m):
            for j in range(m):
                full[i, j] += z*hopping[i][j] + z.conjugate()*hopping[j][i]
        determinant = full.det()
        assert 0 in determinant.imag
        assert determinant.real > 0 or determinant.real < 0
        return 1 if determinant.real > 0 else -1

    brackets = [(fmpq(lo), fmpq(hi)) for lo, hi in cert["root_brackets_t"]]
    assert len(brackets) == 2*m
    assert all(lo < hi for lo, hi in brackets)
    assert all(left[1] < right[0] for left, right in zip(brackets, brackets[1:]))
    for lo, hi in brackets:
        assert sign_at(arb(lo)) == -sign_at(arb(hi))

    momenta = [2 * arb(lo).union(arb(hi)).atan() for lo, hi in brackets]
    sums = [ka + kb for ka, kb in combinations_with_replacement(momenta, 2)]
    chords = (2 * abs(((x-y)/2).sin()) for x, y in combinations(sums, 2))
    smallest = min(chord.lower() for chord in chords)
    assert smallest > 0
    millionths = int((smallest * 10**6).floor().unique_fmpz())
    return n, len(brackets), len(sums), millionths


if __name__ == "__main__":
    ctx.prec = 384
    print("n  roots  unordered_pair_sums  min_chord_lower_in_millionths")
    for cell_size in range(3, 11):
        print(*verify(cell_size))
