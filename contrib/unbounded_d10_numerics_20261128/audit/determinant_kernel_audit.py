"""Independent tiny spectral and high-precision audit of determinant dynamics.

No integration or N20 result is attempted. All dense baths have <=462 states.
"""
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = '1'
from datetime import datetime, timezone
from decimal import Decimal as D, localcontext
import hashlib
import importlib.util
import json
from pathlib import Path
import time
import numpy as np
import scipy.linalg as la
from independent_checks import gap_bath

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'compute' / 'determinant_time.py'
spec = importlib.util.spec_from_file_location('filtered_kernel_under_test', SOURCE)
filtered = importlib.util.module_from_spec(spec)
spec.loader.exec_module(filtered)


class Z:
    """Minimal Decimal complex arithmetic for independently evaluating minors."""
    def __init__(self, real=0, imag=0):
        self.real, self.imag = D(real), D(imag)
    def __add__(self, other):
        other = other if isinstance(other, Z) else Z(other)
        return Z(self.real + other.real, self.imag + other.imag)
    __radd__ = __add__
    def __neg__(self):
        return Z(-self.real, -self.imag)
    def __sub__(self, other):
        return self + (-other if isinstance(other, Z) else -Z(other))
    def __mul__(self, other):
        other = other if isinstance(other, Z) else Z(other)
        return Z(self.real * other.real - self.imag * other.imag,
                 self.real * other.imag + self.imag * other.real)
    __rmul__ = __mul__
    def __truediv__(self, other):
        other = other if isinstance(other, Z) else Z(other)
        product = self * other.conj()
        den = other.abs2()
        return Z(product.real / den, product.imag / den)
    def conj(self):
        return Z(self.real, -self.imag)
    def abs2(self):
        return self.real * self.real + self.imag * self.imag


def decimal_pi(digits):
    def atan(k):
        k = D(k)
        total = D(0)
        n = 0
        while True:
            term = D((-1) ** n) / ((2 * n + 1) * k ** (2 * n + 1))
            total += term
            if abs(term) < D(10) ** (-digits - 3):
                return total
            n += 1
    return 16 * atan(5) - 4 * atan(239)


def cis(x, pi, digits):
    x = x % (2 * pi)
    if x > pi:
        x -= 2 * pi
    elif x < -pi:
        x += 2 * pi
    cosine, sine, ct, st = D(1), x, D(1), x
    for k in range(1, digits + 20):
        ct *= -x * x / ((2 * k - 1) * (2 * k))
        st *= -x * x / ((2 * k) * (2 * k + 1))
        cosine += ct
        sine += st
        if max(abs(ct), abs(st)) < D(10) ** (-digits - 3):
            return Z(cosine, sine)
    raise AssertionError('Decimal trig did not converge')


def determinant(matrix):
    a = [row[:] for row in matrix]
    det = Z(1)
    for k in range(len(a)):
        pivot = max(range(k, len(a)), key=lambda r: a[r][k].abs2())
        if a[pivot][k].abs2() == 0:
            return Z()
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            det = -det
        det *= a[k][k]
        for i in range(k + 1, len(a)):
            factor = a[i][k] / a[k][k]
            for j in range(k + 1, len(a)):
                a[i][j] -= factor * a[k][j]
    return det


def high_precision_kernel(N, ell, tau, digits):
    """Independent root filter without distributing the ground exponential."""
    with localcontext() as ctx:
        ctx.prec = digits
        pi = decimal_pi(digits)
        L = 2 * N
        q = 2 * pi * ell / N
        sea = [2 * pi * (i - D(N - 1) / 2) / L for i in range(N)]
        momenta = [(2 * pi * (j - D(L - 1) / 2) + q) / L for j in range(L)]
        energy = [-2 * cis(p, pi, digits).real for p in momenta]
        E0 = -2 * sum(cis(p, pi, digits).real for p in sea)
        norm = N * D(L) ** (N - 1)
        M = [[sum((cis((p - h) * y, pi, digits) for y in range(1, L - 1)), Z())
              for p in momenta] for h in sea]
        residue = (ell + N * (L - 1) // 2) % L
        total = Z()
        for root in range(L):
            B = [[Z() for _ in range(N)] for _ in range(N)]
            factors = [(-tau * energy[j]).exp() * cis(2 * pi * root * j / L, pi, digits)
                       for j in range(L)]
            for a in range(N):
                for b in range(N):
                    B[a][b] = sum((M[a][j] * M[b][j].conj() * factors[j] for j in range(L)), Z())
            total += cis(-2 * pi * root * residue / L, pi, digits) * determinant(B)
        result = N * (tau * E0).exp() * total / (L * norm ** 2)
        if ell == 0:
            alpha = D(1) / 2 - 1 / (2 * N * N * cis(pi / (2 * N), pi, digits).imag ** 2)
            result -= N * alpha ** 2
        return result


def main():
    started = time.perf_counter()
    rows = []
    reference = {}
    for N in (4, 6):
        H, C, _ = gap_bath(N, N)
        energy, U = la.eigh(H.toarray())
        o = U[:, 0]
        alpha = float((o * o) @ C[:, 0])
        X = (C - alpha) * o[:, None]
        for ell in range(N):
            phase = np.exp(2j * np.pi * ell * np.arange(N) / N) / np.sqrt(N)
            amplitude = U[:, 1:].T @ (X @ phase)
            weights = abs(amplitude) ** 2
            gaps = energy[1:] - energy[0]
            for tau in (0, .25, 1, 4, 8, 16):
                exact = float(weights @ np.exp(-tau * gaps))
                tested = filtered.filtered_kernel(N, ell, tau)
                error = abs(tested - exact)
                if tau <= 4:
                    assert error < 5e-13
                reference[N, ell, tau] = exact
                rows.append(dict(N=N, ell=ell, tau=tau, dense_bath_kernel=exact,
                                 filtered_float64_real=tested.real,
                                 filtered_float64_imag=tested.imag,
                                 absolute_error=float(error)))
    precise = []
    for N, ell in ((4, 0), (4, 2), (6, 0), (6, 3)):
        fifty = high_precision_kernel(N, ell, 16, 50)
        eighty = high_precision_kernel(N, ell, 16, 80)
        with localcontext() as ctx:
            ctx.prec = 80
            relative_change = ((fifty - eighty).abs2() / eighty.abs2()).sqrt()
            assert relative_change < D('1e-10')
            spectral_error = abs(float(eighty.real) - reference[N, ell, 16])
            assert spectral_error < 1e-12 * reference[N, ell, 16]
            precise.append(dict(N=N, ell=ell, tau=16,
                                kernel_50_digits=dict(real=str(fifty.real), imag=str(fifty.imag)),
                                kernel_80_digits=dict(real=str(eighty.real), imag=str(eighty.imag)),
                                relative_50_to_80_change=float(relative_change),
                                relative_error_to_dense_bath=float(spectral_error / reference[N, ell, 16])))
    out = dict(timestamp=datetime.now(timezone.utc).isoformat(),
               checked_source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
               high_precision_backend='Python Decimal with independent complex LU, trigonometric Taylor series and Machin pi', rows=rows,
               maximum_error_tau_le_4=max(r['absolute_error'] for r in rows if r['tau'] <= 4),
               maximum_float64_error_all_times=max(r['absolute_error'] for r in rows),
               high_precision_spot_checks=precise,
               elapsed_seconds=time.perf_counter() - started,
               scope='Full independent gap-bath dynamics only N4,N6; high precision repairs selected large-time cancellations but is not a validated susceptibility integrator or N20 result.')
    (HERE / 'determinant_kernel_audit.json').write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps({k: v for k, v in out.items() if k != 'rows'}, indent=2))


if __name__ == '__main__':
    main()
