"""Independently audit the balanced-defect signed-kernel reduction.

All sources are constructed from elementary contact matrices, not a
researcher's source constants or old project modules.  Grid extremizers
are numerical diagnostics; exact enclosures are separately checked.
"""
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = '1'
from datetime import datetime, timezone
import json
from pathlib import Path
import numpy as np
import scipy.linalg as la
from numpy.polynomial import Chebyshev


HERE = Path(__file__).resolve().parent


def sources(b, nu):
    h = np.zeros((b + 1, b, b))
    for r in range(b):
        h[r, r, r] += nu / 2
        h[r + 1, r, r] += nu / 2
    for r in range(b - 1):
        h[r + 1, r, r + 1] = h[r + 1, r + 1, r] = -1
    v = np.sqrt(2 / (b + 1)) * np.sin(np.pi * np.arange(1, b + 1) / (b + 1))
    epsilon = nu - 2 * np.cos(np.pi / (b + 1))
    assert la.norm(h.sum(axis=0) @ v - epsilon * v) < 1e-14
    a = np.einsum('i,sij,j->s', v, h, v)
    xi = h @ v - a[:, None] * v
    assert la.norm(xi.sum(axis=0)) < 1e-14
    return a, xi


def profile(word, cells):
    """Two exterior contacts remain distinct; slot 0 means material bond -1."""
    out = np.zeros(sum(word) + 1)
    at = 0
    for b in word:
        out[at:at + b + 1] += cells[b][0]
        at += b
    return out


def autocorrelation(vector):
    out = []
    for shift in range(len(vector)):
        out.append(np.sum(vector[:len(vector) - shift] * vector[shift:]))
    return np.array(out)


def F(xi, q):
    return np.sum(abs(np.exp(1j * q[:, None] * np.arange(len(xi))) @ xi) ** 2, axis=1)


def main():
    nu = 2 * np.cos(np.pi / 11) + 10 * (np.cos(np.pi / 10) - np.cos(np.pi / 12))
    cells = {b: sources(b, nu) for b in (9, 10, 11)}
    d = profile([9, 11], cells) - profile([10, 10], cells)
    period = cells[10][0][:-1].copy()
    period[0] += cells[10][0][-1]
    qs = 2 * np.pi * np.arange(10) / 10
    phat = np.fft.fft(period) / 10
    dhat = np.exp(-1j * qs[:, None] * np.arange(len(d))) @ d
    c = -2 * np.real(dhat * phat.conj())

    coefficients = -autocorrelation(d)
    for b, multiplicity in ((10, 2), (9, -1), (11, -1)):
        ac = autocorrelation(cells[b][1])
        coefficients[:len(ac)] += multiplicity * ac
    chebcoef = coefficients.copy()
    chebcoef[1:] *= 2
    polynomial = Chebyshev(chebcoef)
    stationary = polynomial.deriv().roots()
    stationary = [z.real for z in stationary if abs(z.imag) < 2e-10 and -1 < z.real < 1]
    xs = np.array([-1, 1] + stationary)
    extrema = polynomial(xs)
    qtest = np.linspace(0, np.pi, 8193)
    dhat_test = np.exp(-1j * qtest[:, None] * np.arange(len(d))) @ d
    directK = 2 * F(cells[10][1], qtest) - F(cells[9][1], qtest) - F(cells[11][1], qtest) - abs(dhat_test) ** 2
    assert max(abs(polynomial(np.cos(qtest)) - directK)) < 3e-15
    assert c.min() > 0

    # Check the exact algebra with unrelated positive circulant test kernels.
    rng = np.random.default_rng(20261128)
    decompositions = []
    for N in (40, 60, 120, 240):
        gamma = np.exp(rng.normal(size=N))
        gamma = (gamma + gamma[(-np.arange(N)) % N]) / 2
        padded = np.zeros(N)
        padded[:len(d)] = d
        sigA = np.tile(period, N // 10)
        sigB = sigA + padded
        GsigA = np.fft.ifft(gamma * np.fft.fft(sigA)).real
        GsigB = np.fft.ifft(gamma * np.fft.fft(sigB)).real
        q = 2 * np.pi * np.arange(N) / N
        clocks = 2 * F(cells[10][1], q) - F(cells[9][1], q) - F(cells[11][1], q)
        scalar = -float(sigB @ GsigB - sigA @ GsigA)
        clock = float(gamma @ clocks / N)
        direct = scalar + clock
        cross = float(c @ gamma[(N // 10) * np.arange(10)])
        local = float(gamma @ polynomial(np.cos(q)) / N)
        decomposed = cross + local
        error = abs(direct - decomposed)
        assert error < 2e-15
        decompositions.append(dict(N=N, direct=direct, decomposed=decomposed,
                                   absolute_error=error, cross=cross, local=local))
    out = dict(timestamp=datetime.now(timezone.utc).isoformat(),
               nu=float(nu), source_difference=d.tolist(),
               source_sum=float(d.sum()), source_l1=float(abs(d).sum()),
               target_period=period.tolist(), background_cross_coefficients=c.tolist(),
               cosine_coefficients=chebcoef.tolist(),
               numerical_stationary_points_x=stationary,
               numerical_K_min=float(min(extrema)), numerical_K_max=float(max(extrema)),
               numerical_K_endpoints=polynomial(np.array([-1., 1.])).tolist(),
               direct_formfactor_polynomial_error=float(max(abs(polynomial(np.cos(qtest)) - directK))),
               arbitrary_PSD_circulant_tests=decompositions,
               scope="Independent floating-point algebra/source check; polynomial sign certification requires explicit exact enclosures.")
    (HERE / 'source_kernel_audit.json').write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps({k: out[k] for k in ('source_sum', 'source_l1', 'background_cross_coefficients', 'numerical_K_min', 'numerical_K_max', 'arbitrary_PSD_circulant_tests')}, indent=2))


if __name__ == '__main__':
    main()
