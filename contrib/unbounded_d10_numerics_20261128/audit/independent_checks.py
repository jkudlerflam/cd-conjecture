"""Independent small original-mobile audit, using no imported project code.

Only bounded N=4,6 calculations run here.  The full finite-J matrices are
at most 4158 by 4158.  This is an audit, not a thermodynamic certificate.
"""
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"

from datetime import datetime, timezone
from itertools import combinations, combinations_with_replacement
import json
from math import comb, prod
from pathlib import Path
import platform
import time

import numpy as np
import scipy
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as sla


HERE = Path(__file__).resolve().parent


def gap_bath(N, V):
    """Independent boson-coordinate enumeration; hopping has no sqrt(g)."""
    coordinates = list(combinations_with_replacement(range(N), V))
    occupation = [tuple(np.bincount(x, minlength=N)) for x in coordinates]
    lookup = {g: a for a, g in enumerate(occupation)}
    rows, columns = [], []
    for a, g in enumerate(occupation):
        for j, number in enumerate(g):
            if number:
                for k in ((j - 1) % N, (j + 1) % N):
                    h = list(g)
                    h[j] -= 1
                    h[k] += 1
                    rows.append(lookup[tuple(h)])
                    columns.append(a)
    H = sp.coo_matrix((-np.ones(len(rows)), (rows, columns)),
                      shape=(len(occupation), len(occupation))).tocsr()
    assert (H - H.T).nnz == 0
    C = np.array(occupation) == 0
    assert len(occupation) == comb(N + V - 1, V)
    return H, C, np.array(coordinates)


def finite_difference_coefficient(H, diagonal, step):
    """Coefficient of u^2, so equals -source^T G source."""
    E0 = la.eigh(H, subset_by_index=(0, 0), eigvals_only=True)[0]
    estimates = []
    for h in (step, step / 2):
        Ep = la.eigh(H + np.diag(h * diagonal), subset_by_index=(0, 0),
                     eigvals_only=True)[0]
        Em = la.eigh(H - np.diag(h * diagonal), subset_by_index=(0, 0),
                     eigvals_only=True)[0]
        estimates.append(float((Ep + Em - 2 * E0) / (2 * h * h)))
    return dict(steps=[step, step / 2], coefficients=estimates,
                richardson=(4 * estimates[1] - estimates[0]) / 3)


def bath_audit(N):
    H, C, coordinates = gap_bath(N, N)
    dense = H.toarray()
    energies, eigenvectors = la.eigh(dense)
    omega = eigenvectors[:, 0]
    if omega.sum() < 0:
        omega = -omega
    alpha = float(np.dot(omega * omega, C[:, 0]))
    alpha_formula = .5 - 1 / (2 * N * N * np.sin(np.pi / (2 * N)) ** 2)
    X = (C - alpha) * omega[:, None]
    amplitude = eigenvectors[:, 1:].T @ X
    gaps = energies[1:] - energies[0]
    G = amplitude.T @ (amplitude / gaps[:, None])
    gamma = np.fft.fft(G[:, 0]).real
    cyclic_error = max(la.norm(np.roll(G[:, 0], j) - G[:, j]) for j in range(N))
    direct_modes = []
    for l in range(N):
        coeff = np.exp(2j * np.pi * l * np.arange(N) / N) / np.sqrt(N)
        direct_modes.append(float(np.sum(abs(amplitude @ coeff) ** 2 / gaps)))
    assert abs(alpha - alpha_formula) < 2e-14
    assert max(abs(gamma - direct_modes)) < 3e-14
    assert cyclic_error < 3e-14
    assert abs(energies[0] + 2 / np.sin(np.pi / (2 * N))) < 2e-13

    # Independent Bethe contact sum, plus coordinate eigenvector spot checks.
    L = 2 * N
    twice_integers = np.arange(-L + 1, L, 2)
    sea = tuple(sorted(np.argsort(abs(twice_integers))[:N]))
    sea_set = set(sea)
    pg = np.pi * twice_integers[list(sea)] / L
    norm = N * L ** (N - 1)
    determinant_gamma = np.zeros(N)
    determinant_beyond_2 = np.zeros(N)
    counts = np.zeros(N, dtype=int)
    norm_errors, eigen_residuals = [], []
    checks_per_sector = np.zeros(N, dtype=int)
    ys = coordinates + np.arange(N)
    for indices in combinations(range(L), N):
        l = (int(sum(twice_integers[list(indices)])) // 2) % L
        if l >= N:
            continue
        counts[l] += 1
        q = 2 * np.pi * l / N
        p = (np.pi * twice_integers[list(indices)] + q) / L
        E = -2 * np.cos(p).sum()
        delta = p[None, :] - pg[:, None]
        overlap = np.exp(1j * delta[:, :, None] * np.arange(1, L - 1)).sum(axis=2)
        form = np.linalg.det(overlap) / norm
        if E - energies[0] < 1e-11:
            assert abs(form - alpha) < 2e-13
        else:
            weight = N * abs(form) ** 2 / (E - energies[0])
            determinant_gamma[l] += weight
            if len(set(indices) - sea_set) > 2:
                determinant_beyond_2[l] += weight
        if checks_per_sector[l] < 2:
            psi = np.linalg.det(np.exp(1j * p[None, :, None] * ys[:, None, :]))
            norm_errors.append(abs(np.vdot(psi, psi).real / norm - 1))
            psi /= np.sqrt(norm)
            eigen_residuals.append(la.norm(H @ psi - E * psi))
            checks_per_sector[l] += 1
    assert counts.sum() == H.shape[0]
    assert max(abs(determinant_gamma - gamma)) < 2e-13
    assert max(eigen_residuals) < 4e-13
    assert max(norm_errors) < 2e-13

    # Constant, local, and normalized cosine sources audit every factor of N/2.
    uniform = finite_difference_coefficient(dense, C.sum(axis=1), 2e-3)
    local = finite_difference_coefficient(dense, C[:, 0].astype(float), 2e-3)
    cosine = np.sqrt(2 / N) * np.cos(2 * np.pi * np.arange(N) / N)
    harmonic = finite_difference_coefficient(dense, C @ cosine, 2e-3)
    assert abs(uniform['richardson'] + N * gamma[0]) < 5e-8
    assert abs(local['richardson'] + G[0, 0]) < 5e-8
    assert abs(harmonic['richardson'] + gamma[1]) < 5e-8

    result = dict(N=N, V=N, dimension=H.shape[0], E0=float(energies[0]),
                  ground_residual=float(la.norm(H @ omega - energies[0] * omega)),
                  smallest_bath_gap=float(gaps[0]), alpha=alpha,
                  alpha_formula=float(alpha_formula), gamma=gamma.tolist(),
                  local_T=float(G[0, 0]),
                  gradient_M=float(np.mean(4 * np.sin(np.pi * np.arange(N) / N) ** 2 * gamma)),
                  direct_fourier_max_error=float(max(abs(gamma - direct_modes))),
                  circulant_error=float(cyclic_error),
                  determinant_max_error=float(max(abs(determinant_gamma - gamma))),
                  determinant_eigenpair_max_residual=float(max(eigen_residuals)),
                  determinant_norm_max_error=float(max(norm_errors)),
                  determinant_sector_counts=counts.tolist(),
                  discarded_more_than_two_integer_changes=determinant_beyond_2.tolist(),
                  uniform_source_difference=uniform, local_source_difference=local,
                  normalized_cosine_source_difference=harmonic)
    return result, (H, C, energies, eigenvectors)


def selector(b):
    return 2 * np.cos(np.pi / (b + 1)) + b * (
        np.cos(np.pi / b) - np.cos(np.pi / (b + 2)))


def single_clock(b, nu):
    """h[-1],h[0],...,h[b-1], with both endpoint halves retained."""
    h = np.zeros((b + 1, b, b))
    for r in range(b):
        h[r, r, r] += nu / 2
        h[r + 1, r, r] += nu / 2
    for r in range(b - 1):
        h[r + 1, r, r + 1] = -1
        h[r + 1, r + 1, r] = -1
    H = h.sum(axis=0)
    energy, basis = la.eigh(H)
    return h, energy, basis


def word_sources(word, nu):
    N = sum(word)
    D = prod(word)
    sources = [sp.csr_matrix((D, D)) for _ in range(N)]
    start = 0
    for k, b in enumerate(word):
        h, _, _ = single_clock(b, nu)
        left = sp.eye(prod(word[:k]), format='csr')
        right = sp.eye(prod(word[k + 1:]), format='csr')
        for a, source in enumerate(h):
            contact = (start + a - 1) % N
            sources[contact] += sp.kron(left, sp.kron(sp.csr_matrix(source), right), format='csr')
        start += b
    return sources


def finite_clock_audit(bath):
    H, C, eb, Ub = bath
    N = C.shape[1]
    nu = selector(10)
    alpha = .5 - 1 / (2 * N * N * np.sin(np.pi / (2 * N)) ** 2)
    o = Ub[:, 0]
    if o.sum() < 0:
        o = -o
    rows = []
    word_records = []
    for word in ([3, 3], [2, 4]):
        hs = word_sources(word, nu)
        Hm = sum(hs).toarray()
        em, Um = la.eigh(Hm)
        v = Um[:, 0]
        psi = np.kron(o, v)
        Ib = sp.eye(len(o), format='csr')
        Im = sp.eye(len(v), format='csr')
        bath_operator = sp.kron(H, Im, format='csr')
        material_operator = sum((sp.kron(sp.diags(C[:, j].astype(float)), hs[j], format='csr')
                                 for j in range(N)), sp.csr_matrix(bath_operator.shape))
        mean_operator = alpha * sp.kron(Ib, sp.csr_matrix(Hm), format='csr')
        residual = material_operator - mean_operator
        amplitude = Ub.T @ (residual @ psi).reshape(len(o), len(v)) @ Um
        assert max(abs(amplitude[0])) < 4e-13
        weights = abs(amplitude[1:]) ** 2
        omega = (eb[1:] - eb[0])[:, None]
        d = alpha * (em - em[0])[None, :]
        d[:, 0] = 0
        second_static = -float(np.sum(weights / omega))
        word_records.append(dict(word=word, dimension=len(psi),
                                 first_order=float(alpha * em[0]),
                                 static_second=second_static))
        for J in (.025, .05, .1, .2):
            reference = bath_operator + J * mean_operator
            exact_operator = bath_operator + J * material_operator
            eigen, states = sla.eigsh(exact_operator, k=1, which='SA', tol=2e-13,
                                      v0=psi, maxiter=10000)
            exact = float(eigen[0])
            second = -float(np.sum(J * J * weights / (omega + J * d)))
            reference_energy = float(eb[0] + J * alpha * em[0])
            prediction = reference_energy + second
            curvature = 2 * float(np.sum(weights * omega ** 2 / (omega + J * d) ** 3))
            curvature_bound = -2 * second_static
            assert curvature <= curvature_bound + 1e-12
            row = dict(word=word, J=J, exact=exact, reference=reference_energy,
                       eta2_coefficient=second, eta2_prediction=prediction,
                       exact_minus_eta2=exact - prediction,
                       remainder_over_J3=(exact - prediction) / J ** 3,
                       static_J2_prediction=reference_energy + J ** 2 * second_static,
                       curvature_magnitude=curvature, curvature_upper_bound=curvature_bound,
                       exact_eigen_residual=float(la.norm(exact_operator @ states[:, 0] - exact * states[:, 0])))
            if J == .2:
                estimates = []
                for eta in (.002, .004):
                    e = [float(sla.eigsh(reference + sign * eta * J * residual, k=1,
                                        which='SA', tol=2e-13, v0=psi,
                                        maxiter=10000)[0][0]) for sign in (-1, 1)]
                    estimates.append((sum(e) / 2 - reference_energy) / eta ** 2)
                extrapolated = (4 * estimates[0] - estimates[1]) / 3
                row.update(eta_steps=[.002, .004], eta_second_estimates=estimates,
                           eta_second_richardson=extrapolated,
                           eta_coefficient_absolute_error=abs(extrapolated - second))
                assert abs(extrapolated - second) < 2e-8
            rows.append(row)
    comparisons = []
    for J in (.025, .05, .1, .2):
        A = next(r for r in rows if r['word'] == [3, 3] and r['J'] == J)
        B = next(r for r in rows if r['word'] == [2, 4] and r['J'] == J)
        delta = B['exact'] - A['exact']
        predicted = B['eta2_prediction'] - A['eta2_prediction']
        comparisons.append(dict(J=J, exact_difference=delta, eta2_difference=predicted,
                                difference_remainder=delta - predicted,
                                remainder_over_J3=(delta - predicted) / J ** 3,
                                relative_error=(predicted - delta) / delta))
    return dict(N=N, V=N, nu=float(nu), words=word_records,
                energies=rows, differences=comparisons,
                scope="Two finite zero-port vacuum words at original b=10 selector; neither is the b=10 target. Eta2 is a defined cumulant, not an all-order bound.")


def main():
    started = time.perf_counter()
    baths = []
    bath6 = None
    for N in (4, 6):
        result, data = bath_audit(N)
        baths.append(result)
        if N == 6:
            bath6 = data
    clocks = finite_clock_audit(bath6)
    out = dict(timestamp=datetime.now(timezone.utc).isoformat(),
               author="Team E independent auditor, GPT-6 Astra reasoning max",
               independent_implementation="No project code imported; combinatorial boson coordinates, direct dense spectral resolvent, direct determinant overlaps, independently assembled clock sources.",
               python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
               baths=baths, finite_clocks=clocks,
               elapsed_seconds=time.perf_counter() - started)
    (HERE / 'independent_checks.json').write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps(dict(bath_summary=[{k: r[k] for k in ('N', 'dimension', 'gamma', 'local_T', 'gradient_M', 'determinant_max_error')} for r in baths],
                          differences=clocks['differences'], elapsed_seconds=out['elapsed_seconds']), indent=2))


if __name__ == '__main__':
    main()
