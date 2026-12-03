"""Interval check of the actual physical transfer at all 30 reported masses.

Rebuild the two-coordinate resolvent directly on the finite square grid.
Requires python-flint and NumPy. The matrix signs and singular-value bounds
use Arb. The final repeat of the published field and momentum grid uses
double precision and compares to the archived counts.
"""

import json
from pathlib import Path

from flint import arb, arb_mat, arb_poly, ctx
import numpy as np


def physical_transfer(n, spacing_ratio):
    width = n + 1
    size = width**2
    theta = arb.pi() / (n + 2)
    threshold = 2 * theta.cos()
    mass = threshold + arb(spacing_ratio) * (threshold - 2 * (2 * theta).cos())
    grid = arb_mat(size, size)
    for p in range(width):
        for q in range(width):
            i = p * width + q
            grid[i, i] = 2 * mass
            if p + 1 < width:
                grid[i, i + width] = grid[i + width, i] = -1
            if q + 1 < width:
                grid[i, i + 1] = grid[i + 1, i] = -1

    source = arb_mat(size, 1)
    source[n * width, 0] = 1
    response = grid.solve(source, algorithm="lu")
    left = arb_mat(width, size)
    right = arb_mat(size, width)
    for p in range(width):
        for q in range(width):
            i = p * width + q
            left[p, i] = right[i, q] = response[i, 0]
    full = -2 * (left * grid.solve(right, algorithm="lu"))
    gram = arb_mat(width, width, [-full[n - i, j] for i in range(width) for j in range(width)])
    assert all((gram[i, j] - gram[j, i]).contains(0) for i in range(width) for j in range(i))
    # The analytic identity gives exact symmetry. Check positive leading minors.
    for k in range(1, width + 1):
        minor = arb_mat(k, k, [gram[i, j] for i in range(k) for j in range(k)])
        assert minor.det() > 0
    return arb_mat(n, n, [full[i, j] for i in range(n) for j in range(n)])


def spectra(transfer):
    symmetric = transfer + transfer.transpose()
    eigenvalues = [v.real for v in symmetric.eig(algorithm="rump")]
    positive = sum(v > 0 for v in eigenvalues)
    negative = sum(v < 0 for v in eigenvalues)
    assert positive + negative == transfer.nrows()
    squared = transfer.transpose() * transfer
    eigenvalues = [v.real for v in squared.eig(algorithm="rump")]
    assert all(v > 0 for v in eigenvalues)
    singular = sorted([v.sqrt() for v in eigenvalues], key=float, reverse=True)
    ratios = [larger / smaller for larger, smaller in zip(singular, singular[1:])]
    assert all(r > 1 for r in ratios)  # also verifies the sorting order
    return positive, negative, ratios


def sampled_maximum(transfer):
    matrix = np.array(transfer.tolist(), dtype=float)
    matrix /= np.abs(matrix).max()
    phases = np.exp(1j * np.linspace(0, np.pi, 1501))[:, None, None]
    energies = np.linalg.eigvalsh(phases * matrix + phases.conj() * matrix.T)
    fields = np.logspace(-7, 0.5, 46)
    counts = []
    for field in np.concatenate((fields, -fields)):
        positive = np.count_nonzero(energies + field > 0, axis=1)
        counts.append(2 * np.abs(np.diff(positive)).sum())
    return max(counts)


def exact_field_count(transfer, field):
    """Bound the reciprocal determinant coefficients and certify its Sturm count."""
    n = transfer.nrows()
    onsite = arb_mat(n, n)
    for i in range(n):
        onsite[i, i] = arb(field)
    abscissas, values = [], []
    for j in range(1, n + 2):
        z = arb(j)
        abscissas.append(z + 1 / z)
        values.append((onsite + z * transfer + transfer.transpose() / z).det())
    poly = arb_poly.interpolate(abscissas, values, algorithm="newton")
    assert poly.degree() == n

    def sign(value):
        assert value > 0 or value < 0
        return 1 if value > 0 else -1

    chain = [poly, poly.derivative()]
    while chain[-1].degree() > 0:
        sign(chain[-1][chain[-1].degree()])
        remainder = -(chain[-2] % chain[-1])
        assert remainder.degree() >= 0
        sign(remainder[remainder.degree()])
        chain.append(remainder)
    # A nonzero final constant certifies simplicity. The endpoint signs
    # exclude roots at k=0,pi and count interior x=2 cos(k) roots.
    def variations(x):
        signs = [sign(q(x)) for q in chain]
        return sum(a != b for a, b in zip(signs, signs[1:]))

    return 2 * (variations(-2) - variations(2))


if __name__ == "__main__":
    ctx.prec = 768
    all_ratios = []
    published = Path(__file__).resolve().parents[2] / "small_d_unbounded_20261130" / "certificates" / "literal_mirror.json"
    archived = {(r['n'], r['gap_over_level_spacing']): r['max_fermi_points_uniform_mu']
                for r in json.loads(published.read_text())}
    fields_at_small_gap = {4: '0.0019', 6: '0.00853', 8: '0.01514', 10: '0.0205',
                           12: '0.02462', 16: '0.03026'}
    for n in (4, 6, 8, 10, 12, 16):
        for ratio in ("0.03", "0.3", "1", "3", "10"):
            transfer = physical_transfer(n, ratio)
            pos, neg, ratios = spectra(transfer)
            assert pos == neg == n // 2
            all_ratios.extend(ratios)
            count = sampled_maximum(transfer)
            assert count == archived[n, float(ratio)]
            print(f"n={n} gap/spacing={ratio} signature={pos},{neg} grid_max={count} "
                  f"singular-ratio range {min(map(float, ratios)):.6g} to {max(map(float, ratios)):.6g}")
            if ratio == '0.03':
                field = fields_at_small_gap[n]
                assert exact_field_count(transfer, field) == 4
                print(f"  four simple Fermi points certified at scalar field {field}")
    assert all(arb('3.7096') < v < 17354 for v in all_ratios)
    assert any(v < arb('3.7097') for v in all_ratios) and any(v > 17353 for v in all_ratios)
    print(f"smallest ratio {min(map(float, all_ratios)):.10g}, largest {max(map(float, all_ratios)):.10g}")
