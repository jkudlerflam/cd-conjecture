"""Exact rational finite-M3 isolation check, not a thermodynamic gap.

The physical diagnostic uses n=2, q=1/2, w=4/5, D=1, Delta=1/2,
g=1/10 and t_d=1/100. The 12-dimensional realification is only a
positivity certificate for the six-vertex carrier; microscopic d stays 9.
"""
from fractions import Fraction as F
import json
from math import sqrt
from pathlib import Path


def main():
    n, size = 2, 6
    a, mu, w, td = F(87, 50), F(2, 5), F(4, 5), F(1, 100)
    real = [[F(0) for _ in range(size)] for _ in range(size)]
    imag = [[F(0) for _ in range(size)] for _ in range(size)]
    for i in range(size):
        real[i][i] = a-mu+(1 if i >= n+1 else 0)
    for i in range(n):
        real[i][i+1] = real[i+1][i] = -w
        real[n+1+i][n+2+i] = real[n+2+i][n+1+i] = -F(1)
    real[0][n+1] = real[n+1][0] = -F(1)
    imag[size-1][n], imag[n][size-1] = -td, td
    matrix = [real[i]+[-x for x in imag[i]] for i in range(size)]
    matrix += [imag[i]+real[i] for i in range(size)]
    assert all(matrix[i][j] == matrix[j][i] for i in range(12) for j in range(12))
    lower = [[F(int(i == j)) for j in range(12)] for i in range(12)]
    pivots = []
    for j in range(12):
        pivot = matrix[j][j]-sum(lower[j][k]**2*pivots[k] for k in range(j))
        assert pivot > 0
        pivots.append(pivot)
        for i in range(j+1, 12):
            lower[i][j] = (matrix[i][j]-sum(lower[i][k]*lower[j][k]*pivots[k]
                                         for k in range(j)))/pivot
    assert all(sum(lower[i][k]*pivots[k]*lower[j][k] for k in range(12)) == matrix[i][j]
               for i in range(12) for j in range(12))
    # Trial vector (1,1/2,1/5) in the three-site biased vacuum clock.
    trial_energy = -F(8, 5)/F(129, 100)
    assert trial_energy == -F(160, 129)
    assert F(1, 2)-trial_energy > a
    clock_gap_lower = -F(1, 2)-trial_energy
    charged_gap_lower = mu-F(1, 10)
    even_gap_lower = min(clock_gap_lower, 2*charged_gap_lower)
    assert even_gap_lower == F(3, 5)
    chi = F(1, 400000000)
    rows = []
    for lam in (F(1, 10), F(1, 20)):
        perturbation = sqrt(2)*float(lam)+float(6*chi*lam*lam)
        separation = float(even_gap_lower)-2*perturbation
        assert separation > 0
        rows.append(dict(lambda_value=float(lam),
                         perturbation_norm_upper=perturbation,
                         low_band_separation_lower=separation,
                         code_angle_sine_upper=perturbation/(float(even_gap_lower)-perturbation)))
    out = dict(status='exact rational positivity and finite-cluster perturbation bound',
               physical_dimension=9, cells=3, n=2, sector='even charged-head invariant sector',
               carrier_reference_a=str(a), carrier_gap_lower=str(mu),
               exact_positive_LDL_pivots=[str(x) for x in pivots],
               clock_trial_energy=str(trial_energy), clock_gap_lower=str(clock_gap_lower),
               finite_g_charged_cell_gap_lower=str(charged_gap_lower),
               zero_port_even_sector_gap_lower=str(even_gap_lower),
               port_norm='sqrt(2), exact on this M3 sector with n>=1',
               readout_operator_norm_upper=str(6*chi), rows=rows,
               scope='64-dimensional finite-M3 code band only. No global-sector selection or thermodynamic spectral contour.')
    (Path(__file__).with_suffix('.json')).write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({key:out[key] for key in ('zero_port_even_sector_gap_lower','rows','scope')},indent=2))


if __name__ == '__main__':
    main()
