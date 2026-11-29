"""Independent corner verification of the n=5 physical-field trace exclusions."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

from algebraic_n5 import cubic_clock
from physical import carrier_hopping, inverse, onsite_matrix


def check():
    root = Path(__file__).resolve().parent.parent
    anchors = json.loads((root/'continuation/trace_exclusion.json').read_text())['anchors']
    weights, _, dw = cubic_clock(180)
    report = {}
    for m, records in anchors.items():
        mat = inverse(carrier_hopping(5, F(m)))
        norm = max(sum(abs(v) for v in row) for rows in [mat, list(zip(*mat))] for row in rows)
        results = []
        for entry in records:
            params = entry['physical_field_coordinates']
            values = list(map(F, params['centre']))
            radius = F(params['excluded_closed_max_norm_radius'])
            corners = []
            for s in product([-1, 1], repeat=4):
                e_l, e_r, k_l, k_r = [v+h*radius for v, h in zip(values, s)]
                mu, eta = e_r, e_l-e_r
                M = onsite_matrix(weights, mu, eta, [k_l, 0], [k_r, 0])
                trace = sum(mat[i][j]*M[j][i][0] for i in range(5) for j in range(5))
                # |tr(S dM)|<=5||S||_2 ||dM||_2, including both field columns.
                error = 5*norm*6*dw*(abs(eta)+2*(abs(k_l)+abs(k_r)))
                corners.append((trace-error, trace+error))
            lower, upper = min(x for x, _ in corners), max(y for _, y in corners)
            assert lower > 10 or upper < -10
            results.append(dict(radius=str(radius), real_trace_sign=1 if lower > 0 else -1,
                                minimum_absolute_real_trace_lower=str(min(abs(lower), abs(upper))),
                                lower_decimal=float(min(abs(lower), abs(upper)))))
        report[m] = results
    return report


if __name__ == '__main__':
    Path(__file__).with_suffix('.json').write_text(json.dumps(check(), indent=2)+'\n')
