"""Numerically integrate the half-line boundary resolvent at threshold."""

import cmath
from fractions import Fraction as F
import json
import math


def integrands(x, w):
    # omega = 2w[x/(1-x)]² resolves the square-root threshold at omega=0.
    if x == 0:
        return 0., 1. / (math.pi * w ** 3)
    if x == 1:
        return 0., 0.
    omega = 2 * w * (x / (1 - x)) ** 2
    z = complex(2 * w, omega)
    # Outgoing square-root branch in c=1/(z-w²c). The reciprocal form
    # is stable at large frequency. Each extra path step multiplies by wc.
    c = 2 / (z + cmath.sqrt(z * z - 4 * w ** 2))
    derivative = 4 * w * x / (1 - x) ** 3
    endpoint = derivative * abs(c) ** 4 / math.pi
    trace = endpoint / (1 - abs(w * c) ** 4)
    return endpoint, trace


def simpson(panels, w):
    samples = [integrands(i / panels, w) for i in range(panels + 1)]
    weights = [1] + [4 if i % 2 else 2 for i in range(1, panels)] + [1]
    return [math.fsum(r[k] * weight for r, weight in zip(samples, weights)) / (3 * panels)
            for k in (0, 1)]


def main():
    output = []
    for w in (1., 1.5):
        truth = [(64 / (5 * math.pi) - 4) / w ** 3, 1 / (8 * w ** 3)]
        cases = []
        for panels in (128, 256, 512):
            result = simpson(panels, w)
            errors = [abs(x - y) for x, y in zip(result, truth)]
            cases.append({"panels": panels, "G00": result[0], "full_trace": result[1],
                          "absolute_errors": errors})
        assert max(cases[-1]["absolute_errors"]) < 1e-10
        output.append({"w": w, "a": 2 * w, "G00_formula": truth[0],
                       "trace_formula": truth[1], "frequency_quadrature": cases})
    pi_upper = 16 * sum(F((-1) ** j, (2 * j + 1) * 5 ** (2 * j + 1)) for j in range(5))
    pi_upper -= 4 * (F(1, 239) - F(1, 3 * 239 ** 3))
    assert pi_upper < F(355, 113)
    p = F(355, 113)
    assert 165 * p * p - 512 * p - 20 == F(-135, 12769)
    scaled_width = 2 * math.pi * math.sqrt((33 / 8 - 64 / (5 * math.pi)) / 8)
    print(json.dumps({"scope": "Numerical cross-check of closed-form half-line Gram integrals.",
                      "method": "Simpson quadrature of the stable boundary resolvent on positive frequencies.",
                      "dimensionless_width_coefficient": scaled_width,
                      "Machin_pi_upper_rational": str(pi_upper),
                      "cases": output}, indent=2))


if __name__ == "__main__":
    main()
