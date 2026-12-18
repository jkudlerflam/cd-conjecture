"""Symbolic check of all nonresonant real shell costs through distance eight."""
import sys
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"qubit_graph_20261218"))
from weights import weights


q = sp.Symbol("q", real=True)
target = {
    2: sp.Integer(2),
    3: 2*(q-3)**2/3,
    4: (q-1)**2,
    5: (q*q-10*q+5)**2/3,
    6: (3*q-1)**2*(q*q-6*q+25)/12,
    7: (q**3-21*q*q+35*q-7)**2/(4*(5*q*q-18*q+21)),
    8: (q*q-6*q+1)**2/8,
}

for d in target:
    # The endpoint routine uses A_d instead of B_d in the last numerator.
    # Undo this via 1/c_d, working over the rational function field.
    c = sp.Integer(1)
    for _ in range(1, d):
        c = sp.cancel((c-q)/(1+c))
    result = sp.factor(weights(d, q, sp.cancel)[0]/c**2)
    assert sp.cancel(result-target[d]) == 0
    print(d, result)
