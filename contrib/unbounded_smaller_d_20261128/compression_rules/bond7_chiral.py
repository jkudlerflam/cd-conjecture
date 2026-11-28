"""Literal seven-state bond for the chiral finite two-flavour seed.

All physical states and matrix units are listed here. The NumPy import is
needed only by full_bond; rules, parameters, and exact local checks use
the Python standard library. No logical matrix is inserted into the bond.
"""
from itertools import product
import math

LETTERS = ("L0", "L1", "R0", "R1", "W", "A", "B")
INDEX = {s: i for i, s in enumerate(LETTERS)}
CHARGE = {"L0": 0, "L1": 2, "R0": 0, "R1": 2, "W": 0, "A": -1, "B": 1}
HEADS = frozenset(("W", "A", "B"))


def directed_rules(g, lam, weak_scale, kappa):
    """(output pair, input pair, complex coefficient), before adding h.c.

    kappa multiplies |side1,side0><side0,side1| on each side. Hence the
    logical upper off-diagonal is +kappa times the projection profile.
    """
    result = []
    for bit in (0, 1):
        for head in ("W", "A", "B"):
            sign = (-1)**bit if head == "A" else 1
            result.append(((f"L{bit}", head), (head, f"R{bit}"), -sign))
    result += [
        (("B", "A"), ("W", "W"), lam),
        (("A", "B"), ("W", "W"), -lam),
        (("B", "R0"), ("A", "R1"), g),
    ]
    for side in ("L", "R"):
        result.append(((side + "1", side + "0"), (side + "0", side + "1"), weak_scale * kappa))
    return result


def onsite(Delta, nu, weak_scale, mu, eta):
    return {"L0": 0, "L1": weak_scale * (mu + eta),
            "R0": 0, "R1": weak_scale * mu, "W": nu,
            "A": nu + Delta, "B": nu + Delta}


def full_bond(*, Delta, nu, K, g, lam, weak_scale, mu, eta, kappa):
    import numpy as np
    d = len(LETTERS)
    h = np.zeros((d*d, d*d), dtype=complex)
    for out, inn, value in directed_rules(g, lam, weak_scale, kappa):
        row = INDEX[out[0]] * d + INDEX[out[1]]
        col = INDEX[inn[0]] * d + INDEX[inn[1]]
        h[row, col] += value
        h[col, row] += complex(value).conjugate()
    o = onsite(Delta, nu, weak_scale, mu, eta)
    for i, a in enumerate(LETTERS):
        for j, b in enumerate(LETTERS):
            h[i*d+j, i*d+j] += (o[a] + o[b]) / 2 + K * int(a.startswith("L") and b.startswith("R"))
    return h


def projected_profiles(n):
    v2 = [2 / (n + 2) * math.sin(math.pi * (j + 1) / (n + 2))**2 for j in range(n + 1)]
    return dict(
        left=[sum(v2[i+1:]) for i in range(n)],
        swap_left=[sum(v2[i+2:]) for i in range(n-1)],
        swap_right=[sum(v2[:i+1]) for i in range(n-1)],
        boundary_first=v2[-1] * sum(v2[1:]),
    )


def local_invariants():
    """Exhaustive four-site context check; enough for every NN transition."""
    rules = directed_rules(1, 1, 1, 1 + 1j)
    transitions = [(out, inn) for out, inn, _ in rules] + [(inn, out) for out, inn, _ in rules]
    violations = []
    for out, inn in transitions:
        assert sum(CHARGE[s] for s in out) == sum(CHARGE[s] for s in inn)
        assert sum(s in HEADS for s in out) == sum(s in HEADS for s in inn)
        for a, b in product(LETTERS, repeat=2):
            w1, w2 = (a,) + inn + (b,), (a,) + out + (b,)
            forbidden = lambda w: sum(w[i].startswith("L") and w[i+1].startswith("R") for i in range(3))
            if forbidden(w1) != forbidden(w2):
                violations.append((w1, w2))
    assert not violations
    return dict(physical_states=len(LETTERS), directed_matrix_units=len(transitions),
                checked_four_site_contexts=len(transitions) * len(LETTERS)**2,
                forbidden_pair_violations=len(violations), charge_violations=0, head_number_violations=0)


if __name__ == "__main__":
    import json
    print(json.dumps(dict(invariants=local_invariants(), n2=projected_profiles(2), n3=projected_profiles(3)), indent=2))
