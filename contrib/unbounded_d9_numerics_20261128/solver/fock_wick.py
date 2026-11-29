"""Complete finite four-mode Fock extraction and Gaussian Wick reordering.

Input higher-body matrices have already had scalar/quadratic/quartic
pieces subtracted in arbitrary precision.  No scalar cancellation is
performed in double precision here.
"""
import itertools
import numpy as np
import scipy.linalg as la


def subsets(modes, degree):
    return list(itertools.combinations(range(modes), degree))


def lift(coefficient, degree, modes):
    bits = list(itertools.product((0, 1), repeat=modes))
    index = {bit: j for j, bit in enumerate(bits)}
    labels = subsets(modes, degree)
    out = np.zeros((len(bits), len(bits)), complex)
    for col, bit in enumerate(bits):
        for a, creation in enumerate(labels):
            for b, annihilation in enumerate(labels):
                value = coefficient[a, b]
                if value == 0:
                    continue
                target = list(bit); sign = 1; legal = True
                for j, add in [(j, False) for j in annihilation]+[(j, True) for j in reversed(creation)]:
                    if target[j] == add:
                        legal = False; break
                    sign *= (-1)**sum(target[:j]); target[j] = int(add)
                if legal:
                    out[index[tuple(target)], col] += sign*value
    return out


def all_coefficients(h, quartic, higher):
    modes = len(h); bits = list(itertools.product((0, 1), repeat=modes))
    index = {b: i for i, b in enumerate(bits)}
    coefficients = {1: h, 2: quartic}
    remaining = higher.copy()
    for degree in range(3, modes+1):
        labels = subsets(modes, degree)
        inds = [index[tuple(int(j in label) for j in range(modes))] for label in labels]
        C = remaining[np.ix_(inds, inds)].copy()
        coefficients[degree] = C
        remaining -= lift(C, degree, modes)
    return coefficients, float(la.norm(remaining, 2))


def reorder(coefficients, rho, output_degree):
    """Exterior-algebra cofactor expansion, including every higher degree."""
    modes = len(rho); k = output_degree
    labels = subsets(modes, k); index = {label: i for i, label in enumerate(labels)}
    out = np.zeros((len(labels), len(labels)), complex)
    for degree, C in coefficients.items():
        if degree < k:
            continue
        original = subsets(modes, degree)
        selected_positions = subsets(degree, k)
        for i, creation in enumerate(original):
            for j, annihilation in enumerate(original):
                value = C[i, j]
                if value == 0:
                    continue
                for left in selected_positions:
                    remaining_creation = [creation[t] for t in range(degree) if t not in left]
                    a = index[tuple(creation[t] for t in left)]
                    for right in selected_positions:
                        remaining_annihilation = [annihilation[t] for t in range(degree) if t not in right]
                        b = index[tuple(annihilation[t] for t in right)]
                        contraction = 1 if degree == k else la.det(rho[np.ix_(remaining_annihilation, remaining_creation)])
                        out[a, b] += (-1)**(sum(left)+sum(right))*value*contraction
    return out


def elementary_check():
    """n0*n1*n2 at rho=I/2 has one-body 1/4 and pair coefficient 1/2."""
    rho = .5*np.eye(3); coefficients = {3: np.ones((1, 1))}
    one = reorder(coefficients, rho, 1); two = reorder(coefficients, rho, 2)
    assert np.max(abs(one-.25*np.eye(3))) < 1e-15
    assert np.max(abs(two-.5*np.eye(3))) < 1e-15
    return True


def polynomial_shift_check():
    """Independent determinant expectation identity E(rho+delta)=E_Wick(delta)."""
    modes = 4; rng = np.random.default_rng(109)
    X = rng.normal(size=(modes, modes))+1j*rng.normal(size=(modes, modes))
    rho = .5*np.eye(modes)+.02*(X+X.conj().T)
    X = rng.normal(size=(modes, modes))+1j*rng.normal(size=(modes, modes))
    delta = .01*(X+X.conj().T)
    coefficients = {}
    for degree in range(1, modes+1):
        size = len(subsets(modes, degree))
        X = rng.normal(size=(size, size))+1j*rng.normal(size=(size, size))
        coefficients[degree] = X+X.conj().T

    def expectation(C, density, degree):
        if degree == 0:
            return C[0, 0]
        labels = subsets(modes, degree)
        return sum(C[i, j]*la.det(density[np.ix_(annihilation, creation)])
                   for i, creation in enumerate(labels) for j, annihilation in enumerate(labels))

    direct = sum(expectation(C, rho+delta, degree) for degree, C in coefficients.items())
    reorganized = sum(expectation(reorder(coefficients, rho, degree), delta, degree)
                      for degree in range(modes+1))
    error = float(abs(direct-reorganized))
    assert error < 1e-12*max(abs(direct), 1)
    return error
