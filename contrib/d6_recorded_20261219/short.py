"""Shorter hierarchy for the six-letter bond. Use the same letter ordering."""
import numpy as np
from model import LETTERS, SOFT, HARD, onsite, interaction, transitions as original

U = 1/4
H = 2


def price4(g, eta, nu):
    return U**2*(1+nu)-4.5-2*eta+(1+g*g)/H


def marker(t, g, eta, nu):
    return (1+2*U*t**2+price4(g, eta, nu)*t**4)/2


def transitions(g):
    new = {'v': (1, -2), 'p': (U**.5, -1), 'b': (U**.5, -1),
           'u': (U, 0), 'beta': (U**2, 4)}
    for ab, cd, z, k, name in original(g):
        amp, power = new.get(name, (1, k))
        yield ab, cd, z*amp, power, name


def bond(t, g, eta, nu):
    pairs = [a+b for a in LETTERS for b in LETTERS]
    price = marker(t, g, eta, nu)
    h = np.zeros((36, 36), complex)
    for j, ab in enumerate(pairs):
        h[j, j] = (.5*sum(onsite(x, price) for x in ab)+interaction(ab, eta)
                   + ((ab in SOFT)+H*(ab in HARD))*t**-4
                   + (ab == '0A')*U**2*t**4/(2*H))
    for ab, cd, coeff, power, _ in transitions(g):
        i, j = pairs.index(ab), pairs.index(cd)
        assert not h[i, j] and i != j
        h[j, i] = coeff*t**power
        h[i, j] = h[j, i].conjugate()
    return h
