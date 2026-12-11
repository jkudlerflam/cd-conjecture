"""Structured d=4 NN families.  Each generator yields (params, h, charges, Qfun)."""
import numpy as np
from clib import *


def E(a, b):
    m = np.zeros((4, 4), complex); m[a, b] = 1; return m


def su4_xxz(Delta=1.0, gamma_ps=None):
    """Anisotropic SU(4) exchange: sum_{a!=b} E^{ab} x E^{ba} + Delta sum_a E^{aa} x E^{aa}.
    gamma_ps: add the Perk-Schultz term i sin(g) sum_{a!=b} sign(a-b) E^{aa} x E^{bb} with Delta = cos g."""
    h = np.zeros((16, 16), complex)
    for a in range(4):
        for b in range(4):
            if a != b:
                h += np.kron(E(a, b), E(b, a))
            else:
                h += Delta * np.kron(E(a, a), E(a, a))
    if gamma_ps is not None:
        for a in range(4):
            for b in range(4):
                if a != b:
                    h += 1j * np.sin(gamma_ps) * np.sign(a - b) * np.kron(E(a, a), E(b, b))
    return herm(h)


def kk(a=0.25, b=0.25, DA=1.0, DB=1.0):
    """Kugel-Khomskii-type ladder: 4 (S_A.S_A' + a)(S_B.S_B' + b) with XXZ anisotropies; SU(4) swap at a=b=1/4, D=1
    (up to normalisation: swap = 4 (S.S+1/4)(T.T+1/4))."""
    SA = xxz(1.0, DA); SB = xxz(1.0, DB)   # = S.S with S = sigma/2 (XXZ)
    hA = ladder_bond(SA + a * I4, None); hB = ladder_bond(None, SB + b * I4)
    return 4 * hA @ hB


def gen_at_line():
    for lam in [-0.7, -0.4, 0.0, 0.4, 0.7071, 1.0, 1.3, 2.0]:
        yield dict(lam=lam), at_bond(lam), None, None


def gen_chiral():
    for lam in [0.0, 0.7071]:
        for phi in [np.pi / 16, np.pi / 8, np.pi / 4]:
            for f in [0.7, 1.0, 1.4]:
                al = [np.exp(1j * phi), lam, np.exp(-1j * phi)]
                be = [f, lam * f, f]
                yield dict(lam=lam, phi=round(phi, 4), f=f), clock_bond(al, be), None, None


def gen_su4xxz():
    for D in [-0.5, 0.0, 0.5, 0.8, 1.0, 1.2, 2.0]:
        yield dict(Delta=D), su4_xxz(D), None, None
    for g in [np.pi / 6, np.pi / 3]:
        yield dict(Delta=np.cos(g), gamma_ps=g), su4_xxz(np.cos(g), g), None, None


def gen_kk():
    for D in [1.0, 0.5, 0.0]:
        for a in [0.25, 0.5, 1.0]:
            yield dict(a=a, b=a, DA=D, DB=D), kk(a, a, D, D), None, None


def gen_ladder():
    """two XXZ legs + rung ZZ (U(1)xU(1)) or rung XX (U(1)) or plaquette ZZZZ."""
    for D in [0.0, 0.5]:
        for Jz in [0.5, 1.0, 2.0]:
            yield dict(D=D, rungZZ=Jz), ladder_bond(xxz(1, D), xxz(1, D), onsite=Jz * kron(Z, Z) / 4), None, None
        for Jp in [0.5, 1.0]:
            plaq = Jp * kron(Z, Z, Z, Z) / 16
            yield dict(D=D, plaqZZZZ=Jp), ladder_bond(xxz(1, D), xxz(1, D), inter=plaq), None, None
        for Jx in [0.2]:
            yield dict(D=D, rungXX=Jx), ladder_bond(xxz(1, D), xxz(1, D), onsite=Jx * (kron(X, X) + kron(Y, Y)) / 4), None, None


FAMILIES = dict(at_line=gen_at_line, chiral=gen_chiral, su4xxz=gen_su4xxz, kk=gen_kk, ladder=gen_ladder)
