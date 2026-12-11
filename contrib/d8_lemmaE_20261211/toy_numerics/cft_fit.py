"""Finite-size CFT fits shared by the analysis scripts.  [numerical]

v_J   = J (E_{k=2pi/J} - E_0) / (2 pi)       (current mode, x = 1 exactly)
v_inf : fit v_J = v + a/J^2 on the two largest J
Casimir: E0(J) = e0 J - A/J + B/J^3 on consecutive triples of even J,
c = 6 A / (pi v_inf).
"""
import numpy as np


def velocity(Js, E0, Ek1):
    Js = np.asarray(Js, float)
    vJ = Js * (np.asarray(Ek1) - np.asarray(E0)) / (2 * np.pi)
    if len(Js) >= 2:
        X = np.vstack([np.ones(2), 1 / Js[-2:] ** 2]).T
        v, a = np.linalg.solve(X, vJ[-2:])
    else:
        v = vJ[-1]
    return vJ, float(v)


def casimir_c(Js, E0, v):
    """c from consecutive triples (J1,J2,J3); returns list of (J3, c, e0)."""
    Js = np.asarray(Js, float)
    E0 = np.asarray(E0, float)
    out = []
    for i in range(len(Js) - 2):
        J3 = Js[i:i + 3]
        X = np.vstack([J3, -1 / J3, 1 / J3 ** 3]).T
        e0, A, B = np.linalg.solve(X, E0[i:i + 3])
        out.append((int(J3[-1]), float(6 * A / (np.pi * v)), float(e0)))
    # two-parameter version (no 1/J^3), pairs
    out2 = []
    for i in range(len(Js) - 1):
        J2 = Js[i:i + 2]
        X = np.vstack([J2, -1 / J2]).T
        e0, A = np.linalg.solve(X, E0[i:i + 2])
        out2.append((int(J2[-1]), float(6 * A / (np.pi * v)), float(e0)))
    return out, out2
