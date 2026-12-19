"""Normalize strip and ring measurements to rational matrix inputs."""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
STRIP = HERE.parent/"qubit_energy_vertex_20261219"
RING = HERE.parent/"centred_stress_20261219"
sys.path.insert(0, str(STRIP))
from strip_ring import direct
from flux_fit import read, SETS
from power_fit import oriented
from power_test import read as load_ring


def observed(L, m, parity="even", geometry="joint", selection="all"):
    raw = read(STRIP/("flux_"+parity+"256.csv"))
    strip = list(direct(raw, SETS[selection]))
    group, _ = load_ring(RING/"powers", L, 1783, check=False)
    powers = oriented(group, L, m)
    return inputs(strip, powers, geometry)


def inputs(strip, powers, geometry):
    index = {"positive": 0, "negative": 1, "joint": None}[geometry]
    # The matrix units are fixed at S_k = 8*(1/8)**(k-1) F V**(1-k) F^t.
    measured = []
    for j, (A, U) in enumerate(strip):
        if index is None or j == index:
            base = 2*j if index is None else 0
            measured.extend([(0, base, 64*U), (1, base, 8*A)])
    for k, T in enumerate(powers, start=3):
        if index is not None:
            i = slice(2*index, 2*index+2)
            T = T[i, i]
        measured.append((k, 0, T*(8.**(2-k))))
    return (4 if index is None else 2), measured


def rounded(measurements, scale=10**12):
    return [(k, i, np.rint(.5*(T+T.T)*scale).astype(np.int64))
            for k, i, T in measurements]
