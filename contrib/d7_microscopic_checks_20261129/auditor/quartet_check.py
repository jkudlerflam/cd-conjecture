"""Audit the quartet phases with real Pfaffians and the Born element with literal K4.

The signed-return Taylor matrices here come from the coefficient researcher.
The endpoint signs, whole real-axis root tracking and Fock vertex contraction
use independent methods. Finite-g carrier inputs were separately checked by
the tensor-product spectral audit.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from pfaffian_band import evalp, physical_matrices, polynomials, unit_circle

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE/"finite"))
import rational_conversion as rc


def approximant(n, coeff, g, mr, mi):
    h = [[sum(g**(2*j)*a[i][k] for j, a in enumerate(coeff))
          for k in range(2*n)] for i in range(2*n)]
    m = [[mr[i][j]+h[i][j]+h[n+i][n+j] for j in range(n)] for i in range(n)]
    t = [row[n:] for row in h[:n]]
    return m, mi, t


def interval_roots(n, mats, broad, tail, indices):
    mr, mi, t = mats
    p, _, den = polynomials(*mats)
    # Maximum physical norm of the truncated symbol on the real axis.
    mnorm = max(sum(abs(x)+abs(y) for x,y in zip(rx, ry)) for rx,ry in zip(mr, mi))
    tnorm = max(sum(map(abs, row)) for matrix in (t, zip(*t)) for row in matrix)
    bnorm = mnorm+2*tnorm
    narrow = []
    gaps = []
    centers = []
    for a, b in broad:
        sa, sb = evalp(p, a), evalp(p, b)
        assert sa*sb < 0
        for _ in range(65):
            m = (a+b)/2
            v = evalp(p, m)
            assert v
            if (v > 0) == (sa > 0):
                a, sa = m, v
            else:
                b, sb = m, v
        center = (a+b)/2
        centers.append(center)
        radius = F(1, 10**13)
        low, high = center-radius, center+radius
        assert evalp(p, low)*evalp(p, high) < 0
        for q in (low, high):
            det_abs = abs(evalp(p, q))/(den*(1+q*q))**n
            gaps.append(det_abs/bnorm**(n-1))
        narrow.append((low, high))
    assert len(narrow) == 2*n and min(gaps) > 2*tail
    phase_re, phase_im = F(1), F(0)
    error = F(0)
    for k, idx in enumerate(indices):
        lo, hi = narrow[idx]
        a, b = unit_circle((lo+hi)/2)
        if k >= 2:
            b = -b
        phase_re, phase_im = phase_re*a-phase_im*b, phase_im*a+phase_re*b
        error += hi-lo
    assert phase_re > error and abs(phase_im) > error
    return centers, dict(imag_bounds=[float(phase_im-error), float(phase_im+error)],
                         real_lower=float(phase_re-error), true_bloch_tail=float(2*tail),
                         box_min_singular_value_lower=float(min(gaps)))


def born(n, centers, mats, raw, indices):
    # The 2-payload projector for mode pair (i,j), before normalization,
    # is A†(P_i tensor P_j)A. Columns of A are |a,b>-|b,a>, a<b.
    mr, mi, t = mats
    m = np.array(mr, dtype=float)+1j*np.array(mi, dtype=float)
    t = np.array(t, dtype=float)
    projectors = []
    for i in indices:
        a, b = unit_circle(centers[i])
        z = complex(float(a), float(b))
        eig, basis = np.linalg.eigh(m+z*t+z.conjugate()*t.T)
        u = basis[:, int(np.argmin(abs(eig)))]
        wave = np.concatenate((u, z*u))
        projectors.append(np.outer(wave, wave.conjugate()))
    modes = 2*n
    pairs = list(combinations(range(modes), 2))
    anti = np.zeros((modes**2, len(pairs)))
    for i, (a, b) in enumerate(pairs):
        anti[a*modes+b, i], anti[b*modes+a, i] = 1., -1.
    pl = anti.T@np.kron(projectors[0], projectors[1])@anti
    pr = anti.T@np.kron(projectors[2], projectors[3])@anti
    quartic = raw["order4"]["quartic"]
    w = (np.array(quartic["real"])+1j*np.array(quartic["imag"]))/raw["alpha4"]
    value2 = np.trace(w@pl@w@pr)
    assert abs(value2.imag) < 1e-15 and value2.real > 0
    return float(np.sqrt(value2.real))


def audit(record):
    n = record["n"]
    count = 7 if n == 3 else 6
    gap = F(3, 4) if n == 3 else F(1, 2)
    coeff = rc.Carrier(n).coefficients(count)
    if n == 3:
        m = json.loads(rc.N3.read_text())["M"]
        mr, mi = ([[F(x) for x in row] for row in m[key]] for key in ("real", "imag"))
    else:
        mr, mi, _ = physical_matrices(json.loads(rc.N4.read_text()))
    broad = [(F(a), F(b)) for a,b in record["fixed_boxes_t"]]
    idx = record["zero_based_sorted_root_indices"]
    gl, gh = F(record["g_lo"]), F(record["g_hi"])
    results = []
    for g in [gl, (gl+gh)/2, gh]:
        mats = approximant(n, coeff, g, mr, mi)
        tail = 2*g**(2*count)*(2/gap)**(2*count+2)/(gap-2*g)
        centers, row = interval_roots(n, mats, broad, tail, idx)
        if g == (gl+gh)/2:
            rel = "literal/literal_projection.json" if n == 3 else "four/n4_order4.json"
            raw = json.loads((BASE/"data"/rel).read_text())["cases"][0]
            row["literal_Born_vertex_abs_per_g_squared"] = born(n, centers, mats, raw, idx)
        results.append(dict(g=str(g), **row))
    assert results[0]["imag_bounds"][1]*results[2]["imag_bounds"][0] < 0
    return dict(n=n, rows=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = [audit(r) for r in json.loads((BASE/"finite/quartet_collisions.json").read_text())]
    args.output.write_text(json.dumps(result, indent=2)+"\n")
