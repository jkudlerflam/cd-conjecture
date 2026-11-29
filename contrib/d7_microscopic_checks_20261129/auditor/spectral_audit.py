"""Tensor two literal one-cell spectra to evaluate the finite-g port resolvent.

The only project-local import is the auditor's rational Green recurrence.
Direct multiprecision subtraction is intentionally independent of the stable
resolvent-identity implementation used in the team's main two-cell calculation.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import time

import mpmath as mp
import numpy as np
from green_audit import actual_hopping


def mpfrac(x):
    return mp.mpf(x.numerator)/x.denominator


def cell_spectra(n, mass, g, bits, charges):
    states = defaultdict(list)
    for b, head, j in product(bits, ("A", "B"), range(n+1)):
        q = 2*sum(b) + (1 if head == "B" else -1)
        if q in charges:
            states[q].append((b, head, j))
    eigensystems = {}
    residual, gram = mp.mpf(0), mp.mpf(0)
    for q, words in states.items():
        index = {word: i for i, word in enumerate(words)}
        h = mp.eye(len(words))*mass
        for i, (b, head, j) in enumerate(words):
            if j < n:
                moved = index[b, head, j+1]
                h[moved, i] = h[i, moved] = 1 if head == "A" and b[j] else -1
                if head == "A" and b[j]:
                    changed = b[:j] + (0,) + b[j+1:]
                    flipped = index[changed, "B", j]
                    h[flipped, i] = h[i, flipped] = g
        w, v = mp.eigsy(h)
        residual = max(residual, max(abs(x) for x in h*v - v*mp.diag(w)))
        gram = max(gram, max(abs(x) for x in v.T*v - mp.eye(len(words))))
        assert w[0] > 0
        eigensystems[q] = (index, w, v)
    return eigensystems, residual, gram


def port(n, mass, g, max_occupation):
    bits = list(product((0, 1), repeat=n))
    payload = [l+r for l, r in product(bits, repeat=2) if sum(l)+sum(r) <= max_occupation]
    # Local charge is exact inside the lambda=0 active resolvent. A port
    # need only conserve the sum of the two cell charges.
    source = defaultdict(list)
    for j, b in enumerate(payload):
        left, right = b[:n], b[n:]
        for hl, hr, sign in (("B", "A", 1), ("A", "B", -1)):
            ql = 2*sum(left) + sign
            qr = 2*sum(right) - sign
            source[ql, qr].append((j, sign, (left, hl, n), (right, hr, 0)))
    charges = {q for pair in source for q in pair}
    cells, eig_res, local_gram = cell_spectra(n, mass, g, bits, charges)
    kernel = mp.matrix(len(payload))
    source_gram = mp.matrix(len(payload))
    for (ql, qr), ports in source.items():
        il, wl, vl = cells[ql]
        ir, wr, vr = cells[qr]
        modes = list(product(range(len(wl)), range(len(wr))))
        density = [1/(wl[a]+wr[b]) for a, b in modes]
        waves = {}
        for j, sign, left, right in ports:
            waves[j] = [sign*vl[il[left], a]*vr[ir[right], b] for a, b in modes]
        for j, wave in waves.items():
            weighted = [x*d for x, d in zip(wave, density)]
            for k, other in waves.items():
                if k <= j:
                    value = mp.fdot(weighted, other)
                    overlap = mp.fdot(wave, other)
                    kernel[j, k] -= value
                    source_gram[j, k] += overlap
                    if j != k:
                        kernel[k, j] -= value
                        source_gram[k, j] += overlap
    error = max(abs(x) for x in source_gram - 2*mp.eye(len(payload)))
    return kernel, payload, dict(cell_eigen_residual=float(eig_res),
                                 cell_gram_error=float(local_gram),
                                 two_branch_source_gram_error=float(error),
                                 active_cell_charge_dimensions={q: len(w) for q, (_, w, _) in cells.items()})


def fock_reduction(mat, payload):
    index = {bits: i for i, bits in enumerate(payload)}
    orbitals = len(payload[0])
    singles = [index[tuple(int(s == i) for s in range(orbitals))] for i in range(orbitals)]
    h = np.array([[mat[i, j] for j in singles] for i in singles]) - mat[0, 0]*np.eye(orbitals)
    remainder = mat - mat[0, 0]*np.eye(len(payload))
    for j, bits in enumerate(payload):
        for b, occ in enumerate(bits):
            if not occ:
                continue
            mid = bits[:b] + (0,) + bits[b+1:]
            for a, occupied in enumerate(mid):
                if not occupied:
                    target = mid[:a] + (1,) + mid[a+1:]
                    sign = (-1)**(sum(bits[:b])+sum(mid[:a]))
                    remainder[index[target], j] -= sign*h[a, b]
    return h, float(np.max(np.abs(np.linalg.eigvalsh(remainder))))


def bloch(h, n, g_label):
    if n != 3:
        raise ValueError("This diagnostic uses the November 28 n=3 exact seed.")
    m = np.diag([-.025212, -.033668, -.042124]).astype(complex)
    for i, v in enumerate([-.022573+.000002j, .012062+.000004j]):
        m[i, i+1], m[i+1, i] = v, v.conjugate()
    m += h[:n, :n] + h[n:, n:]
    t = h[:n, n:]
    # Recover the degree-6 tangent polynomial by interpolating 7 real values.
    # Multiprecision evaluation includes the finite-g matrix rounded to binary64;
    # this diagnostic is cross-checked against its actual eigenpairs below.
    nodes = list(range(-n, n+1))
    vals = []
    mm = mp.matrix([[mp.mpc(complex(x)) for x in row] for row in m])
    tt = mp.matrix([[mp.mpf(float(x)) for x in row] for row in t])
    for u in nodes:
        pmat = (1+u*u)*mm+(1+mp.j*u)**2*tt+(1-mp.j*u)**2*tt.T
        vals.append(mp.re(mp.det(pmat)))
    vander = mp.matrix([[mp.mpf(u)**j for j in range(2*n+1)] for u in nodes])
    coeff = mp.lu_solve(vander, mp.matrix(vals))
    candidate = np.polynomial.polynomial.polyroots([float(x) for x in coeff])
    roots = []
    for u in candidate:
        if abs(u.imag) > 1e-9:
            continue
        k = float(2*np.arctan(u.real))
        z = np.exp(1j*k)
        evals, vecs = np.linalg.eigh(m+z*t+z.conj()*t.T)
        a = np.argmin(abs(evals))
        dh = 1j*(z*t-z.conj()*t.T)
        slope = float(np.vdot(vecs[:, a], dh@vecs[:, a]).real)
        roots.append(dict(k=k, slope=slope, energy_residual=float(abs(evals[a]))))
    roots.sort(key=lambda r: r["k"])
    products = [np.exp(1j*(a["k"]+b["k"])) for a, b in combinations_with_replacement(roots, 2)]
    chords = [abs(products[i]-products[j]) for i in range(len(products)) for j in range(i)]
    return dict(g=g_label, roots=roots, pair_chord=float(min(chords)) if chords else None)


def evaluate(g_text, digits, max_occupation, collect_bands, n, mass, t, scalar):
    with mp.workdps(digits):
        g = mp.mpf(g_text)
        kernel, payload, checks = port(n, mpfrac(mass), g, max_occupation)
        # Keep the whole O(1) scalar until after spectral reconstruction; only
        # then subtract it at working precision and divide by g².
        bmat = (kernel - mpfrac(scalar)*mp.eye(len(payload)))/g**2
        reduced = np.array(bmat.tolist(), dtype=float)
        h, remainder_norm = fock_reduction(reduced, payload)
        leading = np.zeros_like(h)
        leading[:n, n:] = t
        leading[n:, :n] = t.T
        assert max(checks[k] for k in ("cell_eigen_residual", "cell_gram_error",
                                      "two_branch_source_gram_error")) < 10**(-digits+6)
        out = dict(g=g_text, digits=digits, payload_columns=len(payload), **checks,
                   delta_one_body=(h-leading).tolist(), nonquadratic_norm=remainder_norm,
                   vacuum_normalized_scalar=float(bmat[0, 0]))
        if collect_bands:
            out["bloch"] = bloch(h, n, g_text)
        return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=3)
    parser.add_argument("--g", nargs="+", default=[".001", ".01"])
    parser.add_argument("--digits", type=int, default=50)
    parser.add_argument("--repeat-digits", type=int, default=35)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    started = time.monotonic()
    n, mass = args.n, F(2)
    t, scalar = actual_hopping(n, mass)
    t = np.asarray(t, dtype=float)
    rows = []
    for value in args.g:
        row = evaluate(value, args.digits, 2*n, n == 3, n, mass, t, scalar)
        repeat = evaluate(value, args.repeat_digits, 1, False, n, mass, t, scalar)
        convergence = np.max(np.abs(np.array(row["delta_one_body"])-np.array(repeat["delta_one_body"])))
        row["lower_precision_occupation_le_one"] = repeat
        row["one_body_binary64_difference_across_precisions"] = float(convergence)
        assert convergence < 5e-15
        rows.append(row)
    result = dict(scope="single open interface, exact in g at order lambda^2, all physical clock states",
                  normalization="t0=lambda^2*g^2*v0^4, cell momentum, zero-conversion scalar removed",
                  d=7, n=n, mass=str(mass), numpy=np.__version__, mpmath=mp.__version__, rows=rows,
                  elapsed_seconds=time.monotonic()-started)
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(dict(n=n, rows=len(rows), seconds=result["elapsed_seconds"])), flush=True)


if __name__ == "__main__":
    main()
