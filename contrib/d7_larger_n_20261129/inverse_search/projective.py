"""Triangular inversion of the four highest adjustable real harmonics.

The top four equations reduce to intersecting a real projective cubic
and quartic, at any n>=4. On a hyperboloid with one negative direction,
the physical sheet maps to the open unit disk. This script searches for
all real intersections numerically from three rotated Sylvester pencils,
and follows each recovered branch in carrier mass. Completeness is not
assumed when two floating resultants agree.
"""
import argparse
import json
from pathlib import Path
import time

import numpy as np
from numpy.polynomial import polynomial as poly
from scipy import fft, linalg, optimize, signal

from inverse import Inverse, calibration, literal_diagnostics, onsite


def multiply(p, q):
    return signal.convolve2d(p, q, mode="full")


def projected_harmonic(inv, order, basis_change):
    """Homogenize F_(n-order) in s=(1,t,u), x=B s/sqrt(1-t²-u²)."""
    h = np.zeros((3, 3))
    h[0, 0], h[2, 0], h[0, 2] = 1, -1, -1
    out = np.zeros((order + 1, order + 1))
    variables = [np.array([[b0, b2], [b1, 0.]]) for b0, b1, b2 in basis_change]
    for p, coeff in zip(inv.powers, inv.tab[-1 - order]):
        if not coeff:
            continue
        d = sum(p)
        assert d <= order and (order - d) % 2 == 0
        term = np.array([[coeff]])
        for _ in range((order - d) // 2):
            term = multiply(term, h)
        for var, e in zip(variables, p):
            for _ in range(e):
                term = multiply(term, var)
        out[:len(term), :term.shape[1]] += term
    return out / abs(out).max()


def sylvester(p, q):
    # p, q in ascending powers of the elimination variable.
    dp, dq = len(p) - 1, len(q) - 1
    a = np.zeros((dp + dq, dp + dq))
    for j in range(dq):
        a[j, j:j + dp + 1] = p
    for j in range(dp):
        a[j + dq, j:j + dq + 1] = q
    return a


def real_resultant_guesses(g, j):
    # At total degrees 3 and 4 the resultant has degree <=12 in t.
    degree, points = 12, 32
    nodes = np.cos(np.pi * (np.arange(points) + .5) / points)
    sampled = np.array([linalg.det(sylvester(poly.polyval(t, g), poly.polyval(t, j)))
                        for t in nodes])
    cheb = fft.dct(sampled / max(abs(sampled)), type=2) / points
    cheb[0] /= 2
    projections = np.polynomial.chebyshev.chebroots(cheb[:degree + 1])
    guesses = []
    for t in projections:
        if abs(t.real) >= 1.01 or abs(t.imag) > .02:
            continue
        t = t.real
        for p in (g, j):
            for u in poly.polyroots(poly.polyval(t, p)):
                if abs(u.imag) < .1 and t*t + u.real*u.real < 1.02:
                    guesses.append([t, u.real])
    return guesses, max(abs(cheb[degree + 1:]))


def harmonic_branches(inv):
    p, row = inv.powers, inv.tab[-3]
    unit = np.eye(4, dtype=int)
    c = row[inv.zero_col]
    q = np.array([[row[np.all(p == a + b, axis=1)][0] / (1 + int(i != k))
                   for i, a in enumerate(unit)] for k, b in enumerate(unit)])
    eig, axes = linalg.eigh(inv.kernel.T @ q @ inv.kernel / c)
    if not (eig[0] < 0 < eig[1]):
        return [], dict(quadric_eigenvalues=eig.tolist(), supported_signature=False)
    b0 = (inv.kernel @ axes) / np.sqrt(abs(eig))[None, :]
    candidates, pencil_counts, tails = [], [], []
    for theta in (0., .5583, 1.218):
        ct, st = np.cos(theta), np.sin(theta)
        rotation = np.array([[1., 0., 0.], [0., ct, st], [0., -st, ct]])
        b = b0 @ rotation
        g, j = (projected_harmonic(inv, order, b) for order in (3, 4))
        deriv = [[poly.polyder(a, axis=ax) for ax in (0, 1)] for a in (g, j)]
        def equations(y):
            return np.array([poly.polyval2d(*y, a) for a in (g, j)])

        def jac(y):
            return np.array([[poly.polyval2d(*y, a) for a in row] for row in deriv])

        seeds, tail = real_resultant_guesses(g, j)
        tails.append(tail)
        found = set()
        for guess in seeds:
            fit = optimize.root(equations, guess, jac=jac, tol=1e-11)
            y = fit.x
            h = 1 - np.dot(y, y)
            if max(abs(equations(y))) > 2e-9 or h < 1e-10:
                continue
            x = b @ np.r_[1., y] / np.sqrt(h)
            # Orient by the dominant diagonal/LL/RR control, then identify
            # relative to a previously found vector using both projective signs.
            imax = np.argmax(abs(x))
            x *= np.sign(x[imax])
            matched = next((k for k, old in enumerate(candidates)
                            if min(linalg.norm(x - old), linalg.norm(x + old))
                            < 1e-4 * (1 + linalg.norm(x))), None)
            if matched is None:
                matched = len(candidates)
                candidates.append(x)
            found.add(matched)
        pencil_counts.append(len(found))
    return candidates, dict(quadric_eigenvalues=eig.tolist(), supported_signature=True,
                            pencil_counts=pencil_counts, normalized_cheb_tails=tails)


def direct_rows(inv, x):
    # Four highest adjustable F ratios, scaled by their global coefficient norms.
    rows = np.arange(inv.n - 4, inv.n)
    scale = inv.scales[rows]
    def fun(v):
        return (inv.tab[rows] @ inv.monomials(v)) / scale
    def jac(v):
        return (inv.dtab[rows] @ inv.monomials(v)) / scale[:, None]
    opt = optimize.root(fun, x, jac=jac, tol=2e-12)
    v = opt.x
    error = max(abs(fun(v)))
    f = inv.tab @ inv.monomials(v)
    return v, f, float(error)


def prepare(mass, n):
    inv = Inverse(n, mass)
    directions, info = harmonic_branches(inv)
    records = []
    for x in directions:
        v, f, norm_err = direct_rows(inv, x)
        ratios = f / inv.lead
        # For comparisons and continuation, use sign of mu first. In n=5
        # reversing all four controls reverses F0 and leaves its roots reflected.
        if v[0] < 0:
            v = -v
            ratios *= np.array([(-1)**(n-j) for j in range(n + 1)])
        records.append(dict(x=v.tolist(), real_controls=(v * inv.scale).tolist(),
                            ratios=ratios.tolist(), scaled_error=norm_err))
    return inv, records, info


def follow_bracket(n, left, right, maxsteps=70):
    """Track a putative n=5 F0 sign change, rejecting branch jumps."""
    ml, xl, fl = left
    mr, xr, fr = right
    if fl * fr >= 0:
        return None
    best = None
    for _ in range(maxsteps):
        m = (ml + mr) / 2
        if m == ml or m == mr:
            break
        inv = Inverse(n, m)
        expected = (xl + xr) / 2
        v, f, err = direct_rows(inv, expected)
        if err > 1e-10 or linalg.norm(v - expected) > .15 * (1 + linalg.norm(expected)):
            return dict(status="branch_validation_failed", mass=m, scaled_error=err)
        ratio = f[0] / inv.lead
        if best is None or abs(ratio) < abs(best[2]):
            best = (m, v, float(ratio), f / inv.lead, inv)
        if abs(ratio) < .01:
            break
        if ratio * fl > 0:
            ml, xl, fl = m, v, ratio
        else:
            mr, xr, fr = m, v, ratio
    if best is None:
        return None
    m, x, f0, ratios, inv = best
    controls = inv.scale * x
    obs = literal_diagnostics(inv.t, onsite(inv.basis, controls), samples=2048)
    return dict(status="refined", mass=m, real_controls=controls.tolist(), f0=f0,
                ratios=ratios.tolist(), **obs,
                best_chiral=inv.chiral_candidates(x, obs["count"] == 2*n))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, choices=(4,5), default=5)
    p.add_argument("--masses", type=float, nargs="+", required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    start = time.monotonic()
    out = dict(n=args.n, calibration=calibration(), masses=[], brackets=[])
    last_mass, previous = None, []
    for mass in sorted(set(args.masses)):
        inv, records, info = prepare(mass, args.n)
        summary = dict(mass=mass, normalized_detT=inv.lead, hopping_norm=inv.scale,
                       branches=records, projective=info)
        if args.n == 4 and records:
            # Evaluate each branch on the physical Hermitian symbol.
            for rec in records:
                obs = literal_diagnostics(inv.t, onsite(inv.basis, rec["real_controls"]))
                rec["physical_count"] = obs["count"]
        if previous and records and args.n == 5:
            a = np.array([rec["x"] for rec in previous])
            b = np.array([rec["x"] for rec in records])
            cost = np.array([[linalg.norm(x-y)/(1+linalg.norm(x)+linalg.norm(y))
                              for y in b] for x in a])
            old, new = optimize.linear_sum_assignment(cost)
            for i, j in zip(old, new):
                l = last_mass, a[i], previous[i]["ratios"][0]
                r = mass, b[j], records[j]["ratios"][0]
                if cost[i, j] < .22 and l[-1] * r[-1] < 0:
                    res = follow_bracket(args.n, l, r)
                    out["brackets"].append(dict(left=[last_mass, int(i)], right=[mass, int(j)],
                                                cost=cost[i,j], refinement=res))
        out["masses"].append(summary)
        out["elapsed_seconds"] = time.monotonic() - start
        args.output.write_text(json.dumps(out, indent=2) + "\n")
        print(json.dumps({"mass": mass, "branches": len(records), "pencils": info.get("pencil_counts"),
                          "new_brackets": len(out["brackets"]),
                          "elapsed":out["elapsed_seconds"]}), flush=True)
        previous, last_mass = records, mass


if __name__ == "__main__":
    main()
