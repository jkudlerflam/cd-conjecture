"""Search n=5 for four prescribed reciprocal cosine roots.

The four constraints are F0=F1=F2=0, F3=F5. They yield a free F4
and D(k) = 2 det(T) (2 cos(k) + F4/F5) T4(cos(k)). Eliminating
the radial scale gives a projective (3,4,5) intersection in P^3.
Computed roots and ranks here are numerical.
"""
import argparse
from collections import defaultdict
import itertools
import json
from pathlib import Path
import time

import numpy as np
from scipy import linalg, optimize

from inverse import Inverse, calibration, literal_diagnostics, onsite


def exponents(d):
    return [(i, j, k, d-i-j-k) for i in range(d+1)
            for j in range(d-i+1) for k in range(d-i-j+1)]


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def multiply(a, b):
    out = defaultdict(float)
    for m, c in a.items():
        for p, v in b.items():
            out[add(m,p)] += c*v
    return out


def homogeneous_forms(inv):
    unit = np.eye(4, dtype=int)
    q = np.array([[inv.tab[3, np.all(inv.powers == x + y, axis=1)][0]/(1 + int(i!=j))
                   for i, x in enumerate(unit)] for j, y in enumerate(unit)])
    c = inv.tab[3, inv.zero_col] - inv.lead
    eig, axes = linalg.eigh(q/c)
    basis = axes / np.sqrt(abs(eig))
    hh = {tuple(2*u):-np.sign(e) for u,e in zip(unit,eig)}
    variables = [{tuple(u):v for u,v in zip(unit,b)} for b in basis]
    out = []
    for row, degree in ((2,3), (1,4), (0,5)):
        form = defaultdict(float)
        for p, coeff in zip(inv.powers, inv.tab[row]):
            if not coeff:
                continue
            term = {(0, 0, 0, 0):coeff}
            for _ in range((degree-sum(p))//2):
                term = multiply(term, hh)
            for k in range(4):
                for _ in range(p[k]):
                    term = multiply(term, variables[k])
            for mon, val in term.items():
                form[mon] += val
        norm = max(abs(v) for v in form.values())
        out.append({m:v/norm for m,v in form.items()})
    return basis, eig, out


def projective_seeds(forms, seed):
    mons = exponents(10)
    where = {m:i for i,m in enumerate(mons)}
    rows = []
    for form, d in zip(forms, (3,4,5)):
        for p in exponents(10-d):
            r = np.zeros(len(mons))
            for m,c in form.items():
                r[where[add(p,m)]] = c
            rows.append(r)
    mac = np.asarray(rows)
    # The three defining homogeneous forms produce known syzygies. With
    # regular intersection their degree-10 quotient has dimension 60.
    weights = linalg.norm(mac,axis=0)
    weights[weights==0] = 1
    _, singular, vh = linalg.svd(mac/weights, full_matrices=True)
    rank = len(mons) - 60
    z, _ = linalg.qr(vh[rank:].T/weights[:,None], mode="economic")
    unit = np.eye(4, dtype=int)
    e9 = exponents(9)
    blocks = np.array([z[[where[add(p, u)] for p in e9]] for u in unit])
    left, common_sv, _ = linalg.svd(np.concatenate(blocks,axis=1), full_matrices=False)
    compressed = left[:, :60].T @ blocks
    rng = np.random.default_rng(seed)
    v, w = rng.normal(size=(2,4))
    mw = np.einsum("a,ajk->jk", w,compressed)
    mv = np.einsum("a,ajk->jk", v,compressed)
    _, vec = linalg.eig(mv, mw)
    guess = []
    for col in vec.T:
        wc = mw @ col
        if linalg.norm(wc) < 1e-14:
            continue
        y = np.array([np.vdot(wc, b @ col)/np.vdot(wc,wc) for b in compressed])
        y /= y[np.argmax(abs(y))]
        if max(abs(y.imag)) < .1:
            guess.append(y.real)
    return guess, dict(rows=mac.shape[0], columns=mac.shape[1], expected_rank=rank,
                       mac_singular_before_after=singular[rank-1:rank+1].tolist(),
                       shift_singular_before_after=common_sv[59:61].tolist(),
                       eigenvalue_seeds=len(guess))


def direct_fit(inv, guess):
    coeff = inv.tab[:4].copy() / inv.scales[:4,None]
    coeff[3,inv.zero_col] -= inv.lead/inv.scales[3]
    jacrows = inv.dtab[:4]/inv.scales[:4,None,None]
    def f(v):
        return coeff @ inv.monomials(v)
    def jac(v):
        return jacrows @ inv.monomials(v)
    fit = optimize.root(f, guess, jac=jac, tol=2e-12)
    return fit.x, float(max(abs(f(fit.x))))


def candidates(inv, seed):
    basis, eig, forms = homogeneous_forms(inv)
    guesses, info = projective_seeds(forms, seed)
    info["quadric_eigenvalues"] = eig.tolist()
    powers = np.array([m for f in forms for m in f])
    coef = np.zeros((3,len(powers)))
    offset = 0
    for i,f in enumerate(forms):
        n = len(f)
        coef[i,offset:offset+n] = list(f.values())
        offset += n
    def val(y):
        return coef @ np.prod(y**powers,axis=1)
    def grad(y):
        return np.array([coef @ (powers[:,j]*np.prod(y**np.maximum(0,powers-e),axis=1))
                         for j,e in enumerate(np.eye(4, dtype=int))]).T

    real = []
    for y in guesses:
        j = np.argmax(abs(y))
        k = [i for i in range(4) if i!=j]
        def expand(t):
            z = np.ones(4)
            z[k] = t
            return z
        fit = optimize.root(lambda t: val(expand(t)), y[k],
                            jac=lambda t:grad(expand(t))[:,k], tol=5e-12)
        y = expand(fit.x)
        h = -np.sign(eig) @ (y*y)
        if h < 1e-9 or max(abs(val(y))) > 1e-8:
            continue
        x, error = direct_fit(inv, basis @ y / np.sqrt(h))
        if error > 1e-9:
            continue
        x *= np.sign(x[0])
        if any(linalg.norm(x-u) < 1e-4*(1+linalg.norm(x)) for u in real):
            continue
        real.append(x)
    return real, info


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--masses", type=float, nargs="+", required=True)
    p.add_argument("--seed", type=int, default=3581)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    start = time.monotonic()
    out = dict(n=5, calibration=calibration(), masses={})
    for mass in args.masses:
        inv = Inverse(5,mass)
        xs, info = candidates(inv, args.seed)
        records = []
        for x in xs:
            f = inv.tab @ inv.monomials(x)
            m = onsite(inv.basis, x*inv.scale)
            obs = literal_diagnostics(inv.t,m,samples=1024)
            rec = dict(real_controls=(inv.scale*x).tolist(), harmonic_ratios=(f/inv.lead).tolist(),
                       real_count=obs["count"])
            if obs["count"] >= 8:
                rec["chiral"] = inv.chiral_candidates(x, True)
            records.append(rec)
        out["masses"][str(mass)] = dict(projective=info, branches=records)
        out["elapsed_seconds"] = time.monotonic()-start
        args.output.write_text(json.dumps(out,indent=2)+"\n")
        print(json.dumps(dict(mass=mass, real_multiplicities=[r["real_count"] for r in records],
                              rank_gap=info["mac_singular_before_after"],elapsed=out["elapsed_seconds"])),
              flush=True)


if __name__=="__main__":
    main()
