"""Reciprocal Cooper vertex from five contracted physical endpoint sources.

No 66 by 66 quartic kernel is constructed. The optional literal matrix is
only used after the independent answer has been obtained.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path
import time

import mpmath as mp
import numpy as np


def mpf(x):
    f = F(x)
    return mp.mpf(f.numerator)/f.denominator


def green_and_modes(data, cert, digits):
    n = data["n"]
    m = n+1
    with mp.workdps(digits):
        a = mpf(data["mass"])
        u = mp.matrix(m, m)
        levels = []
        for p in range(m):
            angle = mp.pi*(p+1)/(m+1)
            levels.append(a-2*mp.cos(angle))
            for j in range(m):
                u[j, p] = mp.sqrt(mp.mpf(2)/(m+1))*mp.sin((j+1)*angle)
        points = list(product(range(m), repeat=2))
        transform = mp.matrix([[u[i,p]*u[j,q] for p,q in points] for i,j in points])
        r = transform*mp.diag([1/(levels[p]+levels[q]) for p,q in points])*transform.T
        x = [r[m*n,j] for j in range(m*m)]
        t = mp.matrix([[-2*mp.fsum(x[i*m+h]*r[i*m+h,l*m+j]*x[l*m+j]
                                   for h,l in points) for j in range(n)] for i in range(n)])
        weights = [u[j,0]**2 for j in range(m)]
        mr = mp.matrix(n, n)
        assert F(data["kappaL"][1]) == F(data["kappaR"][1]) == 0
        for i in range(n):
            mr[i,i] = mpf(data["mu"])+mpf(data["eta"])*sum(weights[i+1:])
            if i+1 < n:
                mr[i,i+1] = mr[i+1,i] = (mpf(data["kappaL"][0])*sum(weights[i+2:])
                                           + mpf(data["kappaR"][0])*sum(weights[:i+1]))
        rows, modes = [], []
        for root in sorted((r for r in cert["roots"] if r["k"] > 0), key=lambda v:v["k"]):
            lo, hi = map(F, root["bracket"])
            q = mpf((lo+hi)/2)
            z = (1+mp.j*q)/(1-mp.j*q) if root["chart"]=="tan" else (q+mp.j)/(q-mp.j)
            h = mr+z*t+mp.conj(z)*t.T
            eig, vec = mp.eighe(h)
            branch = min(range(n), key=lambda i: abs(eig[i]))
            spin = vec[:,branch]
            assert branch == 0 and abs(eig[branch]) < mp.mpf("1e-34")
            dh = mp.j*(z*t-mp.conj(z)*t.T)
            speed = mp.re((spin.H*dh*spin)[0])
            sl, sh = map(F, root["physical_slope_interval"])
            assert mpf(sl)-mp.mpf("1e-33") < speed < mpf(sh)+mp.mpf("1e-33")
            wave = np.array([complex(spin[i]) for i in range(n)]+[complex(z*spin[i]) for i in range(n)])
            modes.append(wave)
            rows.append(dict(k=float(mp.arg(z)), certified_chart=root["chart"], physical_slope=float(speed),
                             centre_eigenvalue_residual=float(abs(eig[branch])),
                             other_band_gap=float(min(abs(eig[j]) for j in range(n) if j!=branch))))
        assert len(modes) == 5
        return np.array(r.tolist(), dtype=float), np.asarray(modes), rows, float(weights[0]**2)


def masks(q, modes):
    return [sum(1 << i for i in orbital) for orbital in combinations(range(modes), q)]


def contracted_k4(n, q, values, green):
    m = n+1
    position = list(product(range(m), repeat=2))
    modes = 2*n
    # h is a two-bit mask of A heads. The unmarked heads are B.
    states = [(h,b) for h in range(4) for b in range(1<<modes)
              if b.bit_count() == q-1+h.bit_count()]
    ix = {state:i for i,state in enumerate(states)}
    gauge = np.empty((len(states), m*m))
    conversions = [([], [], []) for _ in range(2)]
    for j, (h,b) in enumerate(states):
        for p, (left,right) in enumerate(position):
            parity = 0
            for c, pos in enumerate([left,right]):
                bit = 1 << (c*n+pos)
                active = bool(h & (1<<c))
                if active:
                    parity += (b & (((1<<pos)-1) << (c*n))).bit_count()
                if pos < n and active == bool(b & bit):
                    dest, source, clock = conversions[c]
                    dest.append(ix[h^(1<<c), b^bit])
                    source.append(j)
                    clock.append(p)
            gauge[j,p] = (-1)**parity
    edges = [tuple(np.array(part, dtype=int) for part in triple) for triple in conversions]
    y = np.zeros((len(states), m*m, values.shape[1]))
    for i, bits in enumerate(masks(q, modes)):
        y[ix[2,bits],n*m] = values[i]       # BA
        y[ix[1,bits],n*m] = -values[i]      # AB
    def propagate(v):
        d = gauge[:,:,None]
        return d*(green@(d*v))
    for _ in range(2):
        x = propagate(y)
        y = np.zeros_like(x)
        for dest, source, clock in edges:
            # At a fixed side the conversion is a partial matching.
            y[dest,clock] += x[source,clock]
    ry = propagate(y)
    mat = -y.reshape(-1,values.shape[1]).T @ ry.reshape(-1,values.shape[1])
    assert np.max(np.abs(mat-mat.T)) < 1e-12
    return mat, len(states)*m*m


def run(data, cert, digits):
    n = data["n"]
    assert cert["controls"] == data and cert["reciprocal"]
    green, waves, modes, alpha4 = green_and_modes(data, cert, digits)
    # Remove the common i from each +k,-k exterior product. Its matrix is
    # real antisymmetric, including the intercell phases of both orbitals.
    skew = np.array([2*np.imag(np.outer(w,w.conj())) for w in waves])
    i, j = np.triu_indices(2*n,1)
    pairs = skew[:,i,j].T
    vacuum, d0 = contracted_k4(n, 0, np.ones((1,1)), green)
    single, d1 = contracted_k4(n, 1, np.eye(2*n), green)
    projected, d2 = contracted_k4(n, 2, pairs, green)
    # For an antisymmetrized pair matrix C, the dGamma(single) overlap is
    # tr(C_a^T single C_b), and the identity overlap is <C_a,C_b>/2.
    one_overlap = np.array([[np.trace(a.T @ single @ b) for b in skew] for a in skew])
    result = projected-one_overlap+vacuum[0,0]*(pairs.T@pairs)
    return dict(n=n, digits=digits, alpha4=alpha4, charge_block_dimensions=[d0,d1,d2],
                channels=modes, signed_vertex=result.tolist(),
                convention="increasing +k, pair (+k,-k), intensive coefficient per g^2*t0",
                hermiticity_error=float(np.max(np.abs(result-result.T))),
                projector_gram_symmetry_error=float(np.max(np.abs(skew+skew.transpose(0,2,1))))), pairs


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("candidate", type=Path)
    ap.add_argument("certificate", type=Path)
    ap.add_argument("--reference", type=Path)
    ap.add_argument("--digits", type=int, default=65)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    start = time.monotonic()
    result, pairs = run(json.loads(args.candidate.read_text()), json.loads(args.certificate.read_text()), args.digits)
    if args.reference:
        raw = json.loads(args.reference.read_text())["cases"][0]
        w = np.array(raw["order4"]["quartic"]["real"])/raw["alpha4"]
        assert np.max(abs(np.array(raw["order4"]["quartic"]["imag"]))) < 1e-12
        compared = pairs.T@w@pairs
        error = float(np.max(abs(compared-np.array(result["signed_vertex"]))))
        result["independent_literal_W_projection_error"] = error
        assert error < 2e-13
    result["numpy"], result["mpmath"], result["seconds"] = np.__version__, mp.__version__, time.monotonic()-start
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(dict(seconds=result["seconds"], channels=len(result["channels"]))), flush=True)
