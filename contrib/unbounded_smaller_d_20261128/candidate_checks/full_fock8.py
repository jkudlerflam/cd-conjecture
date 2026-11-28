"""Literal padded two-cell resolvent through lambda^2 g^4.

Builds all physical words independently of the scalar graph formulas.
Numerical output concerns the exactly invariant frozen cell sector only.
The coefficients use lambda=g=1 as formal expansion labels, not a
finite-coupling claim. Run sustained n>=2 batches on IAS via the manager.
"""
import argparse
from collections import defaultdict
import itertools
import json
from pathlib import Path
import time
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as sla
import bond8 as bond


def cell_words(n):
    out = []
    for h in bond.HEADS:
        for j in range(n+1):
            for bits in itertools.product((0, 1), repeat=n):
                word = tuple(bond.IDX[s] for s in
                             [f"L{b}" for b in bits[:j]]+[h]+
                             [f"R{b}" for b in bits[j:]])
                out.append((word, h, j, bits))
    return out


def assemble(n, p):
    cw = cell_words(n)
    states = [((bond.IDX['R0'],)+a[0]+b[0]+(bond.IDX['L0'],),
               (a[1], b[1]), (a[2], b[2]), a[3]+b[3]) for a in cw for b in cw]
    index = {s[0]: i for i, s in enumerate(states)}
    by_in = defaultdict(list)
    for out, inp, amp, family in bond.rules(p):
        target = "V" if family == "port" else "C" if family == "conversion" else "H0"
        o = tuple(bond.IDX[s] for s in out)
        ii = tuple(bond.IDX[s] for s in inp)
        if amp:
            by_in[ii].append((o, amp, target))
            by_in[o].append((ii, np.conj(amp), target))
    data = {key: ([], [], []) for key in ("H0", "V", "C")}
    onsite = bond.onsite(p)
    leaks = defaultdict(int)
    for i, s in enumerate(states):
        word = s[0]
        r, c, v = data['H0']
        r.append(i); c.append(i); v.append(sum(onsite[x] for x in word))
        for site in range(len(word)-1):
            for pair, amp, target in by_in.get(word[site:site+2], ()):
                k = index.get(word[:site]+pair+word[site+2:])
                if k is None:
                    leaks[target] += 1
                else:
                    r, c, v = data[target]
                    r.append(k); c.append(i); v.append(amp)
    mats = {key: sp.csr_matrix((v, (r, c)), shape=(len(states),)*2)
            for key, (r, c, v) in data.items()}
    return states, mats, dict(leaks)


def jw_lift(h, constant, bitlist):
    index = {b: i for i, b in enumerate(bitlist)}
    out = np.eye(len(bitlist), dtype=complex)*constant
    for col, bits in enumerate(bitlist):
        for j, present in enumerate(bits):
            if not present:
                continue
            temp = list(bits); temp[j] = 0
            sign1 = (-1)**sum(bits[:j])
            for i, occupied in enumerate(temp):
                if occupied:
                    continue
                final = list(temp); final[i] = 1
                out[index[tuple(final)], col] += h[i, j]*sign1*(-1)**sum(temp[:i])
    return out


def one_particle(h, bitlist):
    m = len(bitlist[0])
    iz = bitlist.index((0,)*m)
    idx1 = [bitlist.index(tuple(int(i == j) for i in range(m))) for j in range(m)]
    constant = h[iz, iz]
    return h[np.ix_(idx1, idx1)]-constant*np.eye(m), constant


def apply_fermion(bits, site, create):
    if bits[site] == int(create):
        return None, 0
    sign = (-1)**sum(bits[:site])
    word = list(bits); word[site] = int(create)
    return tuple(word), sign


def quartic_lift(W, pairs, bitlist):
    out = np.zeros((len(bitlist),)*2, complex)
    index = {b: i for i, b in enumerate(bitlist)}
    for col, bits in enumerate(bitlist):
        for p, (i, j) in enumerate(pairs):
            for q, (k, l) in enumerate(pairs):
                if abs(W[p, q]) < 1e-30:
                    continue
                cur, sign = bits, 1
                for site, create in ((k, False), (l, False), (j, True), (i, True)):
                    cur, s = apply_fermion(cur, site, create)
                    sign *= s
                    if cur is None:
                        break
                if cur is not None:
                    out[index[cur], col] += W[p, q]*sign
    return out


def roots(mu, T, field=0.0):
    n = len(mu)
    mass = mu+field*np.eye(n)
    scale = max(float(np.linalg.norm(mass, 2)), float(np.linalg.norm(T, 2)), 1e-300)
    mass, T = mass/scale, T/scale
    A = np.block([[np.zeros((n, n)), np.eye(n)],
                  [-T.conj().T, -mass]])
    B = np.block([[np.eye(n), np.zeros((n, n))], [np.zeros((n, n)), T]])
    return la.eigvals(A, B)


def complex_json(x):
    x = np.asarray(x)
    return dict(real=x.real.tolist(), imag=x.imag.tolist())


def analyse(n, p, fourth=True):
    start = time.monotonic()
    if p.get('f', 0):
        raise ValueError('The common-energy resolvent requires f=0.')
    states, mats, leaks = assemble(n, p)
    H0, V, C = (mats[k] for k in ('H0', 'V', 'C'))
    vac = np.array([i for i, s in enumerate(states) if s[1] == ('W', 'W')])
    exc = np.array([i for i, s in enumerate(states) if 'W' not in s[1]])
    bits = list(itertools.product((0, 1), repeat=2*n))
    bidx = {b: i for i, b in enumerate(bits)}
    v = np.sqrt(2/(n+2))*np.sin(np.pi*(np.arange(n+1)+1)/(n+2))
    P = sp.lil_matrix((len(vac), len(bits)))
    for row, i in enumerate(vac):
        P[row, bidx[states[i][3]]] = v[states[i][2][0]]*v[states[i][2][1]]
    P = P.tocsc()
    E0 = 2*(-2*np.cos(np.pi/(n+2))+p.get('nu', 0.0))
    A = (H0[exc][:, exc]-E0*sp.eye(len(exc))).astype(complex).tocsc()
    C = C[exc][:, exc].tocsc()
    S = (V[exc][:, vac]@P).toarray().astype(complex)
    lu = sla.splu(A)
    X = lu.solve(S)
    coeffs = [-(S.conj().T@X)]
    residuals = [float(abs(A@X-S).max())]
    for order in range(1, 5 if fourth else 3):
        rhs = C@X
        X = lu.solve(rhs)
        residuals.append(float(abs(A@X-rhs).max()))
        coeffs.append((-1)**(order+1)*(S.conj().T@X))
    h, const = one_particle(coeffs[2], bits)
    recon = jw_lift(h, const, bits)
    T = h[:n, n:]
    mu = h[:n, :n]+h[n:, n:]
    z = roots(mu, T)
    scale = max(float(abs(T).max()), 1e-300)
    on = abs(abs(z)-1) < 1e-7
    report = dict(n=n, parameters=p, scope='literal invariant two-cell sector; formal lambda^2 g^r coefficients',
                  basis_count=len(states), excited_count=len(exc), code_count=len(bits),
                  leaks=leaks, code_orthogonality=float(abs((P.conj().T@P).toarray()-np.eye(len(bits))).max()),
                  code_eigen_residual=float(abs(H0[vac][:, vac]@P-E0*P).max()),
                  resolvent_solve_residuals=residuals,
                  h0_bit_dependence=float(np.ptp(np.diag(coeffs[0]).real)),
                  odd_order_maxima={str(i): float(abs(coeffs[i]).max()) for i in range(1, len(coeffs), 2)},
                  h2_hermiticity=float(abs(coeffs[2]-coeffs[2].conj().T).max()),
                  h2_gaussian_residual=float(abs(coeffs[2]-recon).max()),
                  h2_gaussian_residual_over_T=float(abs(coeffs[2]-recon).max()/scale),
                  T_scale=scale, mu_over_T=float(abs(mu).max()/scale),
                  mu=complex_json(mu), T=complex_json(T),
                  root_moduli=sorted(abs(z).tolist()), zero_field_fermi_points=int(on.sum()),
                  zero_field_momenta=sorted(np.angle(z[on]).tolist()))
    if fourth:
        h4, c4 = one_particle(coeffs[4], bits)
        remain = coeffs[4]-jw_lift(h4, c4, bits)
        pairs = list(itertools.combinations(range(2*n), 2))
        idx2 = [bits.index(tuple(int(k in pair) for k in range(2*n))) for pair in pairs]
        W = remain[np.ix_(idx2, idx2)]
        report.update(h4_quartic_max=float(abs(W).max()),
                      h4_full_fock_quartic_residual=float(abs(remain-quartic_lift(W, pairs, bits)).max()),
                      quartic_pairs=pairs, h4_quartic=complex_json(W))
    report['elapsed_seconds'] = time.monotonic()-start
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', nargs='+', type=int, default=[1])
    ap.add_argument('--D', type=float, default=4.0)
    ap.add_argument('--a', type=float, default=4.0)
    ap.add_argument('--rho', type=float, default=1.0)
    ap.add_argument('--td', type=float, default=0.0)
    ap.add_argument('--phi', type=float, default=0.0)
    ap.add_argument('--no-fourth', action='store_true')
    ap.add_argument('--output', type=Path)
    args = ap.parse_args()
    out = []
    for n in args.n:
        p = dict(lam=1.0, g=1.0, Delta=args.a-2*np.cos(np.pi/(n+2)),
                 D=args.D, rho=args.rho, td=args.td, phiA=args.phi, nu=0.0)
        out.append(dict(local=bond.local_checks(p), two_cell=analyse(n, p, not args.no_fourth)))
        print(json.dumps({k: v for k, v in out[-1]['two_cell'].items()
                          if k not in ('mu', 'T', 'h4_quartic', 'quartic_pairs')}, sort_keys=True), flush=True)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(out, indent=2)+'\n')


if __name__ == '__main__':
    main()
