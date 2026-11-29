"""Finite conversion inside the second port coefficient of the physical d=7 bond.

The complete padded two-cell matrix is assembled from the specified literal
bond. All carrier configurations and payload occupations enter the inverse.
The port and the weak background have order lambda and lambda^2, respectively.
The calculation is exact in g at that order. Cell momentum is dimensionless.
"""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
import argparse
import hashlib
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
import scipy
import scipy.linalg as la
from scipy.optimize import brentq
import scipy.sparse as sp
from scipy.sparse.linalg import splu


ROOT = Path(__file__).resolve().parents[3]
PREVIOUS = ROOT / "contrib/unbounded_smaller_d_20261128/candidate_checks"
sys.path.insert(0, str(PREVIOUS))
import full_fock7

literal = full_fock7.literal
bond = full_fock7.bond


def opnorm(a):
    return float(la.norm(a, 2))


def encoded(a):
    return dict(real=a.real.tolist(), imag=a.imag.tolist())


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rational_matrix(rows):
    return np.array([[float(Fraction(v)) for v in row] for row in rows])


def background(n, seed):
    """Reassemble the physical fields/swaps and project a whole W cell."""
    p = seed["physical_controls_decimal"].copy()
    p["kappaL"] = complex(*p["kappaL"])
    p["kappaR"] = complex(*p["kappaR"])
    p["Delta"] = 0
    assert p.get("zeta", 0) == 0
    cells = [s for s in literal.cell_words(n) if s[1] == "W"]
    bits = list(product((0, 1), repeat=n))
    ix = {entry[0]: i for i, entry in enumerate(cells)}
    code = np.zeros((len(cells), len(bits)))
    op = np.zeros((len(cells), len(cells)), complex)
    positions = np.arange(n+1)
    clock = np.sqrt(2/(n+2))*np.sin(np.pi*(positions+1)/(n+2))
    onsite = bond.onsite(p)
    swaps = [(tuple(bond.IDX[t] for t in o), tuple(bond.IDX[t] for t in i), a)
             for o, i, a, kind in bond.rules(p) if kind == "background" and a]
    for col, (word, _, j, payload) in enumerate(cells):
        code[col, bits.index(payload)] = clock[j]
        op[col, col] = sum(onsite[t] for t in word)
        for pos in range(n):
            for out, src, amp in swaps:
                for dest, origin, value in ((out, src, amp), (src, out, amp.conjugate())):
                    if word[pos:pos+2] == origin:
                        new_word = word[:pos]+dest+word[pos+2:]
                        op[ix[new_word], col] += value
    mat = code.T @ op @ code
    h, const = literal.one_particle(mat, bits)
    nominal = rational_matrix(seed["M"]["real"])+1j*rational_matrix(seed["M"]["imag"])
    report = dict(code_gram=opnorm(code.T @ code-np.eye(len(bits))),
                  full_fock_gaussian_error=opnorm(mat-literal.jw_lift(h, const, bits)),
                  one_body_vs_seed_error=opnorm(h-nominal))
    assert max(report.values()) < 2e-14
    return h, report


def physical_blocks(n, mass):
    """Form A, conversion C and the normalized literal port source S."""
    delta = mass-2*np.cos(np.pi/(n+2))
    states, mats, leaks = literal.assemble(n, dict(lam=1, g=1, Delta=delta))
    assert not leaks
    vacuum = [i for i, s in enumerate(states) if s[1] == ("W", "W")]
    active = [i for i, s in enumerate(states) if "W" not in s[1]]
    bits = list(product((0, 1), repeat=2*n))
    bit_index = {b: i for i, b in enumerate(bits)}
    clock = np.sqrt(2/(n+2))*np.sin(np.pi*(np.arange(n+1)+1)/(n+2))
    weight = clock[0]*clock[-1]
    code = sp.lil_matrix((len(vacuum), len(bits)))
    for row, i in enumerate(vacuum):
        a, b = states[i][2]
        code[row, bit_index[states[i][3]]] = clock[a]*clock[b]
    code = code.tocsc()
    e0 = -4*np.cos(np.pi/(n+2))
    A = (mats["H0"][active][:, active]-e0*sp.eye(len(active))).tocsc()
    C = mats["C"][active][:, active].tocsc()
    S = (mats["V"][active][:, vacuum] @ code).toarray()/weight
    parity = np.array([states[i][1].count("A") % 2 for i in active])
    ar, ac = A.nonzero()
    cr, cc = C.nonzero()
    assert np.array_equal(parity[ar], parity[ac])
    assert np.all(parity[cr] != parity[cc]) and not np.any(S[parity == 0])
    report = dict(padded_basis=len(states), active_pair_dimension=len(active),
                  two_W_dimension=len(vacuum), payload_Fock_dimension=len(bits),
                  physical_d=bond.d, unweighted_source_squared_norm=opnorm(S.T @ S),
                  source_gram_error=opnorm(S.T @ S-2*np.eye(len(bits))),
                  code_gram=opnorm((code.T @ code).toarray()-np.eye(len(bits))),
                  code_eigen_error=float(abs(mats["H0"][vacuum][:, vacuum] @ code-e0*code).max()),
                  hermiticity_max=max(float(abs(A-A.T).max()), float(abs(C-C.T).max())),
                  max_abs_C_row_sum=float(abs(C).sum(axis=1).max()),
                  conserved_conversion_parity=True, sector_leakage=leaks,
                  clock_endpoint_probability=weight, alpha4=weight**2,
                  carrier_mass=mass, Delta=delta, vacuum_two_clock_energy=e0)
    assert max(report[k] for k in ("source_gram_error", "code_gram", "code_eigen_error",
                                   "hermiticity_max")) < 2e-14
    return A, C, S, bits, report


def residual(A, X, rhs):
    """Frobenius absolute residual across every matrix column."""
    return float(la.norm(A @ X-rhs))


def decompose(k, bits, quartic=False):
    h, constant = literal.one_particle(k, bits)
    rest = k-literal.jw_lift(h, constant, bits)
    higher = None
    if quartic:
        modes = len(bits[0])
        pairs = list(combinations(range(modes), 2))
        idx = [bits.index(tuple(int(i in pair) for i in range(modes))) for pair in pairs]
        w = rest[np.ix_(idx, idx)]
        higher = rest-literal.quartic_lift(w, pairs, bits)
    return h, constant, rest, higher


def symbol(onsite, hopping, k):
    z = np.exp(1j*k)
    return onsite+z*hopping+z.conjugate()*hopping.conj().T


def mode_diagnostics(onsite, hopping):
    """Cross-check the generalized pencil against direct determinant brackets."""
    pencil = literal.roots(onsite, hopping)
    scan = np.linspace(-np.pi, np.pi, 4097)
    z = np.exp(1j*scan[:, None, None])
    det = np.linalg.det(onsite+z*hopping+z.conj()*hopping.conj().T).real
    brackets = [(scan[i], scan[i+1]) for i in range(len(scan)-1) if det[i]*det[i+1] < 0]
    roots = [brentq(lambda x: np.linalg.det(symbol(onsite, hopping, x)).real, a, b,
                    xtol=1e-14) for a, b in brackets]
    on = sorted(np.angle(pencil[np.abs(np.abs(pencil)-1) < 1e-6]))
    assert len(on) == len(roots), (on, roots, pencil)
    pencil_error = max((abs(k-k0) for k, k0 in zip(roots, on)), default=0.)
    assert pencil_error < 1e-7, pencil_error
    slopes, zero_errors, other_energies = [], [], []
    for k in roots:
        phase = np.exp(1j*k)
        ev, u = la.eigh(symbol(onsite, hopping, k))
        i = np.argmin(abs(ev))
        derivative = 1j*(phase*hopping-phase.conjugate()*hopping.conj().T)
        slopes.append(float(np.vdot(u[:, i], derivative @ u[:, i]).real))
        zero_errors.append(float(abs(ev[i])))
        other_energies.append(np.delete(ev, i).tolist())
    pairs = list(combinations_with_replacement(range(len(roots)), 2))
    phases = [np.exp(1j*(roots[a]+roots[b])) for a, b in pairs]
    adjacent = [(abs(phases[i]-phases[j]), (pairs[i], pairs[j]))
                for i, j in combinations(range(len(pairs)), 2)]
    chord, which = min(adjacent, default=(None, None))
    return dict(roots=roots, slopes=slopes, min_abs_slope=min(map(abs, slopes), default=None),
                root_energies_max_abs=max(zero_errors, default=None),
                other_energies_at_roots=other_energies, pair_chord=chord,
                closest_pair_products=which, pencil_root_moduli=sorted(abs(pencil).tolist()),
                pencil_vs_brackets_momentum_error=pencil_error)


def run(config, seed):
    n = seed["payload_flavours"]
    assert n == 3 and seed["physical_dimension"] == 7
    A, C, S, bits, block_info = physical_blocks(n, seed["scalar_mass"])
    M, bg_info = background(n, seed)
    lu = splu(A)
    x = lu.solve(S)
    y = C @ x
    ry = lu.solve(y)
    z = C @ ry
    rz = lu.solve(z)
    w = C @ rz
    b2 = -y.T @ ry
    b4 = -z.T @ rz
    error = [residual(A, x, S), residual(A, ry, y), residual(A, rz, z)]
    h2, _, ng2, _ = decompose(b2, bits)
    h4, _, ng4, higher4 = decompose(b4, bits, quartic=True)
    nominal_t = rational_matrix(seed["T"])
    combined = h2[:n, :n]+h2[n:, n:]
    initial = mode_diagnostics(M+combined, h2[:n, n:])
    vmin = initial["min_abs_slope"]
    assert max(abs(np.asarray(initial["roots"])-seed["k_decimal"])) < 1e-7
    assert opnorm(h2[:n, n:]-nominal_t) < 1e-14
    assert opnorm(combined) < 1e-14
    assert opnorm(ng2) < 1e-13 and opnorm(higher4) < 1e-13
    out = dict(scope="Local full-Fock coefficient at asymptotic order lambda^2, all orders in g. "
                     "The finite-g single-particle symbol is vacuum normal ordered. "
                     "Its reported roots do not include the effect of many-particle interactions.",
               units="t0=lambda^2*alpha4*g^2; k is cell momentum; physical site slope=4*t0*slope",
               physical_sector="two adjacent compatible length-four cells with one port; at two port insertions "
                               "distinct boundaries cannot return to all W for at least three cells",
               weak_controls=seed["physical_controls_decimal"], dimensions=block_info,
               background=bg_info, leading=initial, leading_T_error=opnorm(h2[:n, n:]-nominal_t),
               leading_combined_onsite_norm=opnorm(combined),
               leading_full_Fock_nonquadratic_norm=opnorm(ng2),
               leading_R_frobenius_residuals=error,
               K4_one_body=encoded(h4), K4_nonquadratic_norm=opnorm(ng4),
               K4_higher_than_quartic_norm=opnorm(higher4),
               solver="float64 sparse SuperLU; direct determinant brackets cross-checked against pencil roots",
               numpy=np.__version__, scipy=scipy.__version__, rows=[])
    for g in config["conversions"]:
        start = perf_counter()
        shifted = (A+g*C).tocsc()
        gap = 2*block_info["Delta"]-abs(g)*block_info["max_abs_C_row_sum"]
        assert gap > 0
        factor = splu(shifted)
        all_rhs = np.column_stack((y, z, w))
        all_solution = factor.solve(all_rhs)
        gy, gz, gw = np.hsplit(all_solution, 3)
        solve_error = residual(shifted, all_solution, all_rhs)
        b6g = -w.T @ gw
        tail = b4+g**2*b6g
        tail = (tail+tail.T)/2
        normalized = b2+g**2*tail
        check_b = opnorm(normalized+y.T @ gy)
        check_tail = opnorm(tail+z.T @ gz)
        assert check_b < 1e-12 and check_tail < 1e-12 and solve_error < 1e-12
        htail, _, ntail, _ = decompose(tail, bits)
        _, _, _, high6 = decompose(b6g, bits, quartic=True)
        dh = g**2*htail
        h = h2+dh
        onsite = M+h[:n, :n]+h[n:, n:]
        hopping = h[:n, n:]
        row = mode_diagnostics(onsite, hopping)
        nonquad_norm = g**2*opnorm(ntail)
        maxshift = (max(abs(np.asarray(row["roots"])-initial["roots"]))
                    if len(row["roots"]) == len(initial["roots"]) else None)
        row.update(g=g, gap_lower_bound=gap, onsite=encoded(onsite),
                   hopping=encoded(hopping), delta_one_body=encoded(dh),
                   one_body_delta_norm=opnorm(dh),
                   one_body_bloch_shift_upper=2*opnorm(dh),
                   one_body_bloch_shift_upper_over_vmin=2*opnorm(dh)/vmin,
                   nonquadratic_norm=nonquad_norm,
                   nonquadratic_over_leading_vmin=nonquad_norm/vmin,
                   higher_than_quartic_norm=g**4*opnorm(high6),
                   max_momentum_shift=maxshift,
                   four_times_measured_shift_over_leading_chord=
                   4*maxshift/initial["pair_chord"] if maxshift is not None else None,
                   solve_frobenius_residual=solve_error,
                   direct_second_identity_norm_error=check_b, direct_fourth_identity_norm_error=check_tail,
                   elapsed_s=perf_counter()-start)
        print(f"g={g:g} roots={len(row['roots'])} vmin={row['min_abs_slope']} "
              f"chord={row['pair_chord']} nonquad/v0={row['nonquadratic_over_leading_vmin']:.6g} "
              f"solve residual={solve_error:.3g}", flush=True)
        out["rows"].append(row)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    started = perf_counter()
    config = json.loads(args.config.read_text())
    seed_path = ROOT / config["seed"]
    result = run(config, json.loads(seed_path.read_text()))
    result["runtime_seconds"] = perf_counter()-started
    result["sha256"] = {p.name: sha256(p) for p in (args.config, seed_path, Path(__file__))}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
