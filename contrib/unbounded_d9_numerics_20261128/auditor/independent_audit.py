"""Independent literal d=9 audit, intended for a bounded IAS run.

This file imports no author model or cluster assembler. It constructs the
letter rules, invariant padded cells, orthonormal physical code, and a
wave-operator expansion directly. Only --compare imports an author module,
after all independent results have been built.

Dependencies: numpy, scipy. The local --rules-only check is bounded.
"""
from __future__ import annotations

import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import argparse
from math import comb
import importlib.util
import itertools
import json
from pathlib import Path
import time

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as sla

LABELS = ("L0", "L1", "R0", "R1", "W", "A", "B", "XA", "XB")
I = dict(zip(LABELS, range(9)))
Q = np.array((0, 2, 0, 2, 0, -1, 1, -1, 1))


def parameters(n, g=.13):
    return dict(q=.21, w=.4, D=2., Delta=3., g=g, td=.08,
                phiA=np.pi/(2*n), phiB=0., psiA=np.pi,
                psiB=np.pi/2, lam=0., hL=0., nu_head=0.)


def bond(p):
    """Full two-site off/diagonal terms and separate on-site vector."""
    h = np.zeros((81, 81), complex)

    def add(a, b, x):
        dst = 9*I[a[0]]+I[a[1]]
        src = 9*I[b[0]]+I[b[1]]
        assert dst != src
        h[dst, src] += x
        h[src, dst] += np.conjugate(x)

    for bit in (0, 1):
        L, R = f"L{bit}", f"R{bit}"
        add((L, "W"), ("W", R), -p["q"])
        for token in ("A", "B"):
            sign = -1 if token == "A" and bit else 1
            add((L, token), (token, R), -p["w"]*sign)
            add((L, "X"+token), ("X"+token, R),
                -sign*np.exp(1j*p["phi"+token]))
    for token in ("A", "B"):
        for left in LABELS:
            if not left.startswith("L"):
                add((left, "X"+token), (left, token), -1.)
        for right in LABELS:
            if not right.startswith("R"):
                add(("X"+token, right), (token, right),
                    -p["td"]*np.exp(1j*p["psi"+token]))
    add(("XA", "B"), ("W", "W"), p["lam"]*(1-1j)/np.sqrt(2))
    add(("XB", "A"), ("W", "W"), p["lam"]*(1+1j)/np.sqrt(2))
    add(("B", "R0"), ("A", "R1"), p["g"])
    for left in LABELS:
        if not left.startswith("L"):
            x = 9*I[left]+I["W"]
            h[x, x] -= 1.
    onsite = np.zeros(9)
    onsite[4:] = p["nu_head"]
    onsite[5:] += p["Delta"]
    onsite[7:] += p["D"]
    onsite[1] = p["hL"]
    return h, onsite


def rule_audit(p):
    h, onsite = bond(dict(p, lam=.17, hL=.023))
    charge = np.add.outer(Q, Q).ravel()
    heads = np.add.outer(np.arange(9) >= 4, np.arange(9) >= 4).astype(int).ravel()
    # np.add.outer(bool,bool) is logical-or on some numpy versions: use ints.
    heads = np.add.outer((np.arange(9) >= 4).astype(int),
                         (np.arange(9) >= 4).astype(int)).ravel()
    contexts = 0

    def invariants(word):
        return (tuple(a not in (0, 1) and b not in (2, 3)
                      for a, b in zip(word, word[1:])),
                tuple(a in (0, 1) and b in (2, 3)
                      for a, b in zip(word, word[1:])))

    for row, col in zip(*np.nonzero(h)):
        if row == col:
            continue
        assert charge[row] == charge[col]
        assert heads[row] == heads[col]
        for a, b in itertools.product(range(9), repeat=2):
            assert invariants((a, row//9, row % 9, b)) == invariants(
                (a, col//9, col % 9, b))
            contexts += 1
    repeated = h+(np.kron(np.diag(onsite), np.eye(9))
                  + np.kron(np.eye(9), np.diag(onsite)))/2
    return dict(physical_dimension=9, nearest_neighbour=True,
                one_site_TI_by_repetition=True,
                hermiticity_max=float(np.max(abs(repeated-repeated.conj().T))),
                local_contexts=contexts, charge_conserved=True,
                head_number_conserved=True,
                every_boundary_and_forbidden_bond_conserved=True)


def clock(n, q):
    h = np.zeros((n+1, n+1))
    h[0, 0] = -1.
    for j in range(n):
        h[j, j+1] = h[j+1, j] = -q
    e, v = la.eigh(h)
    u = v[:, 0]*np.sign(v[0, 0])
    return float(e[0]), u, float(e[1]-e[0])


def basis(n, cells=2, ring=False):
    """Deliberately bit/position/head order, unlike the author assembler."""
    local = []
    for bits in itertools.product((0, 1), repeat=n):
        for j in range(n+1):
            for head in range(4, 9):
                word = tuple(bits[:j])+(head,)+tuple(2+b for b in bits[j:])
                local.append((word, head, j, bits))
    states = []
    for parts in itertools.product(local, repeat=cells):
        if sum(x[1] != 4 for x in parts) % 2:
            continue
        material = sum((x[0] for x in parts), ())
        states.append((material if ring else (2,)+material+(0,),
                       tuple(x[1] for x in parts),
                       tuple(x[2] for x in parts),
                       sum((x[3] for x in parts), ())))
    return states


def assemble(states, p, ring=False):
    h, onsite = bond(p)
    moves = [[] for _ in range(81)]
    for row, col in zip(*np.nonzero(h)):
        moves[col].append((row//9, row % 9, h[row, col]))
    indices = {x[0]: j for j, x in enumerate(states)}
    rows, cols, data = [], [], []
    leaks = []
    for col, state in enumerate(states):
        word = state[0]
        rows.append(col); cols.append(col); data.append(sum(onsite[list(word)]))
        for j in range(len(word) if ring else len(word)-1):
            k = (j+1) % len(word)
            for a, b, value in moves[9*word[j]+word[k]]:
                dest = list(word); dest[j] = a; dest[k] = b; dst = tuple(dest)
                if dst not in indices:
                    leaks.append((col, j, dst))
                else:
                    rows.append(indices[dst]); cols.append(col); data.append(value)
    assert not leaks, leaks[:1]
    H = sp.coo_matrix((data, (rows, cols)), shape=(len(states),)*2).tocsc()
    assert sla.norm(H-H.conj().T) < 1e-13
    return H


def code(n, states, q):
    ev, v, gap = clock(n, q)
    cells = len(states[0][1]); modes = n*cells
    bits = list(itertools.product((0, 1), repeat=modes))
    indices = {b: i for i, b in enumerate(bits)}
    rows, cols, data = [], [], []
    for row, (_, heads, positions, b) in enumerate(states):
        if all(h == 4 for h in heads):
            rows.append(row); cols.append(indices[b])
            data.append(np.prod(v[list(positions)]))
    P = sp.coo_matrix((data, (rows, cols)), shape=(len(states), 2**modes)).tocsc()
    error = la.norm((P.conj().T@P).toarray()-np.eye(2**modes), 2)
    assert error < 1e-13
    return P, ev, v, gap, bits, float(error)


def jordan_wigner(modes):
    bits = list(itertools.product((0, 1), repeat=modes))
    indices = {b: i for i, b in enumerate(bits)}
    cs = []
    for mode in range(modes):
        c = np.zeros((2**modes, 2**modes))
        for col, b in enumerate(bits):
            if b[mode]:
                dest = b[:mode]+(0,)+b[mode+1:]
                c[indices[dest], col] = (-1)**sum(b[:mode])
        cs.append(c)
    return bits, indices, cs


def fock_decompose(H, modes):
    bits, indices, cs = jordan_wigner(modes)
    one = [indices[tuple(int(j == i) for j in range(modes))]
           for i in range(modes)]
    E0 = H[0, 0]
    h = H[np.ix_(one, one)]-E0*np.eye(modes)
    lift = E0*np.eye(2**modes, dtype=complex)
    for i, j in itertools.product(range(modes), repeat=2):
        lift += h[i, j]*cs[i].conj().T@cs[j]
    pairs = list(itertools.combinations(range(modes), 2))
    pair_states = [indices[tuple(int(j in p) for j in range(modes))] for p in pairs]
    U = (H-lift)[np.ix_(pair_states, pair_states)]
    quartic = np.zeros_like(H)
    for a, (i, j) in enumerate(pairs):
        for b, (k, ell) in enumerate(pairs):
            quartic += U[a, b]*cs[i].conj().T@cs[j].conj().T@cs[ell]@cs[k]
    return dict(scalar=E0, h=h, U=U,
                quartic_norm=float(la.norm(quartic, 2)),
                beyond_quadratic_norm=float(la.norm(H-lift, 2)),
                higher_norm=float(la.norm(H-lift-quartic, 2)))


def record(A):
    A = np.asarray(A)
    return dict(real=A.real.tolist(), imaginary=A.imag.tolist())


def selector_audit(n, q, lambdas):
    ev, _, _ = clock(n, q)
    ev_next, _, _ = clock(n+1, q)
    En, gamma = ev+1+q*q, ev_next+1+q*q
    low = (1-q*q)**2*q**(2*n+4)
    return dict(nu_head_required=1+q*q-(n+2)*En, gamma=gamma,
                conservative_gamma_lower=low,
                lambda_threshold=gamma/(5*np.sqrt(2)),
                sufficient_schedule_lambda=low/(10*np.sqrt(2)),
                diagnostic_lambda_ratios_to_threshold=[x*5*np.sqrt(2)/gamma for x in lambdas],
                diagnostic_points_qualify=all(gamma>5*np.sqrt(2)*x for x in lambdas),
                scope="This is the theorem's sufficient condition, not a necessary stability boundary.")


def exact_low_band(H, states, modes):
    """Dense charge blocks: independent of the author's sparse low-band solve."""
    charges = np.array([sum(Q[list(s[0])]) for s in states])
    vectors, values, omitted, block_rows = [], [], [], []
    for charge in sorted(set(charges)):
        ids = np.flatnonzero(charges == charge)
        block = H[ids][:, ids].toarray()
        count = comb(modes, charge//2) if charge % 2 == 0 and 0 <= charge//2 <= modes else 0
        stop = min(len(ids)-1, count+1)
        e, U = la.eigh(block, subset_by_index=(0, stop), driver="evr")
        if count:
            full = np.zeros((len(states), count), complex)
            full[ids] = U[:, :count]
            vectors.append(full); values.extend(e[:count])
        omitted.extend(e[count:])
        block_rows.append(dict(charge=int(charge), states=len(ids), code_states=count,
                               first_energy=float(e[0]),
                               first_excluded=float(e[count]) if count < len(e) else None))
    U = np.column_stack(vectors)
    e = np.array(values)
    perm = np.argsort(e); e, U = e[perm], U[:, perm]
    assert len(e) == 2**modes
    return e, U, sorted(omitted), block_rows


def two_flavour_band_from_fock(g2, n, g, chi, v):
    """Degree-four reciprocal polynomial from literal full-Fock g² coefficient."""
    if n != 2:
        return dict(scope="not evaluated for n != 2")
    h = fock_decompose(g2, 2*n)["h"]
    T = h[:n, n:]
    M = h[:n, :n]+h[n:, n:]
    gamma = np.array([sum(v[j+1:]**2) for j in range(n)])
    reports = []
    for field in (0., chi):
        A = g*g*T
        B = g*g*M+field*np.diag(gamma)
        C = A.conj().T
        polys = {(i, j): np.array((C[i, j], B[i, j], A[i, j]))
                 for i, j in itertools.product(range(2), repeat=2)}
        determinant = np.polynomial.polynomial.polymul(polys[0, 0], polys[1, 1])-\
            np.polynomial.polynomial.polymul(polys[0, 1], polys[1, 0])
        roots = np.polynomial.polynomial.polyroots(determinant/max(abs(determinant)))
        reports.append(dict(chi=field, roots=record(roots), root_moduli=abs(roots).tolist(),
                            unit_circle_distance_min=float(min(abs(abs(roots)-1))),
                            roots_within_1e_minus6_of_unit_circle=int(sum(abs(abs(roots)-1)<1e-6))))
    return dict(scope="finite-order lambda² g² symbol reconstructed from independent literal full Fock coefficient",
                hopping=record(T), onsite_sum=record(M),
                hopping_norm_per_lambda2=float(g*g*la.norm(T, 2)),
                cases=reports)


def independent(n=2, chi=.2, lambdas=(.12, .06, .03), cells=2, overrides=None, ring=False):
    p = parameters(n)
    p.update(overrides or {})
    states = basis(n, cells, ring)
    P, ev, v, gap, bits, orth_error = code(n, states, p["q"])
    N, d = P.shape
    Hbase = assemble(states, p, ring)
    H0 = Hbase-cells*ev*sp.eye(N, format="csc")
    V = assemble(states, dict(p, lam=1.), ring)-Hbase
    F = sp.diags([sum(a == 1 for a in s[0]) for s in states], format="csc")*chi
    PP = P@P.conj().T
    lu = sla.splu(H0+PP)

    def R(x):
        return lu.solve(x)-P@(P.conj().T@x)

    Pd = P.toarray()
    omegas = [Pd]
    energies = [np.zeros((d, d), complex)]
    for r in range(1, 5):
        source = V@omegas[r-1]
        if r >= 2:
            source += F@omegas[r-2]
        energies.append(P.conj().T@source)
        for j in range(1, r):
            source -= omegas[j]@energies[r-j]
        omegas.append(-R(source))
    metric2 = omegas[1].conj().T@omegas[1]
    K2 = energies[2]
    K4 = energies[4]+(metric2@K2-K2@metric2)/2
    herm2, herm4 = la.norm(K2-K2.conj().T, 2), la.norm(K4-K4.conj().T, 2)
    assert max(herm2, herm4) < 1e-12
    rows = []
    for lam in lambdas:
        H = H0+lam*V+lam**2*F
        e, U, omitted, charge_blocks = exact_low_band(H, states, n*cells)
        residuals = np.linalg.norm(H@U-U*e, axis=0)
        overlap = P.conj().T@U
        # SVD polar factor differs algorithmically from the author Gram square root.
        left, singular, right = la.svd(overlap)
        polar = left@right
        exact = (polar*e)@polar.conj().T
        second = lam**2*K2
        fourth = second+lam**4*K4
        rows.append(dict(lam=lam, hL=lam**2*chi,
                         low_energies=e.tolist(), first_excluded_energies=omitted[:2],
                         band_gap=float(omitted[0]-e[-1]), charge_blocks=charge_blocks,
                         eigensolver_residual_max=float(max(residuals)),
                         orthogonality_error=float(la.norm(U.conj().T@U-np.eye(d), 2)),
                         minimum_code_overlap=float(min(singular)),
                         exact_effective=record(exact),
                         error_second=float(la.norm(exact-second, 2)),
                         error_fourth=float(la.norm(exact-fourth, 2)),
                         fourth_error_over_lambda6=float(la.norm(exact-fourth, 2)/lam**6),
                         spectrum_error_fourth=float(max(abs(e-la.eigvalsh(fourth))))))
    f2, f4 = fock_decompose(K2, n*cells), fock_decompose(K4, n*cells)

    # Independently isolate g^2 and g^4 using literal conversion differences.
    Hzero = assemble(states, dict(p, g=0.), ring)-cells*ev*sp.eye(N, format="csc")
    C = assemble(states, dict(p, g=1.), ring)-assemble(states, dict(p, g=0.), ring)
    luzero = sla.splu(Hzero+PP)
    source = V@Pd
    x = source.copy()
    series = []
    for r in range(5):
        x = luzero.solve(x)-P@(P.conj().T@x)
        series.append(-source.conj().T@x)
        x = -C@x
    s2, s4 = fock_decompose(series[2], n*cells), fock_decompose(series[4], n*cells)
    result = dict(status="independent finite-cluster numerical audit; no CFT extraction",
                  implementation="independent literal rules and ordering; wave recursion; SVD polar frame",
                  n=n, cells=cells, physical_cluster_length=len(states[0][0]), literal_states=N,
                  physical_d=9, exact_sector="fixed boundaries, legal cells, even charged-head parity",
                  boundary_condition="periodic fixed-cell sector; both oriented boundaries retained"
                      if ring else "padded open connected cluster; not a periodic bulk ring",
                  fock_scope="Full physical code in linear cell/bit order. On a ring the wrapping "
                      "Jordan-Wigner parity factor can appear at higher polynomial degree; "
                      "the reported higher-degree ring norms do not classify bulk interactions.",
                  parameters=p, chi=chi, code_dimension=d,
                  code_orthonormality_error=orth_error,
                  zero_code_residual=float(sla.norm(H0@P)),
                  clock_gap=gap, endpoint_visibility=float((v[0]*v[-1])**2),
                  hermiticity_K2=float(herm2), hermiticity_K4=float(herm4),
                  K2=record(K2), K4=record(K4),
                  K2_beyond_quadratic_norm=f2["beyond_quadratic_norm"],
                  K4_beyond_quadratic_norm=f4["beyond_quadratic_norm"],
                  conversion_g2_quartic_norm=s2["quartic_norm"],
                  conversion_g4_quartic_norm=s4["quartic_norm"],
                  conversion_g4_higher_norm=s4["higher_norm"],
                  conversion_g4_tensor=record(s4["U"]),
                  conversion_odd_norms=[float(la.norm(series[j], 2)) for j in (1, 3)],
                  leading_band=two_flavour_band_from_fock(series[2], n, p["g"], chi, v)
                      if cells == 2 and not ring else None,
                  selector=selector_audit(n, p["q"], lambdas), rows=rows)
    result["selector"]["other_hypotheses_satisfied"] = bool(
        p["q"] <= .25 and p["w"] <= .5 and p["Delta"] == 3.
        and p["D"] >= 0. and abs(p["g"]) <= .25 and abs(p["td"]) <= .25
        and chi >= 0.)
    result["selector"]["all_diagnostic_points_qualify"] = bool(
        result["selector"]["other_hypotheses_satisfied"] and
        result["selector"]["diagnostic_points_qualify"])
    result["selector"]["fixed_sector_scalar_convention"] = (
        "nu_head=0 in the numerical matrix subtracts a fixed-head constant. "
        "The global theorem additionally requires restoring nu_head_required.")
    return result, (states, Hbase, P, K2, K4)


def compare_author(n, chi, independent_data, author_path, cells=2):
    spec = importlib.util.spec_from_file_location("audit_author_cluster", author_path)
    author = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(author)
    c = author.Cluster(n, cells, parameters(n))
    states, Hbase, P, K2, K4 = independent_data
    index = {s[0]: i for i, s in enumerate(states)}
    perm = [index[s[0]] for s in c.states]
    reordered = Hbase[perm][:, perm]
    expected_H = c.H0+cells*c.clock_energy*sp.eye(len(c.states), format="csc")
    coeff = c.coefficients(field_scale=chi)
    return dict(author_source=str(author_path),
                independently_assembled_H_error=float(sla.norm(reordered-expected_H)),
                physical_code_error=float(sla.norm(P[perm]-c.P)),
                full_Fock_K2_error=float(la.norm(K2-coeff["K2"], 2)),
                full_Fock_K4_error=float(la.norm(K4-coeff["K4"], 2)))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--cells", type=int, default=2)
    parser.add_argument("--chi", type=float, default=.2)
    parser.add_argument("--lambdas", default=".12,.06,.03")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--compare", type=Path)
    parser.add_argument("--parameters", type=Path,
                        help="JSON object of overrides to the baseline physical coefficients")
    parser.add_argument("--ring", action="store_true")
    parser.add_argument("--rules-only", action="store_true")
    args = parser.parse_args()
    start = time.monotonic()
    out = dict(rules=rule_audit(parameters(args.n)))
    if not args.rules_only:
        overrides = json.loads(args.parameters.read_text()) if args.parameters else None
        results, data = independent(args.n, args.chi,
                                    tuple(map(float, args.lambdas.split(","))), args.cells,
                                    overrides, args.ring)
        out["cluster"] = results
        if args.compare:
            assert not args.ring and not overrides, "Author comparison assumes baseline open cluster"
            out["comparison"] = compare_author(args.n, args.chi, data, args.compare, args.cells)
    out["runtime_seconds"] = time.monotonic()-start
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2)+"\n")
    print(json.dumps(dict(output=str(args.output), runtime_seconds=out["runtime_seconds"],
                          cluster_states=out.get("cluster", {}).get("literal_states"),
                          comparison=out.get("comparison")), indent=2), flush=True)


if __name__ == "__main__":
    main()
