"""Project the archived physical quartic and evolve the full R-L current tensor.

The rescaled time is s=10**12*g**2*log(E0/E); a unit physical coefficient
is 1e-4*g**2*t0 and a unit of cell velocity is 1e-16*t0.
"""
import argparse
from fractions import Fraction
import hashlib
import itertools
import json
import math
from pathlib import Path
import sys

import mpmath
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


REPO = Path(__file__).resolve().parents[3]
PRIOR = REPO / "contrib/d7_microscopic_checks_20261129"
INPUT = REPO / "contrib/d7_larger_n_20261129/audit/input_n6_pilot.json"
CERTIFICATE = INPUT.with_name("certificate_n6_pilot.json")
QUARTIC = PRIOR / "data/cooper/n6_reciprocal.json"
GEOMETRY = PRIOR / "auditor/cooper_audit.py"
sys.path.insert(0, str(GEOMETRY.parent))
from cooper_audit import green_and_modes


def exterior(a, b):
    i, j = np.triu_indices(len(a), 1)
    return a[i] * b[j] - a[j] * b[i]


def physical_projection(digits):
    data = json.loads(INPUT.read_text())
    cert = json.loads(CERTIFICATE.read_text())
    local = json.loads(QUARTIC.read_text())["cases"][0]
    _, waves, modes, alpha4 = green_and_modes(data, cert, digits)
    raw = local["order4"]["quartic"]
    assert np.max(np.abs(raw["imag"])) == 0
    w = np.asarray(raw["real"]) / alpha4
    assert np.max(np.abs(w - w.T)) < 1e-13
    v = np.array([mode["physical_slope"] for mode in modes])
    k = np.array([mode["k"] for mode in modes]) * np.sign(v)
    right = np.where((v > 0)[:, None], waves, waves.conj())
    left = right.conj()
    rl = np.array([[exterior(r, l) for l in left] for r in right])
    rr = np.array([[exterior(a, b) for b in right] for a in right])
    forward = np.einsum("abx,xy,aby->ab", rl.conj(), w, rl)
    same = np.einsum("abx,xy,aby->ab", rr.conj(), w, rr)
    cooper = np.einsum("aax,xy,bby->ab", rl.conj(), w, rl)
    for mat in (forward, same, cooper):
        assert max(np.max(abs(mat.imag)), np.max(abs(mat - mat.T))) < 1e-13
    assert np.max(abs(cooper.diagonal() - forward.diagonal())) < 1e-14
    return k, abs(v), forward.real, same.real, cooper.real


def kinematics(k):
    # Include repeated Fermi labels as a kinematic test even though the local
    # spinless contact vanishes at identical incoming (or outgoing) momenta.
    all_k = np.r_[k, -k]
    pair = list(itertools.combinations_with_replacement(range(len(all_k)), 2))
    products = [np.exp(1j * (all_k[i] + all_k[j])) for i, j in pair]
    collisions = []
    gap = 2.0
    for a, b in itertools.combinations(range(len(pair)), 2):
        distance = abs(products[a] - products[b])
        if distance < 1e-10:
            collisions.append([pair[a], pair[b]])
            assert all(j == i + len(k) for i, j in [pair[a], pair[b]])
        else:
            gap = min(gap, distance)
    assert len(collisions) == len(k) * (len(k) - 1) // 2
    return dict(unordered_pair_products=len(pair), opposite_pair_coincidences=len(collisions),
                minimum_separation_outside_these_coincidences=gap)


def exact_pair_exclusions():
    """Prove an outward rational chord bound for all nontrivial coincidences."""
    roots = json.loads(CERTIFICATE.read_text())["roots"]
    points = []
    for record in sorted(roots, key=lambda e: e["k"]):
        low, high = map(Fraction, record["bracket"])
        q = (low + high) / 2
        re = (1-q*q) / (1+q*q)
        im = 2*q / (1+q*q)
        if record["chart"] == "cot":
            re = -re
        else:
            assert record["chart"] == "tan"
        # Both charts parameterize the unit circle at speed <= 2.
        points.append((re, im, high - low))
    products = []
    n = len(points)
    for i, j in itertools.combinations_with_replacement(range(n), 2):
        x, y, e = points[i]
        u, v, f = points[j]
        products.append((i+j == n-1, x*u-y*v, x*v+y*u, e+f))
    certified = Fraction("0.0004550216")
    count = 0
    for (first, a, b, e), (second, c, d, f) in itertools.combinations(products, 2):
        if first and second:
            continue
        assert (a-c)**2 + (b-d)**2 > (certified + e + f)**2
        count += 1
    assert count == 1475
    return dict(strict_nonopposite_pair_chord_lower=str(certified), distinct_comparisons=count)


def gaussian_check(forward, same, v, delta):
    """Differentiate the exact positive Gaussian covariance, including g4."""
    def power(x, p):
        e, u = np.linalg.eigh(x)
        assert min(e) > 0
        return (u * e**p) @ u.T

    def dimension(strength):
        vn = np.diag(v) + strength * (same + forward) / (2 * np.pi)
        vj = np.diag(v) + strength * (same - forward) / (2 * np.pi)
        # L Vj L=Vn selects the positive inverse Luttinger matrix L.
        root = power(vj, 0.5)
        invroot = power(vj, -0.5)
        L = invroot @ power(root @ vn @ root, 0.5) @ invroot
        assert np.max(abs(L @ vj @ L - vn)) < 3e-13
        return np.diag(L)[:, None] + np.diag(L)[None, :] - 2*L

    errors = []
    for step in [0.002, 0.001, 0.0005]:
        slope = (dimension(step) - dimension(-step)) / (2*step)
        errors.append(dict(step=step, max_difference_from_current_OPE=float(np.max(abs(slope-delta)))))
    assert errors[-1]["max_difference_from_current_OPE"] < 1e-6
    return errors


def shell_equation(v, k):
    """Compile the two contractions for Gamma[R_a,L_b; R_c,L_d]."""
    n = len(v)
    labels = [q for q in itertools.product(range(n), repeat=4)
              if abs(np.exp(1j * (k[q[0]] - k[q[1]] - k[q[2]] + k[q[3]])) - 1) < 1e-10]
    lookup = {q: i for i, q in enumerate(labels)}
    terms = {}
    for a, b, c, d in itertools.product(range(n), repeat=4):
        coeffs = {}
        for m, o in itertools.product(range(n), repeat=2):
            bubble = 1 / (np.pi * (v[m] + v[o]))
            for sign, q1, q2 in [(1, (a, o, m, d), (m, b, c, o)),
                                 (-1, (a, b, m, o), (m, o, c, d))]:
                if q1 in lookup and q2 in lookup:
                    key = tuple(sorted((lookup[q1], lookup[q2])))
                    coeffs[key] = coeffs.get(key, 0) + sign * bubble
        coeffs = {key: coeff for key, coeff in coeffs.items() if coeff != 0}
        if coeffs:
            assert (a, b, c, d) in lookup
            terms[lookup[a, b, c, d]] = coeffs
    records = [(out, left, right, coeff) for out, cc in terms.items() for (left, right), coeff in cc.items()]
    out, left, right = np.array([r[:3] for r in records], dtype=int).T
    coeff = np.array([r[3] for r in records])

    def beta(y):
        return np.bincount(out, weights=coeff * y[left] * y[right], minlength=len(labels))
    return labels, lookup, beta


def unpack(y, v, lookup):
    n = len(v)
    f = np.array([[y[lookup[a, b, a, b]] for b in range(n)] for a in range(n)])
    c = np.array([[y[lookup[a, a, b, b]] for b in range(n)] for a in range(n)])
    f /= np.pi * (v[:, None] + v[None, :])
    p = c / (2 * np.pi * np.sqrt(v[:, None] * v[None, :]))
    np.fill_diagonal(p, 0)
    return f, p


def potential(f, p, v):
    # In the Euclidean variables x=(f_ii/sqrt(2), f_ij/sqrt(b_ij), p_ij)
    # the one-loop equations have the form x'=grad U.
    i, j = np.triu_indices(len(v), 1)
    b = 4 * v[i] * v[j] / (v[i] + v[j])**2
    d = f[i, i] + f[j, j] - f[i, j] - f[j, i]
    norm2 = np.sum(np.diag(f)**2) / 2 + np.sum(f[i, j]**2 / b + p[i, j]**2)
    cubic = -np.sum(d * p[i, j]**2) / 2
    cubic -= sum(p[a, b] * p[b, c] * p[c, a] for a, b, c in itertools.combinations(range(len(v)), 3))
    return float(norm2), float(cubic)


def integrate(y0, beta, t_max, accuracy):
    # Reparametrize the polynomial ODE by ds/dt=1/||y|| and accumulate s.
    # This integration can follow a fixed ray without stepping past a pole.
    norm = np.linalg.norm(y0)
    initial = np.r_[y0 / norm, math.log(norm), 0.]

    def rhs(_, state):
        direction = state[:-2]
        derivative = beta(direction)
        speed = np.dot(direction, derivative)
        return np.r_[derivative - speed * direction, speed, math.exp(-state[-2])]
    sol = solve_ivp(rhs, [0, t_max], initial, method="DOP853", rtol=accuracy, atol=accuracy * 1e-2,
                    dense_output=True)
    assert sol.success
    return sol


def audit(digits, accuracy):
    k, speed, forward, same, cooper = physical_projection(digits)
    v = speed / 1e-16
    labels, lookup, beta = shell_equation(v, k)
    assert len(labels) == 45
    y = np.array([forward[a, b] if a == c and b == d else cooper[a, c] for a, b, c, d in labels]) / 1e-4
    f, p = unpack(y, v, lookup)
    n = len(v)
    diag = np.diag(f)
    delta = diag[:, None] + diag[None, :] - f - f.T
    result = dict(physical_input_sha256={str(file.relative_to(REPO)): hashlib.sha256(file.read_bytes()).hexdigest()
                                        for file in [INPUT, CERTIFICATE, GEOMETRY, QUARTIC]},
                  mpmath=mpmath.__version__, numpy=np.__version__, scipy=scipy.__version__,
                  decimal_digits_for_clock_and_modes=digits, sources_on_two_cells="full archived quartic, vacuum normal ordered",
                  cell_slopes=speed.tolist(), signed_right_momenta=k.tolist(),
                  pair_kinematics={**kinematics(k), **exact_pair_exclusions()},
                  gamma_RL_per_g2t0=forward.tolist(), gamma_RR_per_g2t0=same.tolist(),
                  gamma_RLpair_per_g2t0=cooper.tolist(), log_time_scale="s=1e12*g^2*log(E0/E)",
                  initial_Delta_minus_two_per_1e12g2=delta.tolist(),
                  normalized_f0_per_1e12g2=f.tolist(), normalized_p0_per_1e12g2=p.tolist(),
                  normalized_forward_max=float(np.max(np.abs(f))), normalized_pair_max=float(np.max(np.abs(p))),
                  normalized_same_chirality_max=float(np.max(abs(same / (1e-4 * np.pi * (v[:,None]+v[None,:]))))),
                  potential_initial=potential(f, p, v),
                  gaussian_finite_difference_checks=gaussian_check(forward/1e-4, same/1e-4, v, delta))
    # t measures accumulated unnormalized scattering norm; it can be large
    # because 2*pi*v was not absorbed into the tensor coordinates above.
    sample_t = [0, 3, 10, 20, 40, 80, 160, 320, 640, 1000]
    trajectories = []
    for tol in [accuracy * 20, accuracy]:
        sol = integrate(y, beta, sample_t[-1], tol)
        samples = []
        for t in sample_t:
            state = sol.sol(t)
            g = state[:-2] * np.exp(state[-2])
            f1, p1 = unpack(g, v, lookup)
            norm2, U = potential(f1, p1, v)
            samples.append(dict(t=t, s=float(state[-1]), max_normalized_f=float(np.max(abs(f1))),
                                max_normalized_p=float(np.max(abs(p1))), log_tensor_norm=float(state[-2]),
                                unit_direction_error=float(abs(np.linalg.norm(state[:-2]) - 1)),
                                potential=U, potential_pole_bound_s=float(state[-1] + norm2 / (3 * U)) if U > 0 else None))
        fixed_s = []
        for s in [1, 2, 3, 4, 5, 6]:
            t = brentq(lambda t: sol.sol(t)[-1] - s, 0, sample_t[-1])
            state = sol.sol(t)
            f1, p1 = unpack(state[:-2] * np.exp(state[-2]), v, lookup)
            norm2, U = potential(f1, p1, v)
            fixed_s.append(dict(s=s, P24=float(p1[1, 3]), norm2=norm2, potential=U,
                                potential_pole_bound_s=float(s + norm2/(3*U)) if U > 0 else None))
        direction = sol.y[:-2, -1]
        f_ray, p_ray = unpack(direction, v, lookup)
        scale = np.max(abs(p_ray))
        trajectories.append(dict(rtol=tol, n_function_evaluations=sol.nfev, samples=samples, fixed_s=fixed_s,
                                 last_f_over_max_abs_p=(f_ray/scale).tolist(), last_p_over_max_abs_p=(p_ray/scale).tolist()))
    result["trajectories"] = trajectories
    # Solve the isolated two-channel fixed ray for the dominant observed pair.
    i, j = 1, 3
    b = 4*v[i]*v[j] / (v[i]+v[j])**2
    a = (2*(1+b))**(-0.5)
    nu = a*a+a
    assert 0.5 < nu < 1.0
    predicted = np.zeros((n,n))
    predicted[i, i] = predicted[j, j] = -a
    predicted[i,j] = predicted[j,i] = b*a
    result["isolated_24_ray"] = dict(rho24=float(b), P24_pole_residue=float(a),
        F22_over_absP24=float(-a), F44_over_absP24=float(-a), F24_over_absP24=float(b*a),
        spectator_positive_exponent=float(nu), spectator_negative_exponent=float(a*a-a),
        largest_spectator_relative_power=float(1-nu),
        max_f_ratio_discrepancy_at_last_point=float(np.max(abs(predicted-trajectories[-1]["last_f_over_max_abs_p"]))))
    return result


def compare_vertices(audit, file):
    reference = json.loads(file.read_text())
    names = {"F_RL": "gamma_RL_per_g2t0", "F_RR": "gamma_RR_per_g2t0", "C_RL": "gamma_RLpair_per_g2t0",
             "v": "cell_slopes", "delta_coefficient": "initial_Delta_minus_two_per_1e12g2"}
    differences = {}
    for reference_key, audit_key in names.items():
        scale = 1e12 if reference_key == "delta_coefficient" else 1
        difference = np.asarray(audit[audit_key])-np.asarray(reference[reference_key])/scale
        differences[audit_key] = float(np.max(abs(difference)))
    assert max(differences[name] for name in names.values() if name.startswith("gamma_")) < 1e-14
    return dict(reference_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
                max_absolute_deviation_from_enclosure_centres=differences)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=int, default=65)
    parser.add_argument("--accuracy", type=float, default=2e-12)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--compare", type=Path, help="optional independently certified vertices JSON")
    args = parser.parse_args()
    result = audit(args.digits, args.accuracy)
    if args.compare:
        result["peer_comparison_after_independent_flow"] = compare_vertices(result, args.compare)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
