"""Dilute two-particle physics of the order-6 operator with the DIRECT exchange jet (J at eps^6).

From h6 on a ring (default jets + direct jet of strength J) read: t (hop by m), connected potentials V(d), exchange
paths.  Relative-coordinate chains per gap residue r (sites d = d_r + m n), hop -tau_P, tau_P = 2 t cos(P/2) (P = total
coarse momentum, as in exchange_order/onshell.py); the exchange couples the first sites of the r and -r chains with
lambda(P) = sum_paths J e^{iP(d1+d2)/(2m)}.
Outputs: (i) on-shell ratio R = |s| / |phi_r - phi_-r| at P=0, k->0 (basis independent), per unit J (small J) and at
J=t; (ii) lowest two-particle energies per sector (same residue vs mixed), bound states below the -2 tau_P threshold."""
import sys, json
import numpy as np
from rmicro import *
from direct import jet

q = int(sys.argv[1]); L = int(sys.argv[2])
m = 4 if q == 1 else 3
ok = (lambda g: g >= 4) if q == 1 else (lambda g: g >= 3 and g != 4)
Jd = default_jets(q)


def h6_of(J):
    w, F, info = hierarchy_H(build(L, Jd, {6: jet(q, J)} if J else {}, 6))
    return w, np.asarray(F[2].toarray() if hasattr(F[2], 'toarray') else F[2])


w, h6 = h6_of(0.0)
pos = {int(s): i for i, s in enumerate(w)}
st = lambda *xs: sum(1 << (x % L) for x in xs)
t = -h6[pos[st(m)], pos[st(0)]].real
e0 = h6[pos[0], pos[0]].real; e1 = h6[pos[st(0)], pos[st(0)]].real
dmax = (L - 1) // 2
V = {d: (h6[pos[st(0, d)], pos[st(0, d)]] - 2 * e1 + e0).real for d in range(1, dmax + 1) if ok(d)}
# relative hop check
for d in V:
    if d + m in V:
        a = h6[pos[st(0, d + m)], pos[st(0, d)]]
        assert abs(a + t) < 1e-9, (d, a)
print('t', t, 'V', {d: round(v, 6) for d, v in V.items()})
_, h6J = h6_of(1.0)
D = h6J - h6
paths = {}
for r in range(1, m):
    d0 = min(d for d in V if d % m == r)
    for y, i in pos.items():
        if bin(y).count('1') != 2 or abs(D[i, pos[st(0, d0)]]) < 1e-9:
            continue
        xs = [j for j in range(L) if y >> j & 1]
        for a_, b_ in ((xs[0], xs[1]), (xs[1], xs[0])):
            d1 = (a_ + L // 2) % L - L // 2; d2 = (b_ - d0 + L // 2) % L - L // 2
            if abs(d1) <= 6 and abs(d2) <= 6 and (b_ - a_) % L <= dmax:
                paths.setdefault(r, []).append((d1, d2, complex(D[i, pos[st(0, d0)]]), (b_ - a_) % L))
print('exchange paths per unit J (d1, d2, amp, new gap):', paths)


def chain(r, nn):
    ds = [d for d in sorted(V) if d % m == r]
    ds += [ds[-1] + m * k for k in range(1, nn - len(ds) + 1)]
    return ds[:nn]


def H_sector(rs, P, J, nn=400):
    """Block Hamiltonian over channels rs; exchange between first sites of r and -r."""
    tau = 2 * t * np.cos(P / 2)
    blocks = [chain(r, nn) for r in rs]
    N = nn * len(rs); H = np.zeros((N, N), complex)
    for b, ds in enumerate(blocks):
        for n, d in enumerate(ds):
            H[b * nn + n, b * nn + n] = V.get(d, 0.)
            if n + 1 < nn:
                H[b * nn + n, b * nn + n + 1] = H[b * nn + n + 1, b * nn + n] = -tau
    if len(rs) == 2 and J:
        ra, rb = rs
        lam = J * sum(a * np.exp(1j * P * (d1 + d2) / (2 * m)) for d1, d2, a, g in paths[ra] if g % m == rb)
        H[0, nn] += lam; H[nn, 0] += np.conj(lam)
    return H, tau


def solve(rA, rB, P, k, J):
    """Two-channel scattering, incoming in rA: returns (r, s) (reflection in A, transmission into B)."""
    tau = 2 * t * np.cos(P / 2); E = -2 * tau * np.cos(k)
    dA, dB = chain(rA, 60), chain(rB, 60)
    nv = max(len([d for d in V if d % m == rA]), len([d for d in V if d % m == rB])) + 2
    lam = J * sum(a * np.exp(1j * P * (d1 + d2) / (2 * m)) for d1, d2, a, g in paths.get(rA, []) if g % m == rB)
    N = nv; nunk = 2 * (N + 1) + 2
    M = np.zeros((nunk, nunk), complex); rhs = np.zeros(nunk, complex)
    iA = lambda n: n; iB = lambda n: N + 1 + n; ir = 2 * (N + 1); is_ = ir + 1
    row = 0
    for ch, idx, ds in (('A', iA, dA), ('B', iB, dB)):
        for n in range(N):
            M[row, idx(n)] += V.get(ds[n], 0.) - E
            if n > 0: M[row, idx(n - 1)] += -tau
            M[row, idx(n + 1)] += -tau
            if n == 0:
                M[row, iB(0) if ch == 'A' else iA(0)] += lam if ch == 'A' else np.conj(lam)
            row += 1
    n = N
    M[row, iA(n)] = 1; M[row, ir] = -np.exp(1j * k * n); rhs[row] = np.exp(-1j * k * n); row += 1
    M[row, iB(n)] = 1; M[row, is_] = -np.exp(1j * k * n); row += 1
    for ch, idx in (('A', iA), ('B', iB)):
        M[row, idx(n)] += -E; M[row, idx(n - 1)] += -tau
        if ch == 'A':
            M[row, ir] += -tau * np.exp(1j * k * (n + 1)); rhs[row] += tau * np.exp(-1j * k * (n + 1))
        else:
            M[row, is_] += -tau * np.exp(1j * k * (n + 1))
        row += 1
    sol = np.linalg.lstsq(M[:row], rhs[:row], rcond=None)[0]
    return sol[ir], sol[is_]


out = dict(q=q, L=L, t=t, V=V, paths={r: [[d1, d2, [a.real, a.imag], g] for d1, d2, a, g in p] for r, p in paths.items()})
rA = 5 % m; rB = (-5) % m
rows = []
for P in (0.0, 1.0, 2.0):
    for k in (0.01, 0.005):
        rA0, _ = solve(rA, rB, P, k, 0.0); rB0, _ = solve(rB, rA, P, k, 0.0)
        dphi = abs(np.angle(rA0 / rB0))
        _, s_small = solve(rA, rB, P, k, 1e-4)
        _, s_t = solve(rA, rB, P, k, t)
        rows.append(dict(P=P, k=k, dphi=dphi, R_per_J=abs(s_small) / 1e-4 / max(dphi, 1e-300), s_over_dphi_at_J_eq_t=abs(s_t) / max(dphi, 1e-300),
                         T_exchange_at_J_eq_t=abs(s_t) ** 2))
        print(rows[-1])
out['onshell'] = rows
# lowest energies per sector, P scan
sectors = {'same(r=0)': [0]}
for r in range(1, m):
    if r < (-r) % m:
        sectors[f'mixed(r={r},{(-r) % m})'] = [r, (-r) % m]
    elif r == (-r) % m:
        sectors[f'mixed(r={r})'] = [r]
en = {}
for Jx in (0.0, 0.5 * t, t, 2 * t, 3 * t):
    for name, rs in sectors.items():
        best = None
        for P in np.linspace(0, np.pi, 13):
            H, tau = H_sector(rs, P, Jx, nn=700)
            import scipy.linalg as sl
            e = sl.eigvalsh(H, subset_by_index=[0, 0])[0]
            if best is None or e < best[0]:
                best = (float(e), float(P), 0.)
        en[f'J={Jx:.4g}|{name}'] = dict(E_min=best[0], P=best[1], threshold=-4 * t, bound=best[0] < -4 * t - 1e-6)
        print('J', round(Jx, 4), name, en[f'J={Jx:.4g}|{name}'])
out['lowest'] = en
json.dump(out, open(f'twobody_q{q}_L{L}.json', 'w'), indent=1, default=str)

# critical |J| for a mixed-residue two-particle bound state at P=0 (bisection; like-residue sector is J-independent)
import scipy.linalg as sl
rsmix = [5 % m, (-5) % m]
def binding(Jx, P=0.0):
    H, tau = H_sector(rsmix, P, Jx, nn=1500)
    return sl.eigvalsh(H, subset_by_index=[0, 0])[0] + 2 * tau
lo, hi = 0.0, 4 * t
for _ in range(40):
    mid = (lo + hi) / 2
    if binding(mid) < -1e-7: hi = mid
    else: lo = mid
out['Jc_over_t_mixed_bound_state_P0'] = hi / t
out['binding_at_J_eq_t'] = float(binding(t)); out['binding_at_J_eq_2t'] = float(binding(2 * t))
Hs, tau = H_sector([0], 0.0, 0.0, nn=1500)
out['same_sector_binding_P0'] = float(sl.eigvalsh(Hs, subset_by_index=[0, 0])[0] + 2 * tau)
print('J_c/t (mixed bound state at P=0):', hi / t, ' same-residue binding', out['same_sector_binding_P0'])
json.dump(out, open(f'twobody_q{q}_L{L}.json', 'w'), indent=1, default=str)
