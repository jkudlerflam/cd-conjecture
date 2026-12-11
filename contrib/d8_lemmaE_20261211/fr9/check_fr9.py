"""FR9 checks (numpy only).  Run:  python3 check_fr9.py   (writes check_fr9.json)

T1  zero single-particle levels of the XX ring (mu = 0), both twists s, J = 3..40.
T2  Theorem S (soft/hard factorization) on random balanced words of elementary factors,
    arbitrary operator order and times, sectors A and P, several cutoffs delta.
T3  Theorem S for products of interacting local even insertions W_j = 1 + lam*Q_j
    (quartic + quadratic, some across the cut) at three times = Dyson/T e^W terms.
T4  hard covariance bound  sup_tau ||g_1(tau)|| <= 1/(1 - e^{-beta delta})  (sector P).
T5  Proposition T(a): spin XXZ ring, |log Z - log Z_{+,A}| <= beta ||D||  and the 4-term
    spin-structure sum (including the J = 0 mod 4 XX case where Z_{-,P} = 0).
T6  regulator: Z(eta) = Tr[e^{i(pi-eta)N} e^{-beta H}] -> Z_P, normalized propagator ~ 1/eta.
T7  Dirichlet obstruction to option (4): J*min|eps| for an incommensurate filling.
"""
import json, sys, time, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fr9lib import ring_h, FreeRing, jw_ops, parity_diag

out = {}
t0 = time.time()
rng = np.random.default_rng(20261211)

# ------------------------------------------------------------------ T1
T1 = []
for J in range(3, 41):
    for s in (+1, -1):
        e = np.linalg.eigvalsh(ring_h(J, s))
        T1.append(dict(J=J, s=s, min_abs_eps=float(np.min(np.abs(e)))))
zero_rule_ok = all(((r['min_abs_eps'] < 1e-12) == ((r['s'] == -1 and r['J'] % 4 == 0) or
                                                   (r['s'] == +1 and r['J'] % 4 == 2))) for r in T1)
odd_bound_ok = all(abs(r['min_abs_eps'] - 2 * np.sin(np.pi / (2 * r['J']))) < 1e-12
                   for r in T1 if r['J'] % 2 == 1)
out['T1'] = dict(zero_iff=("s=-1 & J=0 mod 4  or  s=+1 & J=2 mod 4"), zero_rule_ok=zero_rule_ok,
                 odd_J_min_equals_2sin_pi_over_2J=odd_bound_ok,
                 sample=[r for r in T1 if r['J'] in (7, 8, 9, 10)])
print('T1', zero_rule_ok, odd_bound_ok)

# ------------------------------------------------------------------ models
def models():
    yield 'XX J=8 s=-1 mu=0 (exact zeros k=+-pi/2)', ring_h(8, -1)
    yield 'XX J=6 s=+1 mu=0 (exact zeros)', ring_h(6, +1)
    yield 'XX J=4 s=-1 mu=0 (exact zeros)', ring_h(4, -1)
    yield 'XX J=8 s=-1 mu=1e-3 (near zeros)', ring_h(8, -1, mu=1e-3)
    yield 'J=7 s=+1 t2=0.4 mu=0.3 (generic)', ring_h(7, +1, t2=0.4, mu=0.3)
    # random complex hermitian NN+NNN ring with a forced exact zero level
    J = 7; h = ring_h(J, -1, t2=0.37, mu=0.1)
    h = h + 0.3j * (np.diag(np.ones(J - 1), 1) - np.diag(np.ones(J - 1), -1))
    e, U = np.linalg.eigh(h); e[3] = 0.0; e[4] = 2e-4
    yield 'random complex J=7 (forced eps=0 and 2e-4)', (U * e) @ U.conj().T

def rand_word(J, nc, beta, ordered):
    w = [('c', int(rng.integers(J)), 0.) for _ in range(nc)] + \
        [('cd', int(rng.integers(J)), 0.) for _ in range(nc)]
    rng.shuffle(w)
    ts = rng.uniform(0, beta, len(w))
    if ordered:
        ts = np.sort(ts)[::-1]
    return [(k, x, float(t)) for (k, x, _), t in zip(w, ts)]

# ------------------------------------------------------------------ T2
T2 = []; worst2 = 0.0
beta = 3.0
for name, h in models():
    R = FreeRing(h, beta)
    J = h.shape[0]
    for trial in range(6):
        word = rand_word(J, int(rng.integers(1, 4)), beta, ordered=(trial % 2 == 0))
        vals = {b: R.trace([(1, word)], b) for b in 'AP'}
        scale = max(abs(vals['A']), abs(vals['P']))
        for b in 'AP':
            for d in (1e-6, 0.5, 1.2):
                rhs = R.factorized([(1, word)], d, b)
                err = abs(rhs - vals[b]) / scale
                worst2 = max(worst2, err)
                T2.append(dict(model=name, trial=trial, b=b, delta=d, m_soft=len(R.soft),
                               lhs=[vals[b].real, vals[b].imag], rel_err=err))
out['T2'] = dict(n=len(T2), worst_rel_err=worst2, rows=T2)
print('T2', len(T2), worst2, time.time() - t0)

# ------------------------------------------------------------------ T3
def nn(x, y, t):        # n_x n_y as list of (coef, word); n = c^dag c
    return [(1.0, [('cd', x, t), ('c', x, t), ('cd', y, t), ('c', y, t)])]
def hop(x, y, t, a):
    return [(a, [('cd', x, t), ('c', y, t)]), (np.conj(a), [('cd', y, t), ('c', x, t)])]
def pairhop(x, y, z, t, a):  # c^dag_x n_y c_z + h.c.
    return [(a, [('cd', x, t), ('cd', y, t), ('c', y, t), ('c', z, t)]),
            (np.conj(a), [('cd', z, t), ('cd', y, t), ('c', y, t), ('c', x, t)])]

def insertion(J, t, lam, kind):
    one = [(1.0, [])]
    if kind == 'exp_nn':      # exact exponential e^{lam n_x n_{x+1}} = 1 + (e^lam - 1) n n, across the cut
        x = J - 1
        return one + [(np.expm1(lam) * c, w) for c, w in nn(x, 0, t)]
    if kind == 'mixed':
        x = int(rng.integers(J))
        q = nn(x, (x + 1) % J, t) + hop(x, (x + 2) % J, t, 0.3 + 0.2j) + \
            pairhop(x, (x + 1) % J, (x + 2) % J, t, -0.5 + 0.1j)
        return one + [(lam * c, w) for c, w in q]

def prod_words(*ins):
    res = [(1.0, [])]
    for W in ins:   # leftmost = latest time
        res = [(c1 * c2, w1 + w2) for c1, w1 in res for c2, w2 in W]
    return res

T3 = []; worst3 = 0.0
beta = 2.5
for name, h in list(models())[:4]:
    R = FreeRing(h, beta)
    J = h.shape[0]
    for trial in range(2):
        ts = np.sort(rng.uniform(0, beta, 3))[::-1]
        kinds = ['exp_nn', 'mixed', 'mixed'] if trial == 0 else ['mixed', 'exp_nn', 'mixed']
        Ws = [insertion(J, float(t), 0.7, k) for t, k in zip(ts, kinds)]
        wc = prod_words(*Ws)
        vals = {b: R.trace(wc, b) for b in 'AP'}
        for b in 'AP':
            for d in (1e-6, 0.5):
                rhs = R.factorized(wc, d, b)
                err = abs(rhs - vals[b]) / max(abs(vals['A']), 1e-300)
                worst3 = max(worst3, err)
                T3.append(dict(model=name, trial=trial, b=b, delta=d, m_soft=len(R.soft),
                               lhs=[vals[b].real, vals[b].imag], rhs=[rhs.real, rhs.imag], rel_err=err))
out['T3'] = dict(n=len(T3), worst_rel_err=worst3, rows=T3)
print('T3', len(T3), worst3, time.time() - t0)

# ------------------------------------------------------------------ T4
T4 = []
for name, h in models():
    for beta in (1.0, 5.0, 40.0):
        R = FreeRing(h, beta)
        for d in (0.05, 0.3, 1.0):
            R.setup_split(d, 'P')
            if not R.hard:
                continue
            taus = np.linspace(1e-6, beta - 1e-6, 401)
            sup = max(np.linalg.norm(R.hard_cov(tau), 2) for tau in taus)
            mineps = float(np.min(np.abs(R.eps[R.hard])))
            bound = 1.0 / (1.0 - np.exp(-beta * d))
            # unsplit normalized covariance (all modes as 'hard'), when it exists
            mz = np.min(np.abs(1 - np.exp(-beta * R.eps)))
            full = (1.0 / mz) if mz > 1e-13 else None    # None: normalized P-measure does not exist
            T4.append(dict(model=name, beta=beta, delta=d, sup_norm=float(sup), bound=float(bound),
                           ok=bool(sup <= bound * (1 + 1e-12)), unsplit_norm=full))
out['T4'] = dict(all_ok=all(r['ok'] for r in T4), rows=T4)
print('T4', out['T4']['all_ok'], time.time() - t0)

# ------------------------------------------------------------------ T5: spin ring vs sectors
def spin_xxz(J, Jz, mu):
    sx = np.array([[0, 1], [1, 0]]); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.])
    def site(o, j):
        m = np.eye(1)
        for i in range(J):
            m = np.kron(m, o if i == j else np.eye(2))
        return m
    H = 0
    for j in range(J):
        k = (j + 1) % J
        # -(1/2)(XX+YY) = -(s+s- + h.c.) : hopping amplitude 1;  n = (1 - Z)/2
        H = H - 0.5 * (site(sx, j) @ site(sx, k) + site(sy, j) @ site(sy, k))
        H = H + Jz * (np.eye(2 ** J) - site(sz, j)) @ (np.eye(2 ** J) - site(sz, k)) / 4
        H = H - mu * (np.eye(2 ** J) - site(sz, j)) / 2
    return H

def ferm_H(J, s, Jz, mu):
    c = jw_ops(J)   # here a_j = local JW fermions on sites (mode 0 leftmost)
    cd = [x.T for x in c]
    n = [cd[j] @ c[j] for j in range(J)]
    H = 0
    for j in range(J):
        k = (j + 1) % J
        amp = -1.0 * ((-s) if k < j else 1.0)
        H = H + amp * (cd[j] @ c[k] + cd[k] @ c[j]) + Jz * n[j] @ n[k] - mu * n[j]
    return H

def logtrexp(H, beta, W=None):
    e, V = np.linalg.eigh(H)
    if W is None:
        m = e.min(); return -beta * m + np.log(np.sum(np.exp(-beta * (e - m))))
    return np.sum(np.exp(-beta * e) * np.einsum('ij,ij->j', V.conj(), W @ V)).real

T5 = []
for (J, Jz, mu) in ((8, 0.0, 0.0), (8, 0.7, 0.3), (7, 0.7, 0.0), (6, -0.4, 0.1)):
    Hs = spin_xxz(J, Jz, mu)
    Hp, Hm = ferm_H(J, +1, Jz, mu), ferm_H(J, -1, Jz, mu)
    P = np.diag(parity_diag(J)[0])
    Dn = np.linalg.norm(Hm - Hp, 2)
    for beta in (0.5, 2.0, 8.0, 30.0):
        lZ = logtrexp(Hs, beta); lZA = logtrexp(Hp, beta)
        ZsA = {s: np.exp(logtrexp(H, beta) - lZ) for s, H in ((1, Hp), (-1, Hm))}
        ZsP = {s: logtrexp(H, beta, P) / np.exp(lZ) for s, H in ((1, Hp), (-1, Hm))}
        four = 0.5 * sum(ZsA[s] + s * ZsP[s] for s in (1, -1))
        T5.append(dict(J=J, Jz=Jz, mu=mu, beta=beta, normD=float(Dn),
                       logZ_minus_logZplusA=float(lZ - lZA), bound=float(beta * Dn),
                       ok=bool(abs(lZ - lZA) <= beta * Dn + 1e-9),
                       four_term_sum_over_Z=float(four), Z_minusP_over_Z=float(ZsP[-1])))
out['T5'] = dict(all_ok=all(r['ok'] for r in T5),
                 four_term_ok=all(abs(r['four_term_sum_over_Z'] - 1) < 1e-10 for r in T5), rows=T5)
print('T5', out['T5']['all_ok'], out['T5']['four_term_ok'], time.time() - t0)

# ------------------------------------------------------------------ T6: regulator
beta = 3.0
R = FreeRing(ring_h(8, -1), beta)
ZP = R.trace([(1, [])], 'P')
rows = []
for eta in (1.0, 0.1, 0.01, 0.001):
    wN = np.exp(1j * (np.pi - eta) * R.Nd)
    Zeta = np.sum(wN * np.exp(-beta * R.E))
    gnorm = 1 / np.min(np.abs(1 - np.exp(1j * eta) * np.exp(-beta * R.eps)))
    rows.append(dict(eta=eta, Z_A=float(R.trace([(1, [])], 'A').real), Z_eta=[Zeta.real, Zeta.imag], abs_Z_eta_minus_ZP=float(abs(Zeta - ZP)),
                     normalized_cov_norm=float(gnorm), eta_times_norm=float(eta * gnorm)))
out['T6'] = dict(ZP=[ZP.real, ZP.imag], rows=rows)
print('T6', rows[-1])

# ------------------------------------------------------------------ T7: Dirichlet
mu = 0.3
rows = []
for J in range(4, 801):
    m = min(np.min(np.abs(np.linalg.eigvalsh(ring_h(J, s, mu=mu)))) if J < 60 else
            np.min(np.abs(-2 * np.cos((2 * np.pi * (np.arange(J) + (0.5 if s == 1 else 0))) / J) - mu))
            for s in (1, -1))
    rows.append((J, float(J * m)))
rows.sort(key=lambda r: r[1])
out['T7'] = dict(mu=mu, kF_over_pi=float(np.arccos(-mu / 2) / np.pi),
                 smallest_J_times_min_eps=rows[:10],
                 note="J*min_k|eps_k| (min over both s) is not bounded below: Dirichlet")
print('T7', rows[:5])
out['runtime_s'] = time.time() - t0
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check_fr9.json'), 'w'), indent=1)
print('done', out['runtime_s'])
