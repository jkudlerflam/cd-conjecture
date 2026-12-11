"""Common helpers for search_clock: d=4 bonds (clock, ladder, fermion) and central-charge estimators.

Reuses the sibling team's momentum ED (contrib/d4_nn_unbounded_20261211/numerics/tools/ed.py) read-only.
Numba cache goes to /tmp so nothing is written into the sibling folder.

Estimators (all finite-size, [numerical]):
  * Casimir:  E0(L) = e_inf L - pi v c / (6 L).  For a pair (L1, L2): c = 6 (e(L1)-e(L2)) / (pi v (1/L2^2 - 1/L1^2)),
    v = L (E_1(k0 +- 2 pi/L) - E0) / (2 pi) at L2, in the ground state's U(1) sector if one is used.
  * Ring entanglement:  S(l) = (c/3) ln[(L/pi) sin(pi l/L)] + b, fitted for l = 1..L-1 (optionally with an
    alternating term), on the ring ground state (flagged if the ground state is degenerate).
"""
import os, sys
os.environ.setdefault('NUMBA_NUM_THREADS', '2'); os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1'); os.environ.setdefault('NUMBA_CACHE_DIR', '/tmp/numba_sc')
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.abspath(os.path.join(HERE, '../../d4_nn_unbounded_20261211/numerics/tools'))
sys.path.insert(0, TOOLS)
import numpy as np
from ed import Sector as _Sector, entropies  # noqa: E402
import numba as nb


@nb.njit(cache=True)
def _matvec_csr(x, out, reps, rep_index, repof, shift, period, L, d, colptr, bout, bval, kphase, pw):
    """Same as ed._matvec but bond entries grouped by input index ab (CSR over columns): O(nnz per column)."""
    nr = reps.shape[0]
    for i in range(nr):
        out[i] = 0.0
    for i in range(nr):
        r = reps[i]
        Pr = period[r]
        xi = x[i]
        if xi == 0:
            continue
        for j in range(L):
            j2 = j + 1
            if j2 == L:
                j2 = 0
            a = (r // pw[j]) % d
            b = (r // pw[j2]) % d
            ab = a * d + b
            base = r - a * pw[j] - b * pw[j2]
            for e in range(colptr[ab], colptr[ab + 1]):
                o = bout[e]
                a2 = o // d
                b2 = o - a2 * d
                s2 = base + a2 * pw[j] + b2 * pw[j2]
                r2 = repof[s2]
                if r2 < 0:
                    continue
                i2 = rep_index[r2]
                if i2 < 0:
                    continue
                out[i2] += bval[e] * kphase[shift[s2]] * np.sqrt(Pr / period[s2]) * xi
    return out


class Sector(_Sector):
    """ed.Sector with a column-grouped matvec (identical results; faster for dense bonds)."""
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        o = np.argsort(self.bin, kind='stable')
        self.bin, self.bout, self.bval = self.bin[o], self.bout[o], self.bval[o]
        dd = self.d * self.d
        self.colptr = np.searchsorted(self.bin, np.arange(dd + 1)).astype(np.int64)

    def matvec(self, x):
        x = np.ascontiguousarray(x, complex).ravel()
        out = np.empty(self.dim, complex)
        return _matvec_csr(x, out, self.reps, self.rep_index, self.repof, self.shift, self.period, self.L, self.d,
                           self.colptr, self.bout, self.bval, self.kphase, self.pw)

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1.]).astype(complex)
SP = np.array([[0, 1], [0, 0]], complex)   # sigma^+ = |0><1| with |0> = up (Z=+1)
I4 = np.eye(4, dtype=complex)


def kron(*a):
    out = np.array([[1.0 + 0j]])
    for x in a:
        out = np.kron(out, x)
    return out


def herm(h):
    return 0.5 * (h + h.conj().T)


# ---------------------------------------------------------------- Z4 clock
W4 = np.exp(2j * np.pi / 4)
SIG = np.diag([W4 ** a for a in range(4)])            # clock sigma
TAU = np.roll(np.eye(4), 1, axis=0).astype(complex)   # shift tau|a> = |a+1>


def clock_bond(alpha, beta, extra=None):
    """H = -sum_j sum_{m=1..3} [alpha_m (sig_j^dag sig_{j+1})^m + beta_m tau_j^m].  alpha, beta: length-3 complex
    sequences (m=1,2,3); Hermiticity is enforced by symmetrising (so alpha_3 should be conj(alpha_1) for a clean
    parametrisation).  On-site terms split half/half over the two bonds."""
    h = np.zeros((16, 16), complex)
    for m in range(1, 4):
        A = np.linalg.matrix_power(SIG.conj().T, m); B = np.linalg.matrix_power(SIG, m)
        h -= alpha[m - 1] * np.kron(A, B)
        T = np.linalg.matrix_power(TAU, m)
        h -= beta[m - 1] * 0.5 * (np.kron(T, I4) + np.kron(I4, T))
    if extra is not None:
        h += extra
    return herm(h)


def at_bond(lam, J=1.0, g=1.0):
    """Ashkin-Teller as Z4 clock: alpha = (J, lam*J, J)/... ; self-dual if g == J.  (lam=1: 4-state Potts.)"""
    return clock_bond([J, lam * J, J], [g, lam * g, g])


# ---------------------------------------------------------------- ladders: site = (A,B), index 2a_A + a_B
def ladder_bond(hA=None, hB=None, onsite=None, inter=None):
    """hA on (A_j,A_{j+1}), hB on (B_j,B_{j+1}) [4x4]; onsite on (A_j,B_j) [4x4] split half/half;
    inter: full 16x16 operator already in (A_j B_j A_{j+1} B_{j+1}) order."""
    def perm(op4):
        T = op4.reshape([2] * 8).transpose(0, 2, 1, 3, 4, 6, 5, 7)
        return T.reshape(16, 16)
    h = np.zeros((16, 16), complex)
    if hA is not None:
        h += perm(np.kron(hA, I4))
    if hB is not None:
        h += perm(np.kron(I4, hB))
    if onsite is not None:
        h += 0.5 * (np.kron(onsite, I4) + np.kron(I4, onsite))
    if inter is not None:
        h += inter
    return h


def xxz(J=1.0, D=1.0):
    return J * (kron(X, X) + kron(Y, Y) + D * kron(Z, Z)) / 4


def su4_swap():
    P = np.zeros((16, 16), complex)
    for a in range(4):
        for b in range(4):
            P[b * 4 + a, a * 4 + b] = 1
    return P


# ---------------------------------------------------------------- fermions on two sites (4 modes)
def jw_modes(nmodes=4):
    """Annihilators c_0..c_{n-1} on n qubits with JW strings (mode order = chain order). |1> = occupied."""
    a = np.array([[0, 1], [0, 0]], complex)   # |0><1| : annihilates occupied |1>
    zz = np.diag([1., -1.]).astype(complex)
    cs = []
    for i in range(nmodes):
        cs.append(kron(*([zz] * i + [a] + [I2] * (nmodes - i - 1))))
    return cs


def majoranas(nmodes=4):
    cs = jw_modes(nmodes)
    g = []
    for c in cs:
        g += [c + c.conj().T, 1j * (c - c.conj().T)]
    return g   # gamma_{2i}, gamma_{2i+1}


def quad_bond(A, B):
    """Translation-invariant NN Majorana-quadratic d=4 bond.  Site j has Majoranas g_{4j+a}, a=0..3.
    H = (i/4) sum_j [ sum_ab A_ab g_{j,a} g_{j,b} + 2 sum_ab B_ab g_{j,a} g_{j+1,b} ],  A real antisymmetric 4x4,
    B real 4x4.  Returned as a 16x16 bond (on-site part split half/half).  The bilinears are local on 2 sites
    because JW strings to the left of site j cancel."""
    g = majoranas(4)
    h = np.zeros((16, 16), complex)
    for a in range(4):
        for b in range(4):
            if A[a, b] != 0:
                h += 0.5 * (1j / 4) * A[a, b] * (g[a] @ g[b] + g[4 + a] @ g[4 + b])
            if B[a, b] != 0:
                h += (1j / 4) * 2 * B[a, b] * (g[a] @ g[4 + b])
    return herm(h)


def bloch_zeros(A, B, nk=20001):
    """Bogoliubov spectrum of the quadratic chain: h(k) = i(A + B e^{ik} - B^T e^{-ik}) (4x4 Hermitian).
    Returns number of zeros of det h(k) on the circle (counted via roots of z^4 det, |z|=1) and the roots."""
    import numpy.polynomial.polynomial as P
    # det(i(A + B z - B^T / z)) z^4 is a degree-8 polynomial; get it by sampling + fit (exact for degree <= 8)
    zs = np.exp(2j * np.pi * np.arange(9) / 9)
    vals = [np.linalg.det(1j * (A + B * z - B.T / z)) * z ** 4 for z in zs]
    coef = np.linalg.solve(np.vander(zs, 9, increasing=True), vals)
    roots = P.polyroots(coef) if np.abs(coef).max() > 1e-12 else np.array([])
    on = roots[np.abs(np.abs(roots) - 1) < 1e-3]   # loose: multiplicity-4 roots split by ~eps^(1/4)
    return len(on), roots


# ---------------------------------------------------------------- spectra and c estimates
def lowspec(h, L, nev=3, charges=None, Qs=None, ks=None, cache=None):
    out = []
    cache = {} if cache is None else cache
    for Q in ([None] if charges is None else Qs):
        for n in (range(L) if ks is None else ks):
            sec = Sector(h, 4, L, n % L, charges if Q is not None else None, Q, cache=cache)
            w = sec.lowest(nev, tol=1e-9)
            out += [(float(e), n % L, Q) for e in w]
    return sorted(out)


def gs_vector(h, L, n, charges=None, Q=None):
    sec = Sector(h, 4, L, n, charges if Q is not None else None, Q)
    w, V = sec.lowest(2, vecs=True)
    return sec.to_full(V[:, 0]), w


def ent_c(psi, L, alt=True):
    ells = np.arange(1, L)
    S = entropies(psi, 4, L, ells)
    xl = np.log(L / np.pi * np.sin(np.pi * ells / L))
    cols = [xl / 3, np.ones_like(xl)]
    if alt:
        cols.append((-1.0) ** ells)
    p = np.linalg.lstsq(np.vstack(cols).T, S, rcond=None)[0]
    return float(p[0]), S


def analyse(h, Ls, nev=3, charges=None, Qfun=None, ent=True, ks=None, log=False, entmax=10):
    """Ground state, velocity, Casimir c for consecutive pairs in Ls, ring-entanglement c at each L (L<=10).
    Qfun(L) -> list of U(1) sectors to scan (if charges given)."""
    res = {}
    for L in Ls:
        Qs = Qfun(L) if (charges is not None and Qfun is not None) else None
        kL = ks(L) if callable(ks) else ks
        sp = lowspec(h, L, nev, charges if Qs else None, Qs, ks=kL)
        E0, n0, Q0 = sp[0]
        tol = 1e-8 * max(1, abs(E0))
        deg = sum(1 for e, n, Q in sp if e - E0 < tol)
        dk = [e - E0 for e, n, Q in sp if n in ((n0 + 1) % L, (n0 - 1) % L) and Q == Q0]
        dk = [x for x in dk if x > -1e-12]
        v = L * min(dk) / (2 * np.pi) if dk else np.nan
        gap = min([e for e, n, Q in sp if e - E0 > tol] + [np.inf]) - E0
        r = dict(L=L, E0=E0, e0=E0 / L, k0=n0, Q0=Q0, deg=deg, v=v, Lgap=L * gap,
                 x=[round((e - E0) * L / (2 * np.pi * v), 3) if v > 0 else None for e, n, Q in sp[:10]],
                 xk=[(n if n <= L // 2 else n - L) for e, n, Q in sp[:10]])
        if ent and L <= entmax:
            psi, _ = gs_vector(h, L, n0, charges if Q0 is not None else None, Q0)
            r['c_ent'], S = ent_c(psi, L)
            r['c_ent_noalt'], _ = ent_c(psi, L, alt=False)
            r['S'] = [round(float(s), 4) for s in S]
        res[L] = r
        if log:
            print({k: r[k] for k in ('L', 'E0', 'k0', 'deg', 'v', 'Lgap')}, r.get('c_ent'), flush=True)
    Ls = sorted(Ls)
    for a, b in zip(Ls[:-1], Ls[1:]):
        ea, eb = res[a]['e0'], res[b]['e0']
        cv = 6 * (ea - eb) / (np.pi * (1 / b ** 2 - 1 / a ** 2))
        res[b]['c_cas'] = cv / res[b]['v'] if res[b]['v'] > 0 else np.nan
        res[b]['pair'] = (a, b)
    return res


def summary(res):
    Ls = sorted(res)
    cc = [res[L].get('c_cas') for L in Ls if 'c_cas' in res[L]]
    ce = [res[L].get('c_ent') for L in Ls if 'c_ent' in res[L]]
    return dict(c_cas=[round(float(x), 3) for x in cc], c_ent=[round(float(x), 3) for x in ce],
                v=[round(float(res[L]['v']), 4) for L in Ls], deg=[res[L]['deg'] for L in Ls],
                k0=[res[L]['k0'] for L in Ls], Lgap=[round(float(res[L]['Lgap']), 3) for L in Ls])
