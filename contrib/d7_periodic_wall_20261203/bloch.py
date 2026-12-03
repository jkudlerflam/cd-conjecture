"""Bloch symbol of the head-wall chain at order lambda^2 g^2 and its Fermi points.

H(k) = M_gen + M_ctrl + sum_r (e^{ikr} T_r + h.c.),   (T_r)_{ij} = h[(c,i),(c+r,j)].

Blocks come from wallseg.py: leading order (coefficient of Db^-2) or finite Db, read off
the middle of a hard-walled open segment.  Energies in units of u = max|T_1|.

Controls (first order in each weak coupling, clock ground state of every cell, walker at
p = 0..n with weight |v_p|^2; bit i is R-typed iff p <= i, r_i = sum_{p<=i} |v_p|^2):
  mu    uniform chemical potential (L1 and R1 fields equal)            diag 1
  hR    extra field on R1 (field on R1 minus field on L1)              diag r_i
  nWR   projector on the two-site state  W R1                          diag |v_i|^2
  nLW   projector on  L1 W                                             diag |v_{i+1}|^2
  nRW   projector on  R1 W  (only the wall follows an R datum)         delta_{i,n-1} (1-|v_n|^2)
  nWL   projector on  W L1  (only the wall precedes an L datum)        delta_{i,0} (1-|v_0|^2)
  kR    R-R exchange |R1 R0><R0 R1| kR + h.c.  (complex)                M_{i,i+1} = kR r_i
  kL    L-L exchange, complex                                         M_{i,i+1} = kL (1-r_{i+1})
certify.py of Nov 30 uses mu and kR only; the d7 campaign of Nov 29 used the L1/R1 fields,
both exchanges and the W R1 projector on the original bond.
"""
import json, os
import numpy as np
from wallseg import Segment, clock

HERE = os.path.dirname(os.path.abspath(__file__))
CTRL = ("mu", "hR", "nWR", "nLW", "nRW", "nWL", "kRre", "kRim", "kLre", "kLim")


def blocks(n, Db=None, K=None, cache=True):
    """(Mgen, [T1, T2, ...]) in absolute units.  Db=None: leading coefficient of Db^-2."""
    tag = "leading" if Db is None else "Db%g" % Db
    K = K or 3
    fn = os.path.join(HERE, "data", "blocks_n%d_K%d_%s.json" % (n, K, tag))
    if cache and os.path.exists(fn):
        d = json.load(open(fn))
        return np.array(d["M"]), [np.array(t) for t in d["T"]]
    seg = Segment(n, K, "hard", "leading" if Db is None else "full").factor(Db)
    eps, e0 = seg.one_body()
    c = (K - 1) // 2
    blk = lambda a, b: eps[a * n:(a + 1) * n, b * n:(b + 1) * n]
    M = blk(c, c)
    T = [blk(c, c + r) for r in range(1, K - c)]
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    json.dump(dict(n=n, K=K, Db=Db, states=seg.N, margin=seg.margin, vacuum=e0,
                   M=M.tolist(), T=[t.tolist() for t in T], eps=eps.tolist()), open(fn, "w"))
    return M, T


def profiles(n):
    v, _ = clock(n)
    v2 = np.array(v) ** 2
    r = np.cumsum(v2)[:n]
    P = {}
    P["mu"] = np.eye(n)
    P["hR"] = np.diag(r)
    P["nWR"] = np.diag(v2[:n])
    P["nLW"] = np.diag(v2[1:])
    e = np.zeros(n); e[-1] = 1 - v2[n]; P["nRW"] = np.diag(e)
    e = np.zeros(n); e[0] = 1 - v2[0]; P["nWL"] = np.diag(e)
    sR = np.zeros((n, n)); sL = np.zeros((n, n))
    for i in range(n - 1):
        sR[i, i + 1] = r[i]; sL[i, i + 1] = 1 - r[i + 1]
    P["kRre"] = sR + sR.T
    P["kRim"] = 1j * (sR - sR.T)
    P["kLre"] = sL + sL.T
    P["kLim"] = 1j * (sL - sL.T)
    return P


def control_matrix(n, params, P=None):
    P = P or profiles(n)
    C = np.zeros((n, n), complex)
    for k, x in params.items():
        C += x * P[k]
    return C


def det_fourier(M, Ts, nsamp=None):
    """Fourier coefficients c_j (j = -R..R) of f(k) = det H(k), R = n * range."""
    n = M.shape[0]
    R = n * len(Ts)
    N = nsamp or (4 * R + 4)
    ks = 2 * np.pi * np.arange(N) / N
    f = np.array([np.linalg.det(symbol(M, Ts, k)).real for k in ks])
    c = np.fft.fft(f) / N
    return np.array([c[j % N] for j in range(-R, R + 1)])


def det_fourier_mp(M, Ts, dps=40):
    """As det_fourier, in mpmath (needed when the top harmonic is ~1e-14 of the entries)."""
    import mpmath as mp
    mp.mp.dps = dps
    n = M.shape[0]
    R = n * len(Ts)
    N = 4 * R + 4
    Mm = mp.matrix([[mp.mpc(complex(x)) for x in row] for row in M])
    Tm = [mp.matrix([[mp.mpc(complex(x)) for x in row] for row in T]) for T in Ts]
    TmH = [T.H for T in Tm]
    vals = []
    for s in range(N):
        k = 2 * mp.pi * s / N
        H = Mm.copy()
        for r, (T, TH) in enumerate(zip(Tm, TmH), start=1):
            H += mp.exp(1j * k * r) * T + mp.exp(-1j * k * r) * TH
        vals.append(mp.re(mp.det(H)))
    out = []
    for j in range(-R, R + 1):
        c = sum(vals[s] * mp.exp(-2j * mp.pi * j * s / N) for s in range(N)) / N
        out.append(complex(c))
    return np.array(out)


def symbol(M, Ts, k):
    H = M.astype(complex).copy()
    for r, T in enumerate(Ts, start=1):
        H += np.exp(1j * k * r) * T + np.exp(-1j * k * r) * T.conj().T
    return H


def roots_on_circle(c, tol=1e-7):
    """Momenta of the unit-circle roots of sum_j c_j z^j (c Hermitian-symmetric).
    binary64, and harmonics below 1e-13 of the largest are dropped: adequate for n <= 3 only;
    at n = 4 the top harmonic is ~1e-13 of the others (use witness_mp.Sym.roots)."""
    R = (len(c) - 1) // 2
    # strip vanishing leading coefficients
    a = np.array(c[::-1])           # highest power first: z^R ... z^-R
    scale = abs(a).max()
    while len(a) > 1 and abs(a[0]) < 1e-13 * scale and abs(a[-1]) < 1e-13 * scale:
        a = a[1:-1]
    z = np.roots(a)
    on = z[abs(abs(z) - 1) < tol]
    return np.sort(np.angle(on)), z


def count_sign_changes(M, Ts, N=40001):
    ks = np.linspace(-np.pi, np.pi, N)
    d = np.array([np.linalg.det(symbol(M, Ts, k)).real for k in ks])
    return int(np.sum(np.sign(d[1:]) != np.sign(d[:-1]))), d
