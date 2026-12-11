"""Independent exact diagonalisation of the microscopic qubit ring (microED).

Own implementation; does not import the perturbative Schur hierarchy.
Conventions (same physical model as exchange_order/micro.py, re-derived here):
  bit j of an integer = occupation of site j; b^dag|0>=|1>.
  bond (j, j+1):  v n n + u/2 (n x 1 + 1 x n)
                  + [ t b x b^dag + p b^dag x b^dag + f/2 (b^dag x 1 + 1 x b^dag)
                      + a n x b^dag + b b^dag x n + h.c. ]
  H(eps) = sum_k eps^k ( sum_bonds bond_k + s_k L ).
Translation T moves site j -> j+1 (bit rotation left).  Momentum states
  |r,K> = sqrt(p_r)/L sum_{j=0}^{L-1} e^{-iKj} T^j |r>,  K = 2 pi k / L, k p_r = 0 mod L.
"""
import numpy as np
from scipy import sparse

KEYS = ('v', 'u', 't', 'p', 'f', 'a', 'b')
_n = np.diag([0., 1.]); _bd = np.array([[0., 0.], [1., 0.]]); _b = _bd.T; _I = np.eye(2)


def bond(v=0., u=0., t=0., p=0., f=0., a=0., b=0.):
    """4x4 bond matrix, basis index 2*n_left + n_right, built from Kronecker products."""
    K = np.kron
    off = (t*K(_b, _bd) + p*K(_bd, _bd) + f/2*(K(_bd, _I) + K(_I, _bd))
           + a*K(_n, _bd) + b*K(_bd, _n)).astype(complex)
    return v*K(_n, _n) + u/2*(K(_n, _I) + K(_I, _n)) + off + off.conj().T


def jets_default(q):
    """Default series of resonant_liquids/higher_jets (alpha=beta=tau=mu6=0)."""
    u6, t6, c6 = (50., -24., 2.) if q == 1 else (332/3, -80., 18.)
    return {0: dict(v=1.), 1: dict(a=1., b=-1.), 2: dict(u=2., t=-1., p=float(q)),
            4: dict(u=-(4+4*q+2*q*q), t=2.+2*q, s=float(q*q)),
            6: dict(u=u6, t=t6, s=-c6)}


def add(J, extra):
    out = {k: dict(d) for k, d in J.items()}
    for k, d in extra.items():
        out.setdefault(k, {})
        for key, val in d.items():
            out[k][key] = out[k].get(key, 0) + val
    return out


def bond_eps(J, eps):
    """Total bond matrix and scalar at parameter eps (eps may be complex)."""
    h = np.zeros((4, 4), complex); s = 0.
    for k, d in J.items():
        bd = {key: d[key] for key in KEYS if key in d}
        hk = bond(**bd)
        # H_k Hermitian; at complex eps the series is sum eps^k H_k (not Hermitian)
        h = h + eps**k*hk
        s = s + eps**k*d.get('s', 0.)
    return h, s


def apply_bonds(L, states, h):
    """For each input state (column index c), list (out_state, column, amplitude) of H|state>
    for H = sum over ring bonds of the 4x4 matrix h."""
    s = np.asarray(states, dtype=np.int64)
    idx = np.arange(len(s))
    outs, cols, amps = [], [], []
    for j in range(L):
        k = (j+1) % L
        loc = 2*((s >> j) & 1) + ((s >> k) & 1)
        clr = s & ~((1 << j) | (1 << k))
        for r in range(4):
            amp = h[r, loc]
            nz = amp != 0
            outs.append(clr[nz] | ((r >> 1) << j) | ((r & 1) << k))
            cols.append(idx[nz]); amps.append(amp[nz])
    return np.concatenate(outs), np.concatenate(cols), np.concatenate(amps)


def full_H(L, J, eps):
    h, s = bond_eps(J, eps)
    allst = np.arange(1 << L)
    o, c, a = apply_bonds(L, allst, h)
    M = sparse.csr_matrix((a, (o, c)), shape=(1 << L,)*2)
    return M + s*L*sparse.identity(1 << L, format='csr')


def rot(s, d, L):
    d %= L
    mask = (1 << L) - 1
    return ((s << d) | (s >> (L-d))) & mask if d else s


class Momentum:
    """Translation orbits of all 2^L states."""
    def __init__(self, L):
        self.L = L
        s = np.arange(1 << L, dtype=np.int64)
        rep = s.copy(); dstar = np.zeros_like(s)
        per = np.full(len(s), L, dtype=np.int64)
        for d in range(1, L):
            r = rot(s, d, L)
            better = r < rep
            rep[better] = r[better]; dstar[better] = d
            per[(r == s) & (per == L)] = d
        # per: smallest d with T^d s = s  (loop assigns first hit only)
        self.rep_of = rep
        # state s = T^{shift} rep  with shift = -dstar
        self.shift_of = (-dstar) % L
        self.reps = np.flatnonzero(rep == s)
        self.per = per[self.reps]
        self.index_of = -np.ones(1 << L, dtype=np.int64)
        self.index_of[self.reps] = np.arange(len(self.reps))

    def sector(self, k):
        L = self.L
        ok = (k*self.per) % L == 0
        return self.reps[ok], self.per[ok]

    def H_K(self, k, h, s, reps=None, pers=None):
        """Sparse H in the momentum-k basis of the given reps (default: all reps allowed at k)."""
        L = self.L
        if reps is None:
            reps, pers = self.sector(k)
        K = 2*np.pi*k/L
        pos = -np.ones(1 << L, dtype=np.int64)
        pos[reps] = np.arange(len(reps))
        o, c, a = apply_bonds(L, reps, h)
        r2 = self.rep_of[o]; d = self.shift_of[o]
        row = pos[r2]
        keep = row >= 0  # reps outside the given list (other k / excluded) are dropped
        # elements to states with incompatible period vanish after summation; dropped here
        row, c, a, d, r2 = row[keep], c[keep], a[keep], d[keep], r2[keep]
        pr2 = pers[row]
        val = a*np.exp(1j*K*d)*np.sqrt(pers[c]/pr2)
        M = sparse.csr_matrix((val, (row, c)), shape=(len(reps),)*2)
        M = M + s*L*sparse.identity(len(reps), format='csr')
        return M, reps, pers


def blockade(s, L):
    return (s & rot(s, 1, L)) == 0


def gaps(s, L):
    occ = [j for j in range(L) if (s >> j) & 1]
    if len(occ) == 0:
        return occ, []
    return occ, [(occ[(i+1) % len(occ)] - occ[i]) % L or L for i in range(len(occ))]
