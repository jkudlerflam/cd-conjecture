"""Second-order Schrieffer-Wolff (SW) effective quadratic model of a period-2 parity-only qubit chain near blockade.

Microscopic chain (rot-frame conventions of contrib/d2_xy_yx_chirality_imps_20261118, sigma^pm with unit entries):
  bond b=(j,j+1), type o (j odd: sites A=2m-1, B=2m) or e (B=2m, A=2m+1):
     h_b = d_b s+_j s-_{j+1} + conj(d_b) s-_j s+_{j+1} + p_b s+_j s+_{j+1} + conj(p_b) s-_j s-_{j+1} + J_b Z_j Z_{j+1}
  on-site  - h_j Z_j  with h_j = J_left + J_right + dh_j   (dh = detuning from blockade; acts as chemical potential).
Uniform candidate (STATUS d=2, rot frame): d_o=d_e=delta, p_o=+1, p_e=-1, J=1, h=1.783 at delta=3/16.
Particles = down spins; vacuum all up.  Blockade manifold P = configurations without adjacent particles (H0-energy 0 when dh=0).
H_eff = P T P + P T Q (0 - H0)^{-1} Q T P, extracted numerically on an open chain (bulk coefficients), then mapped to
Jordan-Wigner fermions: quadratic part  sum t_ij c+_i c_j + sum (D_ij c+_i c+_j + h.c.)   (dilute / free-fermion level).
"""
import numpy as np
from functools import reduce

sx = np.array([[0, 1], [1, 0]], complex); sz = np.diag([1., -1.]).astype(complex)
sp = np.array([[0, 1], [0, 0]], complex); sm = sp.T.copy(); I2 = np.eye(2, dtype=complex)


def op(L, j, o):
    return reduce(np.kron, [o if k == j else I2 for k in range(L)])


def chain(L, par):
    """par: dict d=(do,de), p=(po,pe), J=(Jo,Je).  site 0 is an A site; bond (0,1) is 'o'."""
    T = np.zeros((2 ** L, 2 ** L), complex); H0 = np.zeros(2 ** L)
    zs = [np.real(np.diag(op(L, j, sz))) for j in range(L)]
    Jb = []
    for j in range(L - 1):
        t = j % 2
        d, p, J = par["d"][t], par["p"][t], par["J"][t]
        Jb.append(J)
        T += d * op(L, j, sp) @ op(L, j + 1, sm) + np.conj(d) * op(L, j, sm) @ op(L, j + 1, sp)
        T += p * op(L, j, sp) @ op(L, j + 1, sp) + np.conj(p) * op(L, j, sm) @ op(L, j + 1, sm)
        H0 += J * (zs[j] * zs[j + 1] - 1)
    for j in range(L):
        hj = (Jb[j - 1] if j > 0 else 0) + (Jb[j] if j < L - 1 else 0)
        H0 += -hj * (zs[j] - 1)
    return T, H0


def sw_eff(L, par):
    T, H0 = chain(L, par)
    occ = [((np.arange(2 ** L) >> (L - 1 - j)) & 1) for j in range(L)]   # 1 = down = particle
    occ = np.array(occ)
    adj = np.any(occ[:-1] & occ[1:], axis=0)
    Pm = ~adj
    assert np.allclose(H0[Pm], 0)
    Qm = adj
    TP = T[:, Pm]
    A = TP[Qm, :] / (-H0[Qm])[:, None]
    Heff = T[np.ix_(Pm, Pm)] + TP[Qm, :].conj().T @ A
    return Heff, Pm, occ


def jw_ops(L):
    """fermion annihilators c_j = prod_{l<j} Z_l * s+_j  (particle=down, s+ removes it)."""
    cs = []
    for j in range(L):
        cs.append(reduce(np.kron, [sz if k < j else (sp if k == j else I2) for k in range(L)]))
    return cs


def quad_coeffs(L, par):
    Heff, Pm, occ = sw_eff(L, par)
    N = 2 ** L
    H = np.zeros((N, N), complex); idx = np.where(Pm)[0]
    H[np.ix_(idx, idx)] = Heff
    vac = np.zeros(N, complex); vac[0] = 1.0       # all up = index 0
    cs = jw_ops(L)
    E0 = np.real(vac.conj() @ H @ vac)
    t = np.zeros((L, L), complex); D = np.zeros((L, L), complex)
    for i in range(L):
        for j in range(L):
            vi = cs[i].conj().T @ vac; vj = cs[j].conj().T @ vac
            t[i, j] = vi.conj() @ H @ vj - (E0 if i == j else 0)
            if i < j:
                v2 = cs[i].conj().T @ (cs[j].conj().T @ vac)       # c+_i c+_j |0>
                D[i, j] = v2.conj() @ H @ vac
    return E0, t, D


def bulk(L, par):
    """return bulk coefficients relative to A site a=L//2-1 (even index, A) and B site b=a+1."""
    E0, t, D = quad_coeffs(L, par)
    a = (L // 2) - 1 if ((L // 2) - 1) % 2 == 0 else L // 2
    b = a + 1
    out = dict(eA=t[a, a].real, eB=t[b, b].real,
               t_AB0=t[a, a + 1], t_BA1=t[b, b + 1], t_AA=t[a, a + 2], t_BB=t[b, b + 2],
               t_A3=t[a, a + 3], D_AB0=D[a, a + 1], D_BA1=D[b, b + 1], D_AA=D[a, a + 2], D_BB=D[b, b + 2], D_A3=D[a, a + 3])
    return out


def bdg_bands(co, mu, Ks):
    """Bloch BdG of the period-2 quadratic model. cell m: A=2m, B=2m+1.  basis (cA_K, cB_K, cA_-K^+, cB_-K^+)."""
    out = []
    for K in Ks:
        e = np.exp(1j * K)
        h = np.zeros((2, 2), complex)
        h[0, 0] = co["eA"] - mu + co["t_AA"] * e + np.conj(co["t_AA"]) / e
        h[1, 1] = co["eB"] - mu + co["t_BB"] * e + np.conj(co["t_BB"]) / e
        # t_ij c+_i c_j with i=A(m), j=B(m): sum_m t c+_{A m} c_{B m};  i=B(m), j=A(m+1)
        h[0, 1] = co["t_AB0"] + np.conj(co["t_BA1"]) / e
        h[1, 0] = np.conj(h[0, 1])
        # pairing: D_ij c+_i c+_j: pair amplitude matrix Dk with H = 1/2 sum (c+_K Dk c+_-K^T) + h.c.
        Dk = np.zeros((2, 2), complex)
        Dk[0, 1] += co["D_AB0"]; Dk[1, 0] -= co["D_AB0"]
        Dk[1, 0] += co["D_BA1"] / e; Dk[0, 1] -= co["D_BA1"] * e     # c+_{B m} c+_{A m+1}
        Dk[0, 0] += co["D_AA"] / e - co["D_AA"] * e
        Dk[1, 1] += co["D_BB"] / e - co["D_BB"] * e
        H = np.block([[h, Dk], [Dk.conj().T, -np.conj(hm(co, mu, -K))]])
        out.append(np.linalg.eigvalsh(H))
    return np.array(out)


def hm(co, mu, K):
    e = np.exp(1j * K)
    h = np.zeros((2, 2), complex)
    h[0, 0] = co["eA"] - mu + co["t_AA"] * e + np.conj(co["t_AA"]) / e
    h[1, 1] = co["eB"] - mu + co["t_BB"] * e + np.conj(co["t_BB"]) / e
    h[0, 1] = co["t_AB0"] + np.conj(co["t_BA1"]) / e
    h[1, 0] = np.conj(h[0, 1])
    return h


if __name__ == "__main__":
    import sys
    dl = 3 / 16
    par = dict(d=(dl, dl), p=(1.0, -1.0), J=(1.0, 1.0))
    co = bulk(10, par)
    for k, v in co.items():
        print(k, np.round(v, 6))
