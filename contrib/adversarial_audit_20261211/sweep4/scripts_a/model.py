"""Shared n=2 logical model (band units: energies in t^12 |T00|, lengths in cells).

H/(t^12|T00|) = sum_x [c_x^dag T c_{x+1} + h.c.] + u N + i chi sum_x (c_{x0}^dag c_{x1} - h.c.)
              + t^2 * sum_x H4(x, x+1)      (H4 normal-ordered, scalar dropped)
All coefficients from model_n2.json (extract_model.py); nothing invented.
"""
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
D = json.loads((HERE / "model_n2.json").read_text())
T = np.array(D["T_over_absT00"])
U = D["u_over_absT00"]
CHI = D["chi_over_u"] * U
NORB = 2
# H4 terms: list of (coef, creators[(cellshift, orb)], annihilators in operator order)
# key (S,Sp) means c^dag_{S0} c^dag_{S1} c_{Sp1} c_{Sp0}; modes 0,1 = cell x orb 0,1; 2,3 = cell x+1.
MODE = {0: (0, 0), 1: (0, 1), 2: (1, 0), 3: (1, 1)}
ONEBODY, TWOBODY = [], []
for S, Sp, c in D["H4_normal_ordered_over_absT00"]:
    if len(S) == 1:
        ONEBODY.append((c, MODE[S[0]], MODE[Sp[0]]))
    elif len(S) == 2:
        # c^dag_p c^dag_q c_r c_s
        TWOBODY.append((c, MODE[S[0]], MODE[S[1]], MODE[Sp[1]], MODE[Sp[0]]))
    else:
        assert len(S) == 0  # scalar, dropped


def h_free(k, u=U, chi=CHI):
    k = np.asarray(k)[..., None, None]
    J = np.array([[0, 1], [-1, 0]])
    return np.exp(1j * k) * T + np.exp(-1j * k) * T.T + u * np.eye(2) + 1j * chi * J


def h4_onebody_symbol(k):
    """Bloch symbol of the one-body part of sum_x H4(x,x+1)."""
    k = np.asarray(k)
    out = np.zeros(k.shape + (2, 2), complex)
    for c, (dp, i), (dq, j) in ONEBODY:
        out[..., i, j] += c * np.exp(1j * k * (dq - dp))
    return out


def hf_symbol(k, Gfun):
    """First-order HF (Hartree+Fock) symbol of the two-body part, given
    Gfun(d)[i,j] = <c^dag_{x,i} c_{x+d,j}> (translation invariant)."""
    k = np.asarray(k)
    out = np.zeros(k.shape + (2, 2), complex)
    def add(coef, a, b):  # coef * c^dag_a c_b
        (da, i), (db, j) = a, b
        out[..., i, j] += coef * np.exp(1j * k * (db - da))
    def G(a, b):
        (da, i), (db, j) = a, b
        return Gfun(db - da)[i, j]
    for W, p, q, r, s in TWOBODY:
        # c^dag_p c^dag_q c_r c_s ->  <p s> q r + <q r> p s - <p r> q s - <q s> p r
        add(W * G(p, s), q, r)
        add(W * G(q, r), p, s)
        add(-W * G(p, r), q, s)
        add(-W * G(q, s), p, r)
    return out


def make_G(hsym, mu=0.0, nk=20000):
    """Ground-state correlation of a quadratic Bloch Hamiltonian hsym(k) (k grid)."""
    ks = 2 * np.pi * (np.arange(nk) + 0.5) / nk
    e, v = np.linalg.eigh(hsym(ks))
    occ = (e < mu).astype(float)
    P = np.einsum('kin,kn,kjn->kij', v, occ, v.conj())  # P_ij = sum_occ v_i v_j^*
    # <c^dag_{x,i} c_{x+d,j}> = (1/L) sum_k e^{ikd} <c^dag_{k i} c_{k j}> = mean e^{ikd} P_ji
    cache = {}
    def Gfun(d):
        if d not in cache:
            cache[d] = np.einsum('k,kji->ij', np.exp(1j * ks * d), P) / nk
        return cache[d]
    return Gfun, occ.sum() / nk
