"""Literal parent bonds of the chiral families, as d^2 x d^2 Hermitian matrices (index a*d+b, a = left site),
and as parameter-linear OFF-DIAGONAL patterns (for the codeword lower bound).

d=8 chiral wall member (contrib/d8_wall_band_20261204/bond.py + chirality/certify_chiral.py::chiral_bond, which is
the bond of contrib/d8_arbitrary_chirality_20261207):  full_bond(w, D, g, lam, U, field=tau*u, a, termination=V,
wall_mu) + i tau chi (|10><01| - |01><10|), tau = (lam g)^2.
d=7 chiral trimer (contrib/d7_wall_compression_20261207/trimer.py + d7_fixed_coupling_20261207/CHIRAL.md,
wall_moves.py): transitions() with weights w, 1, h, g, lambda; diagonal(); + i eps chi (|10><01| - |01><10|),
eps = tau g^2.
Both are imported from the original files (not re-typed) where possible.
"""
import os, sys
from itertools import product
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CONTRIB = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(CONTRIB, 'd8_wall_band_20261204'))
sys.path.insert(0, os.path.join(CONTRIB, 'd7_wall_compression_20261207'))
import bond as B8          # noqa: E402
import trimer as T7        # noqa: E402

L8 = list(B8.LETTERS)      # 0 1 A B XA XB P Q
L7 = list(T7.LETTERS)      # 0 1 A B XA XB W


def d8_chiral(w=0.3, D=2.0, g=0.3, lam=0.05, U=20.0, u=1.0, chi=1.0, a=4.0, V=1.0, wall_mu=0.0, weak=None):
    """Literal d=8 chiral member. weak = absolute scale of field/chi (default tau = (lam g)^2, as in the source)."""
    tau = (lam * g) ** 2 if weak is None else weak
    h = B8.full_bond(w, D, g, lam, U, field=tau * u, a=a, termination=V, wall_mu=wall_mu).astype(complex)
    pairs = list(product(L8, repeat=2))
    i, j = pairs.index(('1', '0')), pairs.index(('0', '1'))
    h[i, j] += 1j * tau * chi
    h[j, i] -= 1j * tau * chi
    return h


def d7_chiral(w=0.3, D=2.0, g=0.3, lam=0.05, U=20.0, hb=3.0, nu=0.0, e=1.0, chi=1.0, a=4.0, tau=None, weak=None):
    """Literal d=7 trimer with the imaginary data exchange. tau defaults to (lam hb/(2U))^2 (TRIMER.md);
    eps = tau g^2 is the weak scale of field (-e eps on letter 1, inside T7.diagonal) and exchange."""
    if tau is None:
        tau = (lam * hb / (2 * U)) ** 2
    eps = tau * g * g if weak is None else weak
    d = 7; pairs = list(product(L7, repeat=2)); idx = {p: k for k, p in enumerate(pairs)}
    h = np.zeros((d * d, d * d), complex)
    for k, (x, y) in enumerate(pairs):
        # T7.diagonal uses -e*tau*g*g on letter 1; pass e scaled so that the field is -e*eps
        h[k, k] = T7.diagonal(x, y, a, D, U, lam, nu, tau, g, e * eps / (tau * g * g))
    wt = {'w': w, 'unit': 1.0, 'h': hb, 'g': g, 'lambda': lam}
    for src, dst, amp, fam in T7.transitions():
        i, j = idx[dst], idx[src]
        h[i, j] += wt[fam] * amp
        h[j, i] += wt[fam] * amp
    i, j = idx[('1', '0')], idx[('0', '1')]
    h[i, j] += 1j * eps * chi
    h[j, i] -= 1j * eps * chi
    return h


# ---------------- parameter-linear off-diagonal patterns ------------------------------------------------
# pattern[param][(a2,b2,a,b)] = coefficient of <a2 b2|h|a b> (letters as indices), h_offdiag = sum_p p * pattern[p]
# 'chi' entries carry an overall factor i (dropped: the 0/1 system is real, so b and i*b are equivalent).

def d8_patterns():
    idx = {x: k for k, x in enumerate(L8)}
    pat = {}
    for src, dst, amp, fam in B8.rules(0.0):
        # base family: amplitude is -speed*parity, speed = w (A,B) or 1 (XA,XB); P s -> P Xs has amp -1 (unit)
        if fam == 'base':
            heads = [x for x in src if x in ('A', 'B', 'XA', 'XB')]
            p = 'w' if (len(heads) == 1 and heads[0] in ('A', 'B') and src[0] != 'P') else '1'
            if p == 'w':
                s, = heads; b = [x for x in src if x in ('0', '1')][0]
                amp = -(-1 if s in ('A', 'XA') and b == '1' else 1)
        else:
            p = {'conversion': 'g', 'wall': 's'}[fam]
        k1 = (idx[dst[0]], idx[dst[1]], idx[src[0]], idx[src[1]])
        k2 = (idx[src[0]], idx[src[1]], idx[dst[0]], idx[dst[1]])
        for k in (k1, k2):
            pat.setdefault(p, {})[k] = pat.get(p, {}).get(k, 0) + amp
    pat['chi'] = {(idx['1'], idx['0'], idx['0'], idx['1']): 1, (idx['0'], idx['1'], idx['1'], idx['0']): -1}
    return pat


def d7_patterns():
    idx = {x: k for k, x in enumerate(L7)}
    pat = {}
    name = {'w': 'w', 'unit': '1', 'h': 'hb', 'g': 'g', 'lambda': 'lam'}
    for src, dst, amp, fam in T7.transitions():
        p = name[fam]
        for k in ((idx[dst[0]], idx[dst[1]], idx[src[0]], idx[src[1]]),
                  (idx[src[0]], idx[src[1]], idx[dst[0]], idx[dst[1]])):
            pat.setdefault(p, {})[k] = pat.get(p, {}).get(k, 0) + amp
    pat['chi'] = {(idx['1'], idx['0'], idx['0'], idx['1']): 1, (idx['0'], idx['1'], idx['1'], idx['0']): -1}
    return pat


def check_patterns():
    """The patterns reproduce the literal off-diagonal bond at random parameters."""
    rng = np.random.default_rng(1)
    for _ in range(3):
        w, D, g, lam, U, u, chi = rng.uniform(0.1, 2, 7)
        h = d8_chiral(w, D, g, lam, U, u, chi)
        vals = {'1': 1.0, 'w': w, 'g': g, 's': np.sqrt(lam * U), 'chi': 1j * (lam * g) ** 2 * chi}
        hp = np.zeros_like(h)
        for p, pt in d8_patterns().items():
            for (a2, b2, a, b), c in pt.items():
                hp[a2 * 8 + b2, a * 8 + b] += vals[p] * c
        off = h - np.diag(np.diag(h))
        assert np.abs(off - hp).max() < 1e-12, np.abs(off - hp).max()
        assert np.abs(h - h.conj().T).max() < 1e-14
        w, D, g, lam, U, hb, nu, e, chi = rng.uniform(0.1, 2, 9)
        h = d7_chiral(w, D, g, lam, U, hb, nu, e, chi)
        eps = (lam * hb / (2 * U)) ** 2 * g * g
        vals = {'1': 1.0, 'w': w, 'g': g, 'hb': hb, 'lam': lam, 'chi': 1j * eps * chi}
        hp = np.zeros_like(h)
        for p, pt in d7_patterns().items():
            for (a2, b2, a, b), c in pt.items():
                hp[a2 * 7 + b2, a * 7 + b] += vals[p] * c
        off = h - np.diag(np.diag(h))
        assert np.abs(off - hp).max() < 1e-12, np.abs(off - hp).max()
        assert np.abs(h - h.conj().T).max() < 1e-14
        # field on letter 1 present on the diagonal
    return True


if __name__ == '__main__':
    print('patterns reproduce literal bonds:', check_patterns())
    for nm, pt in (('d8', d8_patterns()), ('d7', d7_patterns())):
        print(nm, {p: len(v) for p, v in pt.items()})
