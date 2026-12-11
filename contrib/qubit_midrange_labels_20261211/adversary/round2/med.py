"""Adversary round 2: independent ED of the allmix effective eps^6 word model (does NOT import amodel/model.py).
Model (read from ALLMIX.md/MANYBODY.md text):
  N hard-core particles on a ring of L sites, cyclic gaps g: q=1 (m=4) g>=4; q=3 (m=3) g>=3, g!=4.
  H = -t sum (hop by +-m) + sum_gaps V(g) + 2tN - J XL - Js XS - J2 X02, all moves on consecutive pairs.
  s=1 contacts: q=1 V(4..7)=-2t, else 0 (t=1);  q=3 V(3)=V(5)=V(7)=-2t, V(8)=0 (t=128/3).
  q=1 XL: gap5 (x,y)->(x+1,y+3),(x-3,y-1); X02: gap6 (x,y)->(x-2,y-2)  (+ reverses)
  q=3 XL: gap5 (x,y)->(x+2,y+4),(x-4,y-2); XS: gap5 (x,y)->(x-1,y+1)    (+ reverses)
Sectors: residue composition x T^m momentum. Optional U(1)^m twist phi_r (boundary twist of residue-r density),
implemented as phase exp(i sum_r phi_r * Ddipole_r / L).  Couplings J, Js, J2 in units of t; energies returned in t."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

PAR = {1: dict(m=4, t=1.0, V={4: -2., 5: -2., 6: -2., 7: -2.}, ok=lambda g: g >= 4),
       3: dict(m=3, t=128 / 3, V={3: -2., 5: -2., 7: -2.}, ok=lambda g: (g >= 3) & (g != 4))}
MOVES = {1: {'XL': [(5, 1, 3), (5, -3, -1)], 'X02': [(6, -2, -2)]},
         3: {'XL': [(5, 2, 4), (5, -4, -2)], 'XS': [(5, -1, 1)]}}


def enum(q, L, comp):
    """all configs (sorted positions, smallest first) with residue composition comp."""
    p = PAR[q]; m = p['m']; N = sum(comp); comp = np.array(comp)
    gmin = 3 if q == 3 else 4
    P = np.arange(L)[:, None]
    for k in range(1, N):
        last = P[:, -1]
        rows = []
        for g in range(gmin, L):
            if not p['ok'](g): continue
            nx = last + g
            keep = (nx < L) & (nx + (N - k - 1) * gmin + gmin <= P[:, 0] + L)   # room for the rest + wrap
            if not keep.any(): continue
            rows.append(np.hstack([P[keep], nx[keep, None]]))
        P = np.vstack(rows) if rows else np.zeros((0, k + 1), int)
        # prune residue counts
        cnt = np.stack([(P % m == r).sum(1) for r in range(m)], 1)
        P = P[(cnt <= comp).all(1)]
    wrap = P[:, 0] + L - P[:, -1]
    P = P[p['ok'](wrap) if N > 1 else np.ones(len(P), bool)]
    cnt = np.stack([(P % m == r).sum(1) for r in range(m)], 1)
    return P[(cnt == comp).all(1)]


def keys(P):
    k = np.zeros(len(P), dtype=np.uint64)
    for j in range(P.shape[1]): k |= np.left_shift(np.uint64(1), P[:, j].astype(np.uint64))
    return k


def rot(k, s, L):
    s = np.uint64(s); Lu = np.uint64(L)
    if s == 0: return k
    full = np.uint64((1 << L) - 1) if L < 64 else np.uint64(0xFFFFFFFFFFFFFFFF)
    return ((k << s) | (k >> (Lu - s))) & full


def build(q, L, comp, kidx=0, J=0., Js=None, J2=0., phi=None, dV=None):
    p = PAR[q]; m, t = p['m'], p['t']; N = sum(comp); Pn = L // m
    Js = J if Js is None else Js
    P = enum(q, L, comp); K0 = keys(P)
    # canonical rep under T^m and shift l with T^{m l} rep = config
    R = np.stack([rot(K0, m * j, L) for j in range(Pn)], 1)
    jmin = R.argmin(1); rep = R[np.arange(len(R)), jmin]
    reps, inv = np.unique(rep, return_inverse=True)
    per = np.zeros(len(reps), int)
    np.add.at(per, inv, 1)            # orbit size = number of configs mapping to rep
    Kq = 2 * np.pi * kidx / Pn
    okb = (kidx * per) % Pn == 0
    bidx = -np.ones(len(reps), int); bidx[okb] = np.arange(okb.sum())
    # pick one config per rep (the rep itself)
    isrep = rep == K0
    Pr = P[isrep]; ir = inv[isrep]; order = np.argsort(ir); Pr = Pr[order]; ir = ir[order]
    sel = okb[ir]; Pr = Pr[sel]; ir = ir[sel]
    n = len(Pr); V = dict(p['V']); V.update(dV or {})
    phi = np.zeros(m) if phi is None else np.asarray(phi, float)
    rows, cols, vals = [], [], []
    a_idx = bidx[ir]
    # diagonal
    G = (np.roll(Pr, -1, 1) - Pr) % L; G[:, -1] = (Pr[:, 0] + L - Pr[:, -1]) if N > 1 else L
    E = 2 * t * N + sum(v * t * (G == g).sum(1) for g, v in V.items()) if N > 1 else np.full(n, 2 * t * N)
    rows.append(a_idx); cols.append(a_idx); vals.append(E.astype(complex))

    def add(newP, mask, amp, ddip):
        if not mask.any(): return
        NP = np.sort(newP[mask] % L, 1)
        # validity
        if N > 1:
            g = np.diff(NP, axis=1); w = NP[:, 0] + L - NP[:, -1]
            v = p['ok'](g).all(1) & p['ok'](w)
        else:
            v = np.ones(len(NP), bool)
        if not v.any(): return
        NP = NP[v]; src = a_idx[mask][v]; dd = ddip[mask][v]
        kk = keys(NP)
        RR = np.stack([rot(kk, m * j, L) for j in range(Pn)], 1)
        jm = RR.argmin(1); rr = RR[np.arange(len(RR)), jm]
        pos = np.searchsorted(reps, rr); assert (reps[pos] == rr).all()
        b = bidx[pos]; good = b >= 0
        # config = T^{-m jm} rep_b  ->  momentum phase exp(i K (-jm))  (consistent convention)
        ph = np.exp(-1j * Kq * jm) * np.sqrt(per[ir][mask][v] / per[pos])
        tw = np.exp(1j * (dd @ phi) / L)
        rows.append(b[good]); cols.append(src[good]); vals.append((amp * ph * tw)[good])

    resid = Pr % m
    for i in range(N):
        for d in (m, -m):
            NPm = Pr.copy(); NPm[:, i] += d
            dd = np.zeros((n, m)); dd[np.arange(n), resid[:, i]] = d
            add(NPm, np.ones(n, bool), -t, dd)
    if N > 1:
        coup = dict(XL=J, XS=Js, X02=J2)
        for fam, mv in MOVES[q].items():
            c = coup[fam]
            if c == 0: continue
            allmv = [(g, d1, d2) for g, d1, d2 in mv] + [(g + d2 - d1, -d1, -d2) for g, d1, d2 in mv]
            for i in range(N):
                j = (i + 1) % N
                for g0, d1, d2 in allmv:
                    mask = G[:, i] == g0
                    NPm = Pr.copy(); NPm[:, i] += d1; NPm[:, j] += d2
                    dd = np.zeros((n, m))
                    np.add.at(dd, (np.arange(n), resid[:, i]), d1)
                    np.add.at(dd, (np.arange(n), resid[:, j]), d2)
                    # residues after the move change; dipole of species r: sum of positions of residue-r particles
                    # (exact: new dipole - old dipole, with positions unwrapped by d)
                    old = np.zeros((n, m)); new = np.zeros((n, m))
                    for (ix, dx) in ((i, d1), (j, d2)):
                        np.add.at(old, (np.arange(n), resid[:, ix]), Pr[:, ix])
                        np.add.at(new, (np.arange(n), (Pr[:, ix] + dx) % m), Pr[:, ix] + dx)
                    add(NPm, mask, -c * t, new - old)
    H = sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    if abs(H.imag).max() < 1e-12 if H.nnz else True: H = H.real
    return H


def low(H, k=2):
    n = H.shape[0]
    if n == 0: return np.array([np.inf] * k)
    if n <= 1500: return np.linalg.eigvalsh(H.toarray())[:k]
    return np.sort(eigsh(H, k=k, which='SA', tol=1e-10)[0])


def comps(N, m):
    out = []
    def rec(pre, left):
        if len(pre) == m - 1: out.append(tuple(pre + [left])); return
        for a in range(left + 1): rec(pre + [a], left - a)
    rec([], N); return out


def canon(c):
    """composition up to cyclic shift and reflection of residues (symmetries r->r+1 via translation, r->-r)."""
    m = len(c); cands = []
    for s in range(m):
        cc = c[s:] + c[:s]; cands += [cc, tuple([cc[0]] + list(cc[1:][::-1]))]
    return min(cands)
