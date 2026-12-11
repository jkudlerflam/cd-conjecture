"""Copy of ../gapper/literal.py (Theorem G literal check) with the random bond replaced by the literal chiral family
bonds of bonds.py.  Usage: python3 literal_family.py d8|d7 rp L couplingset scale kappas.
Coupling sets (relaxed, so that every coupling is visible in double precision):
  d8 0: w=0.3 D=2 g=0.3 lam=0.05 U=20 a=4 V=1, field = tau u, exchange i tau chi, tau=(lam g)^2, u=chi=1
  d8 1: same but weak scale tau -> 0.2 (field and imaginary exchange O(1)-visible)
  d7 0: w=0.3 D=2 g=0.3 lam=0.05 U=20 hb=3 nu=0, eps = tau g^2, e=chi=1
  d7 1: same, weak scale eps -> 0.2
"""

import itertools, sys, json, time, os
import numpy as np
import scipy.sparse as sp
import scipy.linalg
import scipy.sparse.linalg as sla
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "gapper"))
from designs import DESIGNS
import bonds
NOPRUNE = bool(os.environ.get("NOPRUNE"))


def s2i(s):
    return sum(1 << t for t, c in enumerate(s) if c == '1')


def factors(W, r):
    l = len(W[0]); nw = (r + l - 1) // l + 1
    F = set()
    for seq in itertools.product(range(len(W)), repeat=nw):
        s = ''.join(W[a] for a in seq)
        for p in range(l):
            F.add(s[p:p + r])
    return F


def chain(h, d, N, ring):
    I = np.eye(d); H = np.zeros((d ** N, d ** N), complex)
    for k in range(N - 1):
        H += np.kron(np.kron(np.eye(d ** k), h), np.eye(d ** (N - k - 2)))
    if ring and N >= 2:
        hh = h.reshape(d, d, d, d)  # [a',b',a,b] acting on sites (N-1, 0)
        T = np.einsum('xyab->yxba', hh).reshape(d * d, d * d)  # on (0, N-1) ordering
        # bond between last and first: permute so that it acts on sites 0 and N-1
        M = np.zeros((d ** N, d ** N), complex)
        idx = np.array(list(itertools.product(range(d), repeat=N)))
        for b2 in range(d):
            for a2 in range(d):
                c = hh[a2, b2, idx[:, N - 1], idx[:, 0]]
                j = idx.copy(); j[:, N - 1] = a2; j[:, 0] = b2
                jr = np.ravel_multi_index(j.T, (d,) * N)
                ir = np.arange(d ** N)
                np.add.at(M, (jr, ir), c)
        H += M
    return H


BONDS = {('d8', 0): lambda: bonds.d8_chiral(), ('d8', 1): lambda: bonds.d8_chiral(weak=0.2),
         ('d7', 0): lambda: bonds.d7_chiral(), ('d7', 1): lambda: bonds.d7_chiral(weak=0.2)}
BOND_DESC = {('d8', 0): 'd8 chiral relaxed', ('d8', 1): 'd8 chiral relaxed, weak=0.2',
             ('d7', 0): 'd7 chiral trimer relaxed', ('d7', 1): 'd7 chiral trimer relaxed, weak=0.2'}


def main(name, rp, L, seed, scale, kappas, verbose=True):
    t0 = time.time()
    Dz = DESIGNS[name]; W, l, nd, rd, d = Dz['W'], Dz['l'], Dz['nd'], Dz['rd'], Dz['d']
    rng = np.random.default_rng(seed)
    # literal family bond (bonds.py) instead of a random one; 'seed' selects the coupling set
    h = scale * BONDS[(name, seed)]()
    ev = np.linalg.eigvalsh(h); Delta = ev[-1] - ev[0]
    hp = h - ev[-1] * np.eye(d * d)
    n = 1 << L; full = n - 1
    x = np.arange(n, dtype=np.int64)
    # lookup tables
    glut = -np.ones(1 << rd, dtype=np.int64)
    gval = np.zeros((d, d), dtype=np.int64)
    for a in range(d):
        for b in range(d):
            y = s2i(W[a] + W[b][:nd]); glut[y] = a * d + b; gval[a, b] = y
    F = factors(W, rp)
    flut = np.zeros(1 << rp, dtype=bool)
    for f in F:
        flut[s2i(f)] = True

    def rot(v, i):  # bring position i to bit 0
        return ((v >> i) | (v << (L - i))) & full if i else v

    P = np.zeros(n, dtype=np.int16)
    gates = []  # per position: gate index array (or -1), int8 to save memory
    badw = []
    for i in range(L):
        ri = rot(x, i)
        bw = ~flut[ri & ((1 << rp) - 1)]
        badw.append(bw)
        P += bw
        gates.append(glut[ri & ((1 << rd) - 1)].astype(np.int8))
        del ri
    # nnear = number of firing gates whose window meets a bad penalty window (the proof's 'near' gates)
    nnear = np.zeros(n, dtype=np.int16)
    for i in range(L):
        nb_ = np.zeros(n, dtype=bool)
        for j in range(i - rp + 1, i + rd):
            nb_ |= badw[j % L]
        nnear += nb_ & (gates[i] >= 0)
    del badw, nb_
    # legal set built directly from the code
    legal = np.zeros(n, dtype=bool)
    if L % l == 0:
        N = L // l
        for seq in itertools.product(range(d), repeat=N):
            s = ''.join(W[a] for a in seq)
            for j in range(l):
                legal[s2i(s[j:] + s[:j])] = True
    out = dict(bond=BOND_DESC[(name, seed)], design=name, rp=rp, L=L, seed=seed, scale=scale, Delta=float(Delta), n_legal=int(legal.sum()))
    out['zeroP_iff_legal'] = bool(np.array_equal(P == 0, legal))

    def move(xs, i, gidx, newg):
        a, b = gidx // d, gidx % d
        a2, b2 = newg // d, newg % d
        dy = gval[a, b] ^ gval[a2, b2]
        dyr = ((dy << i) | (dy >> (L - i))) & full if i else dy
        return xs ^ dyr

    # diag part of data term and Gershgorin radius
    diagD = np.zeros(n); rad = np.zeros(n)
    absoff = np.abs(hp) - np.diag(np.abs(np.diag(hp)))
    colsum = absoff.sum(axis=0)
    nfire = np.zeros(n, dtype=np.int64)
    for i in range(L):
        g = gates[i].astype(np.int64); m = g >= 0
        diagD[m] += np.real(np.diag(hp))[g[m]]
        rad[m] += colsum[g[m]]
        nfire += m
    # leakage: legal -> must map to legal
    leak = 0
    for i in range(L):
        g = gates[i].astype(np.int64); m = (g >= 0) & legal
        xs = x[m]; gs = g[m]
        for ng in range(d * d):
            leak += int((~legal[move(xs, i, gs, ng)]).sum())
    out['leakage_moves'] = leak
    # components by label propagation (generators a->a+-1, b->b+-1)
    lab = x.copy()
    it = 0
    while True:
        it += 1
        old = lab.copy()
        for i in range(L):
            g = gates[i]; m = np.nonzero(g >= 0)[0]
            g = g.astype(np.int64)
            gs = g[m]; a, b = gs // d, gs % d
            for (da, db) in ((1, 0), (0, 1)):
                ng = ((a + da) % d) * d + (b + db) % d
                nb = move(m, i, gs, ng)
                lm = np.minimum(lab[m], lab[nb])
                np.minimum.at(lab, nb, lm)
                lab[m] = np.minimum(lab[m], lm)
        for _ in range(5):
            lab = lab[lab]
        if np.array_equal(lab, old):
            break
    out['label_iters'] = it
    # sanity: legal components purely legal
    leg_labels = np.unique(lab[legal])
    mixed = int(np.isin(lab[~legal], leg_labels).sum())
    out['mixed_components'] = mixed

    def comp_matrix(mem, Lam):
        mem = np.sort(mem); k = len(mem)
        R = [np.arange(k)]; C = [np.arange(k)]; V = [(Lam * P[mem] + diagD[mem]).astype(complex)]
        for i in range(L):
            g = gates[i][mem].astype(np.int64); mm = np.nonzero(g >= 0)[0]
            if len(mm) == 0:
                continue
            gs = g[mm]
            for ng in range(d * d):
                sel = gs != ng
                if not sel.any():
                    continue
                xs2 = move(mem[mm[sel]], i, gs[sel], ng)
                j = np.searchsorted(mem, xs2)
                assert np.all(mem[j] == xs2)
                R.append(j); C.append(mm[sel]); V.append(hp[ng, gs[sel]])
        H = sp.csr_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(k, k))
        return H, mem

    def lowest(H, lb):
        if H.shape[0] <= 1500:
            return np.linalg.eigvalsh(H.toarray())[0]
        # shift-invert Lanczos at sigma below a rigorous lower bound lb: the eigenvalue nearest sigma is the lowest.
        # Two shifts must agree, else dense fallback.
        Hc = H.tocsc()
        es = []
        for sig in (lb - 1.0, lb - 0.1 * (abs(lb) + 1.0) - 2.0):
            es.append(float(sla.eigsh(Hc, k=1, sigma=sig, which='LM', tol=1e-12)[0][0].real))
        if abs(es[0] - es[1]) > 1e-7 * max(1.0, abs(es[0])):
            print('  shift-invert disagreement, dense fallback', es, file=sys.stderr)
            return np.linalg.eigvalsh(Hc.toarray())[0]
        return min(es)

    # legal spectrum
    res = []
    if legal.any():
        N = L // l
        Hl, mem = comp_matrix(np.nonzero(legal)[0], 0.0)
        out['herm_err_legal'] = float(abs(Hl - Hl.getH()).max())
        el = np.sort(np.linalg.eigvalsh(Hl.toarray()))
        ep = np.sort(np.linalg.eigvalsh(chain(hp, d, N, ring=True)))
        out['legal_spec_err'] = float(np.abs(el - np.sort(np.repeat(ep, l))).max())
        E0 = ep[0]; refname = 'E0_par(N)'
    else:
        N = L // l
        E0 = np.linalg.eigvalsh(chain(hp, d, N, ring=False))[0] if N >= 2 else 0.0
        refname = 'E_open(floor(L/l))'
    out['ref'] = float(E0); out['refname'] = refname
    ill = ~legal
    labs_ill = lab[ill]; xs_ill = x[ill]
    order = np.argsort(labs_ill, kind='stable')
    labs_s = labs_ill[order]; xs_s = xs_ill[order]
    starts = np.r_[0, np.nonzero(np.diff(labs_s))[0] + 1]
    ends = np.r_[starts[1:], len(labs_s)]
    out['n_ill_components'] = int(len(starts)); out['max_comp'] = int((ends - starts).max())
    minP = np.minimum.reduceat(P[xs_s].astype(float), starts)
    known = {}  # component -> (Lam, exact lowest eigenvalue): H(Lam2) >= H(Lam) + (Lam2-Lam) minP for Lam2 >= Lam
    for kappa in sorted(kappas):
        Lam = kappa * Delta
        gl = Lam * P[xs_s] + diagD[xs_s] - rad[xs_s]
        # second valid lower bound: H >= diag(Lam P - Delta n_fire) since every gated term is >= -Delta Gamma_i
        gl2 = Lam * P[xs_s] - Delta * nfire[xs_s]
        cmin = np.maximum(np.minimum.reduceat(gl, starts), np.minimum.reduceat(gl2, starts))
        for c, (L0_, e0_) in known.items():
            cmin[c] = max(cmin[c], e0_ + (Lam - L0_) * minP[c])
        if NOPRUNE:
            cmin = -np.inf * np.ones(len(starts))
        oc = np.argsort(cmin)
        best = np.inf; ndiag = 0; herr = 0.0
        for c in oc:
            if cmin[c] >= best:
                break
            H, _ = comp_matrix(xs_s[starts[c]:ends[c]], Lam)
            herr = max(herr, float(abs(H - H.getH()).max()))
            t1 = time.time(); e = lowest(H, cmin[c])
            if verbose and time.time() - t1 > 2:
                print('  comp size %d  %.1fs' % (H.shape[0], time.time() - t1), file=sys.stderr, flush=True)
            ndiag += 1
            known[c] = (Lam, e)
            best = min(best, e)
        # diagnostic: the minimum of Lam*P - Delta*#near firing over illegal strings is >= (Lam - C Delta)
        pb = float((Lam * P[xs_s] - Delta * nnear[xs_s]).min()) if len(xs_s) else np.inf
        res.append(dict(proof_lower_bound_margin=pb, proof_ok=bool(best - E0 >= pb - 1e-9), kappa=kappa, Lam=float(Lam), min_illegal=float(best), margin=float(best - E0),
                        margin_over_Delta=float((best - E0) / Delta), proof_bound_over_Delta=kappa - 4,
                        n_exact=ndiag, herm_err=herr))
    out['runs'] = res
    out['time_s'] = round(time.time() - t0, 1)
    print(json.dumps(out), flush=True)
    return out


if __name__ == '__main__':
    a = sys.argv
    main(a[1], int(a[2]), int(a[3]), int(a[4]), float(a[5]), [float(t) for t in a[6].split(',')])
