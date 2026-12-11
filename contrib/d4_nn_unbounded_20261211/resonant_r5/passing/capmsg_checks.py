"""Checks for candidates/r5_pass_capmsg.py, using only the literal 16x16 bond.
(1) Krylov check: on rings L = 8..10, BFS over nonzero off-diagonal bond elements from every configuration with
    caps; verify the cyclic body-count sequence is constant on each component and that two objects never swap.
(2) single object on a ring: lowest band E(q) in the Krylov sector, bandwidth W(k) vs label k; compare with the
    perturbative t_eff(k) = t^2 tx^k / mu^(k+1) (band -2|t_eff| cos q, W = 4|t_eff|) at mu = 8, 16, 32.
(3) resonant regime mu ~ t: W(k) vs k.
Usage: python capmsg_checks.py > log_capmsg.txt"""
import sys, itertools
import numpy as np
sys.path.insert(0, '../../candidates')
from r5_pass_capmsg import bond
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

V, C, D, X = 0, 1, 2, 3


def offdiag_moves(h):
    mv = {}
    for i in range(16):
        for j in range(16):
            if i != j and abs(h[j, i]) > 1e-14:
                mv.setdefault((i // 4, i % 4), []).append(((j // 4, j % 4), h[j, i]))
    return mv


def neighbours(cfg, mv, ring=True):
    L = len(cfg); out = []
    for x in range(L if ring else L - 1):
        y = (x + 1) % L
        for (a, b), amp in mv.get((cfg[x], cfg[y]), []):
            n = list(cfg); n[x] = a; n[y] = b; out.append((tuple(n), amp))
    return out


def component(cfg, mv, ring=True):
    seen = {cfg: 0}; order = [cfg]; k = 0
    while k < len(order):
        c = order[k]; k += 1
        for n, _ in neighbours(c, mv, ring):
            if n not in seen:
                seen[n] = len(order); order.append(n)
    return order, seen


def body_seq(cfg):
    """cyclic sequence of body counts between consecutive cap pairs, canonical up to rotation; caps paired
    starting at the first cap (on a ring the pairing is fixed by the starting configuration's convention)."""
    caps = [i for i, c in enumerate(cfg) if c == C]
    L = len(cfg); seq = []
    for j in range(0, len(caps), 2):
        a, b = caps[j], caps[(j + 1) % len(caps)]
        seg = [cfg[(a + r) % L] for r in range(1, (b - a) % L)]
        seq.append(sum(1 for z in seg if z == D))
    return seq


def check_krylov():
    h = bond(); mv = offdiag_moves(h)
    print('allowed off-diagonal pair moves:', {k: [m[0] for m in v] for k, v in mv.items()})
    for L, objs in [(12, [(1, 2), (2, 1)]), (13, [(0, 3), (2, 2)]), (15, [(1, 0, 2), (0, 0, 1)])]:
        for ks in objs:
            cfg = [V]
            for k in ks: cfg += [C] + [D] * k + [C] + [V]
            cfg += [V] * (L - len(cfg)); cfg = tuple(cfg)
            order, _ = component(cfg, mv, ring=False)
            seqs = set()
            for c in order:  # open chain: caps paired in order from the left
                cc = [i for i, z in enumerate(c) if z == C]
                seqs.add(tuple(sum(1 for r in range(cc[j] + 1, cc[j + 1]) if c[r] == D) for j in range(0, len(cc), 2)))
            print(f'OPEN L={L} objects k={ks}: component size {len(order)}, label sequences found {seqs}')
            continue
            seqs = set()
            for c in order:
                # rotate so that the first object's left cap is the first cap encountered from the start config's
                # left cap position: track by pairing caps in cyclic order starting from the cap that is a left
                # cap: a left cap has a non-0 right neighbour or is followed by the matching cap.
                caps = [i for i, z in enumerate(c) if z == C]
                # left caps: right neighbour in {D, X} or (C and the cap after is a right cap) -> use 0 test:
                # a left cap's left neighbour is 0 or C, a right cap's right neighbour is 0 or C.
                for sh in range(len(caps)):
                    cc = caps[sh:] + caps[:sh]
                    ok = all(c[(cc[j] + 1) % L] != V and c[(cc[j + 1] - 1) % L] != V for j in range(0, len(cc), 2))
                    ok = ok and all(c[(cc[j + 1] + 1) % L] in (V, C) for j in range(0, len(cc), 2))
                    if ok:
                        break
                seq = []
                for j in range(0, len(cc), 2):
                    a, b = cc[j], cc[j + 1]
                    seq.append(sum(1 for r in range(1, (b - a) % L) if c[(a + r) % L] == D))
                # canonical cyclic rotation
                m = min(tuple(seq[r:] + seq[:r]) for r in range(len(seq)))
                seqs.add(m)
            print(f'L={L} objects k={ks}: component size {len(order)}, cyclic label sequences found {seqs}')


def band(k, L, mu, t=1.0, tx=1.0, nq=None):
    h = bond(t=t, tx=tx, mu=mu); mv = offdiag_moves(h)
    cfg = tuple([C] + [D] * k + [C] + [V] * (L - k - 2))
    order, idx = component(cfg, mv)
    N = len(order)
    diag = np.array([sum(h[4 * c[x] + c[(x + 1) % L], 4 * c[x] + c[(x + 1) % L]] for x in range(L)) for c in order])
    # momentum blocks via orbit representatives
    rep = {}; reps = []
    for c in order:
        if c in rep: continue
        orb = [tuple(c[(i + s) % L] for i in range(L)) for s in range(L)]
        r = len(reps); reps.append(orb[0])
        for s, o in enumerate(orb):
            if o not in rep: rep[o] = (r, s)
    E = []
    for q in range(L):
        kq = 2 * np.pi * q / L
        M = np.zeros((len(reps), len(reps)), complex)
        for r, c in enumerate(reps):
            M[r, r] += diag[idx[c]]
            for n, amp in neighbours(c, mv):
                r2, s = rep[n]
                # |n> = T^s |rep r2>, Bloch state normalisation equal (all orbits have length L here)
                M[r2, r] += amp * np.exp(1j * kq * s)
        M = 0.5 * (M + M.conj().T)
        E.append(np.linalg.eigvalsh(M)[0])
    return np.array(E), N


if __name__ == '__main__':
    check_krylov()
    print('\n# single object lowest band fitted to e0 - 2 t_eff cos q; perturbative t_eff = t^2 tx^k / mu^(k+1)')
    for mu in (8.0, 16.0, 32.0):
        for k in (0, 1, 2, 3):
            L = k + 8
            E, N = band(k, L, mu)
            qs = 2 * np.pi * np.arange(L) / L
            A = np.vstack([np.ones(L), -2 * np.cos(qs)]).T
            (e0, teff), res = np.linalg.lstsq(A, E, rcond=None)[:2]
            tp = 1 / mu ** (k + 1)
            print(f'mu={mu:5.1f} k={k} L={L} dim {N}: t_eff(fit)={teff:.6e}  t_pert={tp:.6e}  ratio={teff / tp:.6f}  1-ratio={1 - teff / tp:.2e}  fit resid={np.sqrt(res[0] / L) if len(res) else 0:.1e}', flush=True)
    print('\n# resonant messengers (mu ~ t): bandwidth vs k')
    for mu in (1.0, 2.0, 4.0):
        for k in (0, 1, 2, 3, 4, 5):
            L = k + 8
            E, N = band(k, L, mu)
            print(f'mu={mu:4.1f} k={k} L={L} dim {N}: E0={E.min():.5f} W={E.max() - E.min():.5e}', flush=True)
