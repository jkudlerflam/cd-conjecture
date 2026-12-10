"""Half-ring entanglement of sector ground states and a Calabrese-Cardy c fit.
S(l) = (c/3) ln[(L/pi) sin(pi l/L)] + b, fitted on l in [L/8, L/2] (all l, oscillations included).
usage: python ent.py m L N J lam kap comp(e.g. 1,1,2,2 or all) kidx tag"""
import sys, json, numpy as np
import fastmodel as fm

def state_vector(M, kidx, compo, J, lam, kap, tau=0.0):
    H, reps, per = M.H(kidx, compo, J=J, lam=lam, kap=kap, tau=tau)
    e, v = fm.lowest(H, 3, vecs=True)
    v0 = v[:, 0]
    k = 2 * np.pi * kidx / (M.L // M.step)
    amps = {}
    for a, s in enumerate(reps):
        R = per[a]; c = int(s)
        for r in range(R):
            amps[c] = amps.get(c, 0) + v0[a] * np.exp(1j * k * r) / np.sqrt(R)
            c = int(fm.rot(np.int64(c), M.step, M.L))
    return e, amps

def entropies(amps, L):
    S = []
    for l in range(1, L // 2 + 1):
        mask = (1 << l) - 1
        blocks = {}
        for s, a in amps.items():
            left, right = s & mask, s >> l
            n = bin(left).count('1')
            blocks.setdefault(n, {}).setdefault(left, {})[right] = a
        p = []
        for n, B in blocks.items():
            ls = list(B); rs = sorted({r for x in B.values() for r in x})
            ri = {r: i for i, r in enumerate(rs)}
            Mx = np.zeros((len(ls), len(rs)), complex)
            for i, lft in enumerate(ls):
                for r, a in B[lft].items():
                    Mx[i, ri[r]] = a
            sv = np.linalg.svd(Mx, compute_uv=False)
            p += list(sv ** 2)
        p = np.array(p); p = p[p > 1e-14]; p /= p.sum()
        S.append(float(-(p * np.log(p)).sum()))
    return np.array(S)

def cfit(S, L):
    ls = np.arange(1, L // 2 + 1)
    sel = ls >= max(2, L // 8)
    x = np.log(L / np.pi * np.sin(np.pi * ls[sel] / L))
    A = np.vstack([x, np.ones_like(x)]).T
    (a, b), *_ = np.linalg.lstsq(A, S[sel], rcond=None)
    return 3 * a

if __name__ == '__main__':
    m, L, N = map(int, sys.argv[1:4]); J, lam, kap = map(float, sys.argv[4:7])
    compo = None if sys.argv[7] == 'all' else tuple(int(x) for x in sys.argv[7].split(','))
    kidx = int(sys.argv[8]); tag = sys.argv[9]
    M = fm.Model(L, m, N, m)
    e, amps = state_vector(M, kidx, compo, J, lam, kap)
    S = entropies(amps, L)
    c = cfit(S, L)
    print(tag, 'm', m, 'L', L, 'N', N, 'J', J, 'lam', lam, 'kap', kap, 'comp', compo, 'k', kidx, 'E', e[:3].round(5), 'c_fit', round(c, 3))
    print('S(l)=', np.round(S, 3).tolist())
    json.dump(dict(m=m, L=L, N=N, J=J, lam=lam, kap=kap, comp=compo, k=kidx, E=e.tolist(), S=S.tolist(), c_fit=c),
              open(f'data/ent_{tag}.json', 'w'))
