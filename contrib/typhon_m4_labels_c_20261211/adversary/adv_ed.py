"""Adversary ED: ground Z6 sector vs N mod 4, residue means, composition weights, and the exact midpoint
entanglement at L = 48, for the K3 word model (uses ed_k3.build, which is independent of the MPO code).
H(J) = H0(J=0) + J * [H0(J=1) - H0(J=0)] + c3 * J * HK(J=1)   (J2 = J; HK carries -J2 t).
usage: python adv_ed.py --Ls 16,24,32,40,48 --Js 0.25,0.5,1.0 --out ../results/adv_ed.json"""
import argparse, json, os, sys, time, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import ed_k3
ap = argparse.ArgumentParser(); ap.add_argument('--Ls'); ap.add_argument('--Js'); ap.add_argument('--out')
ap.add_argument('--c3s', default='0.6667,0.0'); ap.add_argument('--ent_L', type=int, default=48)
a = ap.parse_args()
Ls = [int(x) for x in a.Ls.split(',')]; Js = [float(x) for x in a.Js.split(',')]; c3s = [float(x) for x in a.c3s.split(',')]
res = []; t0 = time.time()

def midS(cf, vec, L):
    cut = L // 2; M = {}
    for c, amp in zip(cf, vec):
        l = tuple(x for x in c if x < cut); r = tuple(x for x in c if x >= cut)
        M.setdefault(len(l), {}).setdefault(l, {})[r] = amp
    S = 0.0; ptot = 0.0
    for nl, blk in M.items():
        ls = list(blk); rs = sorted({r for l in ls for r in blk[l]}); ri = {r: i for i, r in enumerate(rs)}
        A = np.zeros((len(ls), len(rs)))
        for i, l in enumerate(ls):
            for r, v in blk[l].items(): A[i, ri[r]] = v
        s = np.linalg.svd(A, compute_uv=False); p = s * s; p = p[p > 1e-16]
        S -= float(np.sum(p * np.log(p))); ptot += float(p.sum())
    return S, ptot

for L in Ls:
    N = L // 8
    zs = (0, 2) if N % 2 == 0 else (1, 3)      # Z -> -Z by reflection: 4 ~ 2, 5 ~ 1
    for z in zs:
        tb = time.time()
        A0, K0, cf = ed_k3.build(L, N, 0.0, J2=0.0, z=z)
        A1, K1, cf1 = ed_k3.build(L, N, 1.0, J2=1.0, z=z)
        assert cf == cf1
        tb = time.time() - tb
        comps = [tuple(sum(1 for x in c if x % 4 == r) for r in range(4)) for c in cf]
        for J in Js:
            for c3 in c3s:
                H = A0 + J * (A1 - A0) + c3 * J * K1
                w, v = ed_k3.lowest(H, k=2); g = v[:, 0]; p = g * g
                na = [float(np.dot(p, [cc[r] for cc in comps])) for r in range(4)]
                W = {}
                for pp, cc in zip(p, comps): W[cc] = W.get(cc, 0.0) + pp
                top = sorted(W.items(), key=lambda kv: -kv[1])[:4]
                row = dict(L=L, N=N, z=z, J=J, c3=c3, dim=len(cf), E=[float(x) for x in w], na=na,
                           top=[(''.join(map(str, k)), round(v_, 4)) for k, v_ in top], build_sec=round(tb, 1))
                if L == a.ent_L:
                    S, pt = midS(cf, g, L); row['Smid'] = S; row['norm'] = pt
                res.append(row)
                print(json.dumps(row), f'({time.time()-t0:.0f}s)', flush=True)
                json.dump(res, open(a.out, 'w'), indent=1)
