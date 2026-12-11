"""Period-P (P=2,3,4) bond-dependent jets: order-4 penalties on P2 vs the bond-resolved formula
derived by the reviewer from the frustration-free least-squares argument:
  gap 3 at (x,x+3):  X3(x) = p_{x+1} - a_x a_{x+1} - b_{x+1} b_{x+2} + a_x b_{x+2},  penalty (2/3)|X3|^2
  gap 4 at (x,x+4):  y = (p_{x+1}-a_x a_{x+1})/(a_x-b_{x+1}),  y' = -(p_{x+2}-b_{x+2}b_{x+3})/(a_{x+2}-b_{x+3}),
                     w1 = |a_x-b_{x+1}|^2/2, w2 = |a_{x+2}-b_{x+3}|^2/2, penalty w1 w2/(w1+w2) |y-y'|^2
(p_j, a_j, b_j = order-2 pair / order-1 amplitudes on bond (j,j+1)).
Also checks pair additivity on all of P2 (N up to L/3)."""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from adv_core import pipeline, sites, gaps_of

L = int(sys.argv[1]); Pper = int(sys.argv[2]); seed = int(sys.argv[3]); ntr = int(sys.argv[4])
rng = np.random.default_rng(seed)
cz = lambda s=1.: s*(rng.normal()+1j*rng.normal())


def pred(a, b, p, L):
    out = {}
    for x in range(L):
        j = lambda k: (x+k) % L
        X3 = p[j(1)] - a[x]*a[j(1)] - b[j(1)]*b[j(2)] + a[x]*b[j(2)]
        out[(x, 3)] = 2/3*abs(X3)**2
        y = (p[j(1)] - a[x]*a[j(1)])/(a[x]-b[j(1)])
        yp = -(p[j(2)] - b[j(2)]*b[j(3)])/(a[j(2)]-b[j(3)])
        w1 = abs(a[x]-b[j(1)])**2/2; w2 = abs(a[j(2)]-b[j(3)])**2/2
        out[(x, 4)] = w1*w2/(w1+w2)*abs(y-yp)**2
    return out


def run(a, b, p, extra=True, tag=''):
    J1 = [dict(a=a[j], b=b[j], v=(rng.normal() if extra else 0.)) for j in range(L)]
    J2 = [dict(p=p[j], v=(rng.normal() if extra else 0.), a=(cz(.3) if extra else 0), b=(cz(.3) if extra else 0)) for j in range(L)]
    J3 = [dict(v=rng.normal()*.3, p=cz(.3), a=cz(.3), b=cz(.3), t=cz(.3), f=cz(.3), u=.3*rng.normal()) if extra else {} for j in range(L)]
    # make order-2/3 extras periodic with period Pper
    for JJ in (J1, J2, J3):
        for j in range(Pper, L):
            JJ[j] = dict(JJ[j % Pper])
    info = pipeline(L, [dict(v=1.), J1, J2, J3, {}], P=Pper, upto=4)
    K4 = info['K4']; st = info['P2']
    pr = pred(a, b, p, L)
    d = np.real(np.diag(K4))
    errs = []
    model = np.zeros(len(st))
    for i, x in enumerate(st):
        s = sites(x, L); n = len(s)
        tot = 0.
        for k in range(n):
            g = (s[(k+1) % n] - s[k]) % L if n > 1 else 0
            if g in (3, 4):
                tot += pr[(s[k], g)]
        model[i] = tot
    res = np.abs(K4 - np.diag(model)).max()
    print(f'{tag} dimP2={len(st)} ord1|P={info["order1_on_P"]:.1e} min eig ord2={info["order2_min_eig"]:.1e} '
          f'ord3|P2={info["order3_on_P2"]:.1e} ct4res={info["ct4_res"]:.1e}  |K4 - pair formula| = {res:.2e}  '
          f'max diag {d.max():.3f}')
    return info, pr, res


if __name__ == '__main__':
    print(f'L={L} period={Pper}')
    for tr in range(ntr):
        a = [cz() for _ in range(Pper)]; b = [cz() for _ in range(Pper)]; p = [cz(2) for _ in range(Pper)]
        A = [a[j % Pper] for j in range(L)]; B = [b[j % Pper] for j in range(L)]; Pp = [p[j % Pper] for j in range(L)]
        run(A, B, Pp, tag=f'random trial {tr}:')
