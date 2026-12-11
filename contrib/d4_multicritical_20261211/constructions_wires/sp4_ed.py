"""Sp(4) spin-3/2 line h(phi) = -(cos phi P_0 + sin phi P_2), ring ED (Sp(4) Cartan charges, Q=(0,0)).
python sp4_ed.py PHI_OVER_PI L1 L2 ...   -> json line: per L ground energy, ground momentum, lowest levels per k,
velocity from the k0 +- 2pi/L level, and Casimir c for consecutive pairs with the same L mod 4."""
import sys, json, time
from common import *
# local basis m = 3/2, 1/2, -1/2, -3/2.  Sp(4) Cartan: weights e1, e2, -e2, -e1
Q2 = np.array([[1, 0], [0, 1], [0, -1], [-1, 0]])

def bond(phi):
    return -(np.cos(phi) * PJ[0] + np.sin(phi) * PJ[2]).astype(complex)

if __name__ == '__main__':
    phi = float(sys.argv[1]) * np.pi
    Ls = [int(x) for x in sys.argv[2:]]
    h = bond(phi)
    assert check_charges(h, Q2)
    res = dict(phi_over_pi=float(sys.argv[1]), L={})
    for L in Ls:
        t = time.time()
        ks = None if L <= 8 else [0, 1, 2, 3, L // 2 - 1, L // 2]
        lv = low_levels(h, L, Q2, [0, 0], nev=3, ks=ks)
        lv.sort()
        E0, k0 = lv[0]
        dk = [min(e for e, n in lv if n == (k0 + s) % L) - E0 for s in (1, -1) if any(n == (k0 + s) % L for e, n in lv)]
        v = L * min(dk) / (2 * np.pi)
        perk = {n: sorted(e for e, m in lv if m == n) for n in sorted(set(m for e, m in lv))}
        res['L'][L] = dict(E0=E0, k0=k0, v=v, levels={n: [round(x - E0, 6) for x in perk[n]] for n in perk}, t=time.time() - t)
        print(L, E0, k0, v, f'{time.time()-t:.1f}s', file=sys.stderr, flush=True)
    for a in Ls:
        for b in Ls:
            if b > a and (b - a) % 4 == 0:
                res[f'c_{a}_{b}'] = casimir(res['L'][a]['E0'], a, res['L'][b]['E0'], b, res['L'][b]['v'])
    print(json.dumps(res))
