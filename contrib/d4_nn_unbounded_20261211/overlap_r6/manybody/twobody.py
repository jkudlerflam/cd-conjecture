"""Two rods, relative coordinate r (K = 0, bottom of band, E = -4t): zero-energy scattering lengths in the even
(label singlet / antisymmetric-label for fermions) and odd channel.  delta = a_odd - a_even measures label exchange:
for s = 1 (Hubbard) delta = 4t/U, i.e. J = t*delta = 4t^2/U, the t-J exchange.  In the squeezed (strong-coupling)
picture the label exchange on contact is J_eff = t*delta x (same density factor as the t-J chain) [heuristic].
Also: WKB-type rate kappa, cosh(kappa) = 1 + U/(4t), so delta ~ exp(-kappa (2s-1)) for a flat step.
usage: python twobody.py"""
import numpy as np, json, sys
from mpmath import mp, mpf
mp.dps = 60

def scatlen(V, parity, t=1.0, E=-4.0):
    s = len(V)  # V[r], r = 0..s-1 ; V = 0 for r >= s
    Vf = lambda r: mpf(V[r]) if r < s else mpf(0)
    if parity == 'odd': psi = [mpf(0), mpf(1)]
    else: psi = [mpf(1), (Vf(0) - E) / (2 * t) / 2]   # -2t*2psi(1) + V0 psi0 = E psi0
    for r in range(1, s + 3):
        psi.append((Vf(r) - E) / (2 * t) * psi[r] - psi[r - 1])
    r = s + 1
    slope = psi[r + 1] - psi[r]
    return r - psi[r] / slope

def delta(V):
    return float(scatlen(V, 'odd') - scatlen(V, 'even'))

if __name__ == '__main__':
    out = []
    print('flat step V(r) = U for |r| < s')
    for U in [0.25, 0.5, 1, 2, 4, 8, 16]:
        kap = np.arccosh(1 + U / 4)
        row = []
        for s in range(1, 13):
            d = delta([U] * s); row.append(d)
            out.append(dict(profile='flat', U=U, s=s, a_odd=float(scatlen([U]*s,'odd')), a_even=float(scatlen([U]*s,'even')), delta=d))
        ds = np.array(row)
        rate = -np.diff(np.log(ds))[-4:].mean()
        print(f'U={U:5}: delta(s=1..6)=' + ' '.join(f'{x:.3g}' for x in ds[:6]) +
              f'  ... s=12 {ds[-1]:.3g};  -dln(delta)/ds = {rate:.4f}  vs 2 kappa = {2*kap:.4f}')
    print('linear overlap cost U_j = U j/s (V(r) = U (s-r)/s)')
    for U in [1, 2, 4]:
        ds = np.array([delta([U * (s - r) / s for r in range(s)]) for s in range(1, 13)])
        for s in range(1, 13): out.append(dict(profile='linear', U=U, s=s, delta=ds[s-1]))
        print(f'U={U}: ' + ' '.join(f'{x:.3g}' for x in ds) + f'  rate {-np.diff(np.log(ds))[-4:].mean():.4f}')
    json.dump(out, open('data/twobody.json', 'w'), indent=0)
