"""Two rods of different labels, total momentum K, relative coordinate r: hopping 2t cos(K/2) =: tr, flat barrier
V(r) = U for |r| < s (2s-1 sites, r = 0 = full overlap).  Labels pass  <=>  transmission.  |T(k)|^2 at relative
momentum k (E = -2 tr cos k).  Classically allowed ('over the barrier') when U < 2 tr (1 - cos k).
usage: python transmit.py   -> data/transmit.json"""
import numpy as np, json
from mpmath import mp, mpf, mpc, exp, cos
mp.dps = 50

def T2(U, s, k, tr=2.0):
    E = -2 * tr * cos(k)
    w = 2 * s - 1                       # barrier sites r = -(s-1)..(s-1) -> 0..w-1 ; free for r < 0 and r >= w
    # outgoing wave on the right: psi(r) = e^{ikr} for r >= w; iterate leftwards:
    # -tr(psi(r+1)+psi(r-1)) + V psi(r) = E psi(r)  ->  psi(r-1) = ((V - E)/tr) psi(r) - psi(r+1)
    psi = {w + 1: exp(1j * k * (w + 1)), w: exp(1j * k * w)}
    for r in range(w, -2, -1):
        V = U if 0 <= r < w else 0
        psi[r - 1] = ((V - E) / tr) * psi[r] - psi[r + 1]
    # left region r = -1, -2: psi = A e^{ikr} + B e^{-ikr}
    a, b = psi[-1], psi[-2]
    # A e^{-ik} + B e^{ik} = a ; A e^{-2ik} + B e^{2ik} = b
    M = mp.matrix([[exp(-1j * k), exp(1j * k)], [exp(-2j * k), exp(2j * k)]])
    A, B = mp.lu_solve(M, mp.matrix([a, b]))
    return float(abs(1 / A) ** 2)

if __name__ == '__main__':
    out = []
    for U in [0.25, 0.5, 1, 2, 4, 8]:
        for kf in [0.3, 0.6, 0.9]:          # relative momentum ~ k_F(species)  (rho_a = k_F/pi)
            row = [T2(U, s, kf) for s in range(1, 9)]
            out.append(dict(U=U, k=kf, over_barrier=bool(U < 4 * (1 - np.cos(kf))), T2=row))
            print(f'U={U:5} k={kf}: over={U < 4*(1-np.cos(kf))!s:5} |T|^2 s=1..8: ' + ' '.join(f'{x:.2e}' for x in row))
    json.dump(out, open('data/transmit.json', 'w'), indent=0)
