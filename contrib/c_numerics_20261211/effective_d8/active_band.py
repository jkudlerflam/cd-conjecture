"""Active (Fermi-surface) band of each member: eps(k) = eigenvalue of h(k) of smallest modulus,
rescaled to max|eps| = 1, and its Fourier hoppings t_r (eps(k) = sum_r t_r e^{ikr}). Writes data/active_<member>.json."""
import json, sys
import numpy as np
import mpmath as mp
from members import wall, coefficient_n2
from bands import mp_member, h_of_k

def active(m, dps, K):
    mp.mp.dps = dps
    T, M = mp_member(m)
    ks = 2*np.pi*np.arange(K)/K
    eps = []
    for k in ks:
        E, _ = mp.eighe(h_of_k(T, M, k))
        eps.append(min(E, key=abs))
    eps = np.array([float(e) for e in eps])
    scale = np.abs(eps).max()
    e = eps/scale
    t = np.fft.ifft(e)  # e(k) = sum_r t_r e^{ikr}
    return scale, e, t

if __name__ == "__main__":
    K = int(sys.argv[2]) if len(sys.argv) > 2 else 4096
    for name in sys.argv[1].split(","):
        m = coefficient_n2() if name == "coef2" else wall(int(name[4:]))
        scale, e, t = active(m, 30 + 7*m["n"], K)
        tr = np.real_if_close(t)
        absr = [float(np.abs(t[r]) + np.abs(t[-r])) for r in range(K//2)]
        crossings = int(np.sum(np.sign(e) != np.sign(np.roll(e, 1))))
        print(name, "scale", scale, "crossings", crossings,
              "|t_r| r=0..12", ["%.1e" % a for a in absr[:13]], "r=50,100,200,400", ["%.1e" % absr[r] for r in (50, 100, 200, 400)])
        json.dump(dict(member=m["name"], scale_over_absT00=scale, K=K, t_real=np.real(t).tolist(), t_imag=np.imag(t).tolist(),
                       crossings=crossings), open(f"data/active_{m['name']}.json", "w"))
