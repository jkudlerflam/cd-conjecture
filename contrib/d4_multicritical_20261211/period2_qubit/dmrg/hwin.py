"""Free-model (2nd-order SW, adversary r2_sw_period2) c_free vs microscopic h.
One-particle energy = 2*dh + band(K), dh = h - (Jo+Je).  Fermi level mu of the band <-> h = Jo+Je - mu/2.
usage: python hwin.py   (prints c_free=2 h-intervals for the chosen points)"""
import sys, numpy as np
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../adversary"))
from r2_cfree_window import bands
from r2_sw_period2 import coeffs

def nfermi(par, nm=800, nk=3000, frac=1.0):
    c = coeffs(par)
    Ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    E = np.array([bands(c, K) for K in Ks])
    lo, hi = E.min(), E.max()
    mus = np.linspace(lo, lo + frac * (hi - lo), nm)[1:]
    nf = []
    for mu in mus:
        s = np.sign(E - mu)
        nf.append(sum(np.sum(s[:, b] != np.roll(s[:, b], 1)) for b in range(2)))
    return c, lo, hi, mus, np.array(nf)

def intervals(x, m):
    out = []; st = None
    for i in range(len(x)):
        if m[i] and st is None: st = x[i]
        if (not m[i] or i == len(x) - 1) and st is not None:
            out.append((st, x[i - 1] if not m[i] else x[i])); st = None
    return out

if __name__ == "__main__":
    dl = 3 / 16
    pts = {"U": (dl, dl, 1, -1, 1, 1), "U150": (0.15, 0.15, 1, -1, 1, 1), "U125": (0.125, 0.125, 1, -1, 1, 1),
           "U100": (0.10, 0.10, 1, -1, 1, 1),
           "A_Je1.2": (dl, dl / 1.2, 1, -1, 1, 1.2), "B_Je1.5_pe-1.6": (dl, 1.6 * dl / 1.5, 1, -1.6, 1, 1.5),
           "C_Je2_pe-2": (dl, dl, 1, -2, 1, 2.0)}
    for k, p in pts.items():
        c, lo, hi, mus, nf = nfermi(p)
        J = p[4] + p[5]
        hs = J - mus / 2
        iv = intervals(hs[::-1], (nf >= 4)[::-1])
        print("%-16s tAB=%.4f tBA=%.4f tAA=%.4f tBB=%.4f eA=%.4f eB=%.4f D=%.1e |band %.3f..%.3f| h(empty)=%.4f h(full)=%.4f"
              % (k, abs(c['tAB']), abs(c['tBA']), abs(c['tAA']), abs(c['tBB']), c['eA'].real, c['eB'].real, abs(c['D_AA']), lo, hi, J - lo / 2, J - hi / 2))
        print("    c_free=2 h-intervals:", ["%.4f-%.4f (w=%.4f)" % (a, b, b - a) for a, b in iv],
              " frac(lower60%%)=%.2f" % np.mean(nf[mus <= lo + 0.6 * (hi - lo)] >= 4))
