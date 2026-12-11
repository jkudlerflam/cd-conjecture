"""Free-fermion (dilute, second-order SW) check: number of gapless BdG points and the BdG gap of the period-2 family.
usage: python bdg_scan.py   (prints tables used in README)"""
import numpy as np, sw2

Ks = np.linspace(-np.pi, np.pi, 4001)[:-1]


def normal_fermi(co, mu):
    e = np.array([np.linalg.eigvalsh(sw2.hm(co, mu, K)) for K in Ks])
    n = 0
    for b in range(2):
        s = np.sign(e[:, b]); n += int(np.sum(s != np.roll(s, 1)))
    return n


def bdg_gapless(co, mu):
    E = np.abs(sw2.bdg_bands(co, mu, Ks))
    m = E.min(axis=1)
    gap = m.min()
    # local minima of m that are (numerically) zero
    loc = (m < np.roll(m, 1)) & (m <= np.roll(m, -1))
    zeros = []
    for i in np.where(loc)[0]:
        # refine
        a, b = Ks[i] - 2 * np.pi / len(Ks), Ks[i] + 2 * np.pi / len(Ks)
        kk = np.linspace(a, b, 401)
        mm = np.abs(sw2.bdg_bands(co, mu, kk)).min(axis=1)
        if mm.min() < 1e-4:
            j = np.argmin(mm); Ej = np.abs(sw2.bdg_bands(co, mu, [kk[j]])[0])
            zeros.append(int(np.sum(Ej < max(10 * mm.min(), 1e-6))))
    return gap, sum(zeros)


def run(name, par, mus):
    co = sw2.bulk(8, par)
    print("==", name, " eA=%.4f eB=%.4f tAB=%s tBA=%s tAA=%s tBB=%s DAA=%s DBB=%s DAB=%s" % (
        co["eA"], co["eB"], np.round(co["t_AB0"], 4), np.round(co["t_BA1"], 4), np.round(co["t_AA"], 4),
        np.round(co["t_BB"], 4), np.round(co["D_AA"], 4), np.round(co["D_BB"], 4), np.round(co["D_AB0"], 4)))
    for mu in mus:
        nf = normal_fermi(co, mu); g, nz = bdg_gapless(co, mu)
        print("   mu-eA=%+.4f  normal Fermi pts=%d (c_normal=%.1f)  BdG gap=%.2e  BdG zero pts=%d (c_free=%.1f)" %
              (mu - co["eA"], nf, nf / 2, g, nz, nz / 4))
    return co


if __name__ == "__main__":
    dl = 3 / 16
    mus_rel = [-0.30, -0.25, -0.2]
    for name, par in [("uniform candidate", dict(d=(dl, dl), p=(1.0, -1.0), J=(1., 1.))),
                      ("p_e=-0.9", dict(d=(dl, dl), p=(1.0, -0.9), J=(1., 1.))),
                      ("d_e=0.15", dict(d=(dl, 0.15), p=(1.0, -1.0), J=(1., 1.))),
                      ("|p_e/p_o|=|d_e/d_o|=0.8", dict(d=(dl, 0.8 * dl), p=(1.0, -0.8), J=(1., 1.))),
                      ("chiral: d_e=dl*e^{0.6i}, p_e=-0.8", dict(d=(dl, dl * np.exp(0.6j)), p=(1.0, -0.8), J=(1., 1.))),
                      ("chiral: d_e=dl*e^{1.2i}, p_e=-0.8", dict(d=(dl, dl * np.exp(1.2j)), p=(1.0, -0.8), J=(1., 1.))),
                      ]:
        co = sw2.bulk(8, par)
        run(name, par, [co["eA"] + m for m in mus_rel])
