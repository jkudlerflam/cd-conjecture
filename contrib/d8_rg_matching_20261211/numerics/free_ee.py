"""[numerical] Free-fermion (t=0) entanglement on rings via correlation matrices: reference for
the c-fit at the ED sizes and convergence at large L. Fit S(l)=(c/3)ln[(L/pi)sin(pi l/L)]+b."""
import json
import numpy as np
import model as M


def corr(L, N, phi):
    ks = (2 * np.pi * np.arange(L) + phi) / L
    e, v = np.linalg.eigh(M.h_free(ks))
    lev = sorted([(e[k, b], k, b) for k in range(L) for b in range(2)])[:N]
    C = np.zeros((2 * L, 2 * L), complex)
    xs = np.arange(L)
    for _, k, b in lev:
        phi_x = np.exp(1j * ks[k] * xs)[:, None] * v[k][:, b][None, :] / np.sqrt(L)  # (x, orb)
        w = phi_x.reshape(-1)
        C += np.outer(w.conj(), w)  # <c^dag_i c_j>
    return C


def ee(C, l):
    nu = np.linalg.eigvalsh(C[:2 * l, :2 * l]).real
    nu = nu[(nu > 1e-13) & (nu < 1 - 1e-13)]
    return float(-(nu * np.log(nu) + (1 - nu) * np.log(1 - nu)).sum())


def fit_c(L, S, lmin=1):
    ls = np.arange(1, L)
    x = np.log(L / np.pi * np.sin(np.pi * ls / L))
    m = ls >= lmin
    m &= ls <= L - lmin
    A = np.vstack([x[m], np.ones(m.sum())]).T
    (a, b), *_ = np.linalg.lstsq(A, np.array(S)[m], rcond=None)
    return 3 * a


if __name__ == "__main__":
    out = []
    for L in [4, 5, 6, 7, 8, 9, 10, 11, 12, 16, 24, 32, 48, 64, 96, 128, 256]:
        N = int(round(0.9965 * L))
        best = None
        for NN in range(max(0, N - 2), N + 3):
            phi = 0.0 if NN % 2 else np.pi
            ks = (2 * np.pi * np.arange(L) + phi) / L
            e = np.sort(np.linalg.eigvalsh(M.h_free(ks)).ravel())
            E = e[:NN].sum()
            gap = e[NN] - e[NN - 1]
            if best is None or E < best[0]:
                best = (E, NN, phi, gap)
        E, NN, phi, gap = best
        C = corr(L, NN, phi)
        S = [ee(C, l) for l in range(1, L)]
        r = dict(L=L, N=NN, E0=E, single_particle_gap=gap, c_fit_all=fit_c(L, S, 1),
                 c_fit_lmin_L8=fit_c(L, S, max(1, L // 8)))
        if L <= 12:
            r["S_l"] = S
        out.append(r)
        print(L, NN, round(r['c_fit_all'], 3), round(r['c_fit_lmin_L8'], 3), gap)
    json.dump(dict(status="[numerical] free reference, mu=0, BC (-1)^(N-1)", runs=out),
              open(M.HERE / "free_ee.json", "w"), indent=1)
