"""Referee check of PROOF.md section 10 (free-ring zero-mode offsets).

Independent of check_rings.py. Three parts.

A. Exact diagonalization of spin chains on small rings, compared with
   free fermions in the two Jordan-Wigner parity sectors (even parity:
   antiperiodic mesh, odd parity: periodic mesh). One band, and a
   two-orbital cell to test the joint parity rule.
B. Large-M ground energies of the one-band ring h(k) = mu - 2 cos k,
   normalized as a(M) = M (E_M - M e_f) / (2 pi v), for every residue
   of M mod 6 at mu = 1, and at an irrational mu. Compared with
   formula (18) minimized over the lattice Lambda of (16).
C. The replacement-bound quantity L (E_{2L} - 2 E_L) for the same
   rings, compared with the Casimir value pi v c / 4 and with the
   zero-mode prediction.
D. Two decoupled bands with unequal velocities and irrational Fermi
   points sharing one parity projection, against (18) over Lambda.
E. The free torus heat trace e^{beta M e_f} Z against B(t, M chi) of (17),
   one band, two fillings, three ring sizes, two aspect ratios.

Run: python3 -B referee/free_rings.py   (numpy, scipy)
"""
import itertools
import math

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


# ---------------------------------------------------------------- A: ED
def spin_chain_ground(M, hop_amp, mu, n_orb=1):
    """H = sum_x sum_i [ mu_i n_{x,i} - t_i (s+_{x,i} s-_{x+1,i} + h.c.) ]
    on a ring of M cells with n_orb qubits per cell, ordered cell-major.
    Spin operators, no fermion signs: this is the physical spin chain.
    Returns the ground energy over all magnetization sectors."""
    nq = M * n_orb
    dim = 1 << nq
    states = np.arange(dim)
    diag = np.zeros(dim)
    rows, cols, vals = [], [], []
    for x in range(M):
        for i in range(n_orb):
            q = x * n_orb + i
            diag += mu[i] * ((states >> q) & 1)
            q2 = ((x + 1) % M) * n_orb + i
            # s+_q s-_q2 + h.c. : flip both if they differ
            bq = (states >> q) & 1
            bq2 = (states >> q2) & 1
            mask = bq != bq2
            src = states[mask]
            dst = src ^ ((1 << q) | (1 << q2))
            # Spin image of the local even CAR hopping, using the bond's own
            # left-to-right order (cell x then cell x+1, also across the
            # seam): string over modes (x, j>i) and (x+1, j<i). This is the
            # convention of PROOF.md section 2 and is translation invariant.
            between = [x * n_orb + j for j in range(i + 1, n_orb)] + \
                      [((x + 1) % M) * n_orb + j for j in range(i)]
            sgn = np.ones(len(src))
            for b in between:
                sgn *= 1 - 2 * ((src >> b) & 1)
            rows.append(dst)
            cols.append(src)
            vals.append(-hop_amp[i] * sgn)
    H = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(dim, dim)).tocsr() + sp.diags(diag)
    w = spla.eigsh(H, k=1, which="SA", tol=1e-12)[0]
    return w[0]


def free_sector_ground(M, eps_funcs, parity):
    """Minimum free-fermion energy with total particle parity `parity`
    (0 even, 1 odd), on the mesh k = 2 pi (m + alpha)/M, alpha = 1/2 for
    even, 0 for odd parity. eps_funcs: one dispersion per band."""
    alpha = 0.5 if parity == 0 else 0.0
    ks = 2 * np.pi * (np.arange(M) + alpha) / M
    e = np.sort(np.concatenate([f(ks) for f in eps_funcs]))
    neg = e[e < 0]
    base = neg.sum()
    if len(neg) % 2 == parity:
        return base
    # flip the cheapest level: remove the highest occupied or add lowest empty
    cands = []
    if len(neg) > 0:
        cands.append(base - neg[-1])
    pos = e[e >= 0]
    if len(pos) > 0:
        cands.append(base + pos[0])
    return min(cands)


def free_ground(M, eps_funcs):
    return min(free_sector_ground(M, eps_funcs, p) for p in (0, 1))


def part_A():
    print("A. spin-chain ED vs free fermions in the two JW parity sectors")
    worst = 0.0
    for M in range(3, 15):
        mu = [1.0]
        e_ed = spin_chain_ground(M, [1.0], mu)
        e_ff = free_ground(M, [lambda k: 1.0 - 2 * np.cos(k)])
        worst = max(worst, abs(e_ed - e_ff))
    print("   one band, mu=1, M=3..14: max |E_ED - E_free| =", f"{worst:.2e}")
    worst = 0.0
    for M in range(3, 8):
        mu = [0.6, -0.3]
        t = [1.0, 0.55]
        e_ed = spin_chain_ground(M, t, mu, n_orb=2)
        fs = [lambda k, a=mu[0], b=t[0]: a - 2 * b * np.cos(k),
              lambda k, a=mu[1], b=t[1]: a - 2 * b * np.cos(k)]
        e_ff = free_ground(M, fs)
        worst = max(worst, abs(e_ed - e_ff))
    print("   two orbitals per cell (joint parity), M=3..7: max |E_ED - E_free| =",
          f"{worst:.2e}")


# ------------------------------------------------- Lambda and formula (18)
def lambda_min(y, v, span=3):
    """min over z in Lambda of sum_a v_a (z_a - y_a)^2 / 2 (diagonal V)."""
    best = np.inf
    for coset in (0.0, 0.5):
        centers = np.round(np.asarray(y) - coset)
        rng = [range(int(c) - span, int(c) + span + 1) for c in centers]
        for zi in itertools.product(*rng):
            z = np.array(zi, float) + coset
            s = z.sum()
            if coset == 0.0 and int(round(s)) % 2 != 0:
                continue
            if coset == 0.5 and int(round(s)) % 2 != 1:
                continue
            best = min(best, float(np.sum(v * (z - y) ** 2) / 2))
    return best


def predicted_scaled(M, kF_list, v_list):
    """(M/2pi) (E - M e_f) from (18): sum_a v_a[(z_a - s_a x_a)^2/2 - 1/24]
    minimized over Lambda. Each band contributes two edges +/- kF with
    s_a x_a = M kF/(2 pi) for both."""
    y, v = [], []
    for kF, vv in zip(kF_list, v_list):
        y += [M * kF / (2 * np.pi)] * 2
        v += [vv, vv]
    y, v = np.array(y), np.array(v)
    return lambda_min(y, v) - v.sum() / 24


def band(mu, t):
    """eps = mu - 2 t cos k, |mu| < 2t. Returns (f, kF, v, e_f)."""
    kF = math.acos(mu / (2 * t))
    v = 2 * t * math.sin(kF)
    e_f = (mu * 2 * kF - 4 * t * math.sin(kF)) / (2 * np.pi)
    return (lambda k: mu - 2 * t * np.cos(k)), kF, v, e_f


def part_B():
    print("B. one band, a(M) = M (E_M - M e_f)/(2 pi v), claimed -1/12 on M=6l, -1/18 on 6l+1")
    f, kF, v, ef = band(1.0, 1.0)
    for base in (6000, 60000):
        line = []
        for r in range(6):
            M = base + r
            a = M * (free_ground(M, [f]) - M * ef) / (2 * np.pi * v)
            pred = predicted_scaled(M, [kF], [v]) / v
            line.append(f"r={r}: {a:+.6f} (pred {pred:+.6f})")
        print("   M=", base, "+r:", "; ".join(line))
    print("   irrational filling mu = 0.7071...:")
    f, kF, v, ef = band(math.sqrt(0.5), 1.0)
    worst = 0
    vals = []
    for M in range(20000, 20040):
        a = M * (free_ground(M, [f]) - M * ef) / (2 * np.pi * v)
        pred = predicted_scaled(M, [kF], [v]) / v
        worst = max(worst, abs(a - pred))
        vals.append(a)
    print(f"   M=20000..20039: a ranges over [{min(vals):+.5f}, {max(vals):+.5f}];"
          f" max |a - pred| = {worst:.2e}")


def part_C():
    print("C. replacement-bound quantity L (E_2L - 2 E_L) / (pi v); Casimir value c/4 = 0.25")
    for mu in (1.0, math.sqrt(0.5)):
        f, kF, v, ef = band(mu, 1.0)
        out = []
        for L in range(30000, 30012):
            q = L * (free_ground(2 * L, [f]) - 2 * free_ground(L, [f])) / (np.pi * v)
            out.append(q)
        print(f"   mu={mu:.4f}: L=30000..30011 ->", " ".join(f"{q:.4f}" for q in out),
              f"  max = {max(out):.5f}")


def part_D():
    print("D. two decoupled bands, unequal velocities, one joint parity projection")
    b1 = band(0.37, 1.0)
    b2 = band(-0.81, 0.62)
    fs = [b1[0], b2[0]]
    ef = b1[3] + b2[3]
    worst = 0
    worst_sep = 0
    for M in list(range(4000, 4012)) + [9001, 15003]:
        X = M * (free_ground(M, fs) - M * ef) / (2 * np.pi)
        pred = predicted_scaled(M, [b1[1], b2[1]], [b1[2], b2[2]])
        # wrong rule: each band separately projected onto its own parity
        sep = sum(predicted_scaled(M, [b[1]], [b[2]]) for b in (b1, b2))
        worst = max(worst, abs(X - pred))
        worst_sep = max(worst_sep, abs(X - sep))
    print(f"   max |X - pred(Lambda)| = {worst:.2e};  max |X - pred(separate parities)| = {worst_sep:.2e}")


def part_E():
    """Torus heat trace (17) at the free point, one band:
    exact parity-projected Z versus B(t, M chi)."""
    print("E. free torus trace e^{beta M e_f} Z vs B(t, M chi) of (17), one band")
    for mu in (1.0, math.sqrt(0.5)):
        f, kF, v, ef = band(mu, 1.0)
        for M in (3000, 3001, 3004):
            for t in (0.3, 1.0):
                beta = t * M
                tot = 0.0
                for parity in (0, 1):
                    alpha = 0.5 if parity == 0 else 0.0
                    e = f(2 * np.pi * (np.arange(M) + alpha) / M)
                    neg = e[e < 0]
                    shift = beta * (M * ef - neg.sum())  # log of e^{-beta sum neg} e^{beta M e_f}
                    lp = np.sum(np.log1p(np.exp(-beta * np.abs(e))))
                    lm = np.sum(np.log1p(-np.exp(-beta * np.abs(e)))) if np.all(np.abs(e) > 0) else -np.inf
                    sgn = (-1) ** len(neg)
                    p = 1 if parity == 0 else -1
                    tot += 0.5 * (np.exp(shift + lp) + p * sgn * np.exp(shift + lm))
                y = M * kF / (2 * np.pi)
                theta = 0.0
                for coset in (0.0, 0.5):
                    c = round(y - coset)
                    for z1 in range(c - 12, c + 13):
                        for z2 in range(c - 12, c + 13):
                            zz = np.array([z1, z2]) + coset
                            ss = int(round(zz.sum()))
                            if (coset == 0.0 and ss % 2) or (coset == 0.5 and ss % 2 == 0):
                                continue
                            theta += math.exp(-math.pi * t * v * np.sum((zz - y) ** 2))
                osc = math.exp(2 * math.pi * t * 2 * v / 24)
                for l in range(1, 400):
                    osc /= (1 - math.exp(-2 * math.pi * t * l * v)) ** 2
                B = osc * theta
                print(f"   mu={mu:.4f} M={M} t={t}: exact {tot:.6f}  B {B:.6f}  rel {abs(tot-B)/B:.1e}")


if __name__ == "__main__":
    part_A()
    part_B()
    part_C()
    part_D()
    part_E()
