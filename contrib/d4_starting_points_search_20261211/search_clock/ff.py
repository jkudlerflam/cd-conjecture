"""Free fermions at d=4 (4 Majoranas per site, JW inside the chain): zero counting, explicit c=2 bonds, checks.

  python ff.py  -> data/ff.json, prints a summary.

(a) For random real (A antisym, B) the Bloch determinant z^4 det h(z) has degree <= 8: count unit-circle roots.
(b) Explicit bonds: two-species NN hopping (number conserving, c=2), four critical Kitaev/Ising Majorana chains
    (c = 4 x 1/2 = 2), and an incommensurate two-species bond.
(c) Free-fermion ring energies with periodic / antiperiodic fermion BC; Casimir c from L up to 2000 (exact for
    the quadratic model) and comparison of the spin-ring ED ground energy (literal 16x16 bond, ed.py) with
    the parity-selected free-fermion energy at L = 4..8.
"""
import json
from clib import *


def M_ring(A, B, L, bc):
    """Majorana coupling matrix (4L x 4L, real antisym) of H = (i/4) g^T M g on a ring; bc=+1 periodic, -1 anti."""
    M = np.zeros((4 * L, 4 * L))
    for j in range(L):
        M[4 * j:4 * j + 4, 4 * j:4 * j + 4] += A
        jn = (j + 1) % L
        s = bc if jn == 0 else 1
        M[4 * j:4 * j + 4, 4 * jn:4 * jn + 4] += s * B
        M[4 * jn:4 * jn + 4, 4 * j:4 * j + 4] -= s * B.T
    return M


def ff_energy(A, B, L, bc):
    """Ground energy and ground-state fermion parity of H = (i/4) g^T M g."""
    M = M_ring(A, B, L, bc)
    w = np.linalg.eigvalsh(1j * M)
    E0 = -0.25 * np.abs(w).sum()
    # parity of the free ground state: sign of Pf(M) (with the convention P = prod_j (-i g_{2j} g_{2j+1}))
    from scipy.linalg import schur
    T, Zm = schur(M, output='real')
    # Pf(M) = det(Zm) * prod of 2x2 block entries T[2i,2i+1]
    pf = np.linalg.det(Zm) * np.prod([T[2 * i, 2 * i + 1] for i in range(2 * L)])
    return E0, np.sign(pf)


def AB_two_species(t=1.0, mu=0.0):
    """-t sum_s (c_{s,j}^dag c_{s,j+1} + h.c.) - mu sum n (dispersion -2t cos k - mu per species), in Majoranas.
    Mode A = Majoranas 0,1; mode B = Majoranas 2,3."""
    A = np.zeros((4, 4)); B = np.zeros((4, 4))
    for m in (0, 1):
        a, b = 2 * m, 2 * m + 1
        # -t(c_j^dag c_{j+1} + h.c.) = (i t/2)(g_{a,j} g_{b,j+1} - g_{b,j} g_{a,j+1})  ->  2B = 2*(t/2)*[[0,1],[-1,0]]
        B[a, b] += t; B[b, a] -= t
        # with c = (g_a - i g_b)/2 (jw_modes convention) n = (1 - i g_a g_b)/2, so -mu n -> A_ab = +mu
        A[a, b] += mu; A[b, a] -= mu
    return A, B


def AB_four_ising(J=1.0):
    """Four decoupled critical Majorana (Ising/Kitaev) chains: Majorana chain i J g_{2r} g_{2r+1} on a
    2-Majorana-per-cell sublattice; here site j has 4 Majoranas = 2 cells of each of two chains.  Implemented as
    Majorana chain(s) with uniform hopping i J g_x g_{x+1} along each of two interleaved strands."""
    # H = (i J/2) sum_j sum_a g_{j,a} g_{j+1,a}: four decoupled uniform Majorana strands, each a critical
    # Majorana chain (= critical Ising, c = 1/2), total c = 2.  Bloch: h(k) = -2 J sin k * 1_4.
    return np.zeros((4, 4)), J * np.eye(4)


def parity_resolved(A, B, L, bc):
    """Lowest energy in each fermion-parity sector (+1, -1) for the given fermion BC."""
    M = M_ring(A, B, L, bc)
    lam = np.sort(np.abs(np.linalg.eigvalsh(1j * M)))[::2]
    E0, p = ff_energy(A, B, L, bc)
    return {p: E0, -p: E0 + lam[0]}


def bonds_from(A, B):
    return quad_bond(A, B)


def ff_energy_k(A, B, L, bc):
    """Same ground energy via Bloch momenta k = (2 pi n + (0 if bc=+1 else pi))/L (no parity info)."""
    ks = (2 * np.pi * np.arange(L) + (0 if bc == 1 else np.pi)) / L
    E = 0.0
    for k in ks:
        E -= 0.25 * np.abs(np.linalg.eigvalsh(1j * (A + B * np.exp(1j * k) - B.T * np.exp(-1j * k)))).sum()
    return E


def casimir_ff(A, B, Ls, bc):
    out = []
    for L1, L2 in zip(Ls[:-1], Ls[1:]):
        e1 = ff_energy_k(A, B, L1, bc) / L1; e2 = ff_energy_k(A, B, L2, bc) / L2
        out.append(6 * (e1 - e2) / (np.pi * (1 / L2 ** 2 - 1 / L1 ** 2)))
    return out


if __name__ == '__main__':
    rng = np.random.default_rng(1)
    out = {}
    # (a) random sampling of zero counts
    hist = {}
    for _ in range(5000):
        A = rng.normal(size=(4, 4)); A = A - A.T; B = rng.normal(size=(4, 4))
        # bias towards criticality: tune on-site scale so zeros appear
        A *= rng.uniform(0, 2)
        n, _r = bloch_zeros(A, B)
        hist[n] = hist.get(n, 0) + 1
    out['random_zero_count_hist'] = hist
    print('zeros on |z|=1 for 5000 random (A,B):', dict(sorted(hist.items())))
    # (b) explicit bonds
    rows = {}
    for name, (A, B) in {'two_species_hop': AB_two_species(1.0, 0.0),
                         'two_species_hop_mu0.7': AB_two_species(1.0, 0.7),
                         'four_majorana_chains': AB_four_ising(1.0)}.items():
        n, roots = bloch_zeros(A, B)
        ks = np.sort(np.angle(roots[np.abs(np.abs(roots) - 1) < 1e-3]))
        # dispersion slopes: eigenvalues of h(k)
        vel = []
        for k0 in ks:
            dk = 1e-5
            e1 = np.linalg.eigvalsh(1j * (A + B * np.exp(1j * (k0 + dk)) - B.T * np.exp(-1j * (k0 + dk))))
            e0 = np.linalg.eigvalsh(1j * (A + B * np.exp(1j * (k0 - dk)) - B.T * np.exp(-1j * (k0 - dk))))
            vel.append(float(np.max(np.abs(e1 - e0)) / (2 * dk)))
        vF = float(np.median(vel))   # all crossings have the same |slope| in these examples (checked: slopes list)
        cP = casimir_ff(A, B, [1002, 2002], +1)[0] / vF; cA = casimir_ff(A, B, [1002, 2002], -1)[0] / vF
        # compare literal spin-ring ED ground energy with free fermions (parity-selected BC)
        h = quad_bond(A, B)
        cmp = []
        for L in (4, 5, 6, 7):
            Es = min(lowspec(h, L, nev=1))[0]
            # rule checked on the full spectrum at L=3,4 (see NOTES): spin ring = (APBC, parity +1) u (PBC, parity -1)
            rP = parity_resolved(A, B, L, +1); rA = parity_resolved(A, B, L, -1)
            Eff = min(rA[1], rP[-1])
            cmp.append(dict(L=L, E_spin=Es, E_ff_rule=Eff, diff=Es - Eff))
        rows[name] = dict(n_zeros=n, k_zeros=[round(float(k), 4) for k in ks], slopes=[round(v, 4) for v in vel],
                          c_from_zeros=n / 4, c_cas_ff_PBC=cP, c_cas_ff_APBC=cA, spin_vs_ff=cmp,
                          A=A.tolist(), B=B.tolist())
        print(name, 'zeros', n, 'k', np.round(ks, 3), 'c_cas(1002,2002) P/AP', round(cP, 4), round(cA, 4))
        for r in cmp:
            print('   L=%d E_spin=%.10f  E_ff(AP even | P odd)=%.10f diff=%.1e' % (r['L'], r['E_spin'], r['E_ff_rule'], r['diff']))
    out['bonds'] = rows
    json.dump(out, open('data/ff.json', 'w'), indent=1, default=float)
