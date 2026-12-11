import sys, numpy as np, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, "/home/user/cd-conjecture/contrib/c_numerics_20261211/pipeline")
import cfit as cf

def open_profile(blocks, L, mu=0.0, norb=1):
    h = cf.ff_hopping_matrix(L, blocks, "open")
    C = cf.ff_ground_correlation(h, mu)
    x = np.arange(1, L)
    return x, cf.ff_profile(C, norb, x)

def show(tag, est, ctrue):
    print(f"{tag:55s} c={est.value:.4f} stat={est.stat:.4f} sys={est.sys:.4f}  true={ctrue}  bias/err={(est.value-ctrue)/max(est.err,1e-12):+.1f}")

for L in (64, 128, 256, 512):
    # XX at half filling (c=1)
    x, S = open_profile({1: -1.0}, L); show(f"XX open L={L}", cf.c_open(S, L, x), 1)
    # XX at kF = 0.3 pi incommensurate (mu = -cos(0.3pi)*2)
    x, S = open_profile({1: -1.0}, L, mu=-2*np.cos(0.3*np.pi)); show(f"XX open L={L} kF=0.3pi", cf.c_open(S, L, x), 1)
    # two decoupled XX chains, different fillings and v ratio 1:20 (2 orbitals)
    T1 = np.diag([-1.0, -0.05]); T0 = np.diag([0.0, 0.0])
    mu = None
    h = cf.ff_hopping_matrix(L, {0: np.diag([2*np.cos(0.3*np.pi), 0.05*2*np.cos(0.7*np.pi)]), 1: T1}, "open")
    C = cf.ff_ground_correlation(h, 0.0); x = np.arange(1, L); S = cf.ff_profile(C, 2, x)
    show(f"2xXX open L={L} kF=.3pi,.7pi v1:v2=1:20(ish)", cf.c_open(S, L, x), 2)
    # one-band poly with 3 Fermi pairs, unequal velocities (c=3)
    bl, v = cf.poly_band_blocks([0.2, 0.25, 2.5])
    x, S = open_profile(bl, L); show(f"poly3 open L={L} v={np.round(v/v.max(),3)}", cf.c_open(S, L, x), 3)
    # Ising via Majorana: TFIM critical = Kitaev chain t=Delta=1 at mu = 2? use BdG -> use XY trick:
    # S_Ising(L) open: compute from Majorana correlation
    def ising_open(L):
        # H = -sum X_i X_{i+1} - sum Z_i  ; Majorana matrix
        N = 2*L; A = np.zeros((N, N))
        for i in range(L):
            A[2*i, 2*i+1] += 1.0       # -Z_i = -i g_{2i} g_{2i+1}
        for i in range(L-1):
            A[2*i+1, 2*i+2] += 1.0     # -X X = -i g_{2i+1} g_{2i+2}
        A = A - A.T
        # ground state: Gamma = i<g g> ; H = (i/2) sum A_ij g_i g_j -> Gamma = -sign(iA) ...
        w, V = np.linalg.eigh(1j*A)
        G = (V @ np.diag(-np.sign(w)) @ V.conj().T).real if False else (V @ np.diag(-np.sign(w)) @ V.conj().T)
        out = []
        for xx in range(1, L):
            sub = G[:2*xx, :2*xx]
            nu = np.linalg.eigvalsh(sub)
            nu = np.abs(nu); nu = nu[nu > 0]  # eigenvalues come in +-; take pairs
            nu = np.sort(nu)[::2]
            p = np.clip((1+nu)/2, 1e-15, 1-1e-15)
            out.append(-np.sum(p*np.log(p)+(1-p)*np.log(1-p)))
        return np.arange(1, L), np.array(out)
    x, S = ising_open(L); show(f"Ising open L={L}", cf.c_open(S, L, x), 0.5)

# Ring controls
for L in (62, 126, 254):
    k = 2*np.pi*np.arange(L)/L; eps = -2*np.cos(k)
    occ = k[eps < 0] ; x = np.arange(1, L)
    S = cf.ff_ring_block_entropies(occ, L, x); show(f"XX ring L={L}", cf.c_ring(S, L, x), 1)

# Casimir: two decoupled XX rings, v1=2, v2=0.1 (A = 2.1), c=2
print("--- Casimir")
for vr in (1.0, 0.05):
    Ls = np.array([30, 42, 54, 66, 78, 90, 102])  # L=4m+2 half filling, nondegenerate PBC
    E0 = []
    for L in Ls:
        k = 2*np.pi*np.arange(L)/L
        e1 = -2*np.cos(k); e2 = -2*vr*np.cos(k)
        E0.append(e1[e1 < 0].sum() + e2[e2 < 0].sum())
    est = cf.casimir_fit(Ls, np.array(E0))
    print(f"2xXX ring v=(2,{2*vr}) A_fit={est.value:.5f}+-{est.err:.2e}  expected sum c v = {2+2*vr:.3f}; naive c=A/vmax={est.value/2:.3f}")
