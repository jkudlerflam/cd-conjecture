import sys, numpy as np, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, "/home/user/cd-conjecture/contrib/c_numerics_20261211/pipeline")
import cfit as cf
def show(tag, est, ctrue):
    print(f"{tag:45s} c={est.value:.4f} stat={est.stat:.4f} sys={est.sys:.4f} true={ctrue} (val-true)/err={(est.value-ctrue)/max(est.err,1e-12):+.1f}")
for L in (62, 126, 254):
    k = 2*np.pi*np.arange(L)/L; x = np.arange(1, L)
    S = cf.ff_ring_block_entropies(k[-2*np.cos(k) < 0], L, x); show(f"XX ring L={L}", cf.c_ring(S, L, x), 1)
    occ = k[(np.cos(k) > np.cos(0.3*np.pi))]
    S = cf.ff_ring_block_entropies(occ, L, x); show(f"XX ring L={L} kF~0.3pi", cf.c_ring(S, L, x), 1)
print("--- Casimir, two decoupled XX rings, Q fixed per chain (L=4m+2, nondegenerate)")
Ls = np.array([30, 42, 54, 66, 78, 90, 102])
for vr in (1.0, 0.3, 0.05):
    E0 = []; v_lv = []
    for L in Ls:
        k = 2*np.pi*np.arange(L)/L
        e1 = -2*np.cos(k); e2 = -2*vr*np.cos(k)
        E0.append(e1[e1 < 0].sum() + e2[e2 < 0].sum())
    est = cf.casimir_fit(Ls, np.array(E0))
    # momentum-2pi/L particle-hole energies, each chain
    L = Ls[-1]; dE = [2*s*(np.cos(np.pi/2 - np.pi/L) - np.cos(np.pi/2+np.pi/L))/2*2 for s in (1, vr)]
    # exact: moving one fermion across kF by 2pi/L: eps(kF+pi/L)-eps(kF-pi/L) = 4 v sin(pi/L)
    dE = [4*s*np.sin(np.pi/L) for s in (1, vr)]
    tv = cf.tower_velocities(L, np.array(dE), 0.0)
    print(f"v=(2,{2*vr}): A_fit={est.value:.5f} +- {est.err:.1e} (exact sum c v={2+2*vr})  A/v_min={est.value/(2*vr):.3f}  A/v_max={est.value/2:.3f}  tower_velocities={tv}")
