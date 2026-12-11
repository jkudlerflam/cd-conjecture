"""[numerical] Frustration-free representative H_ff = sum_bonds |v><v|, v = |11> + eps(conj(be)|01> + conj(al)|10>) + eps^2 conj(p)|00>,
expanded exactly in eps (orders 0-4), no counterterms. Checks: order-1 on P vanishes, order-2 on P has kernel = gaps>=3,
order-3 on P2 vanishes, and the order-4 operator on P2 is diagonal and pair additive with
Pi3 = (2/3)|p-(al^2-al be+be^2)|^2, Pi4 = |p-(al^2+be^2)/2|^2 relative to the one-body part (which is also reported)."""
import numpy as np, sys
from tools import *
L = 12
rng = np.random.default_rng(5)
for trial in range(5):
    al = 1 + 0.3*(rng.normal()+1j*rng.normal()); be = -1 + 0.3*(rng.normal()+1j*rng.normal()); p = 1.5*(rng.normal()+1j*rng.normal())
    if trial == 0: al, be, p = 1., -1., 1.
    J = {0: dict(v=1.), 1: dict(a=al, b=be), 2: dict(u=abs(al)**2+abs(be)**2, t=al*np.conj(be), p=p),
         3: dict(f=(np.conj(al)+np.conj(be))*p, b=-np.conj(al)*p, a=-np.conj(be)*p),
         4: dict(s=abs(p)**2, u=-2*abs(p)**2, v=abs(p)**2)}
    o = hierarchy(L, J, 4, P4_override=None) if False else None
    o = hierarchy(L, J, 3)
    o = hierarchy(L, J, 4, P4_override=o['P2'])
    P2 = o['P2']; idx = words_index(P2); K4 = dense(o['K'][4])
    e0 = K4[idx[0], idx[0]].real; e1 = K4[idx[1], idx[1]].real
    pi = {g: K4[idx[two_particle(L, 0, g)], idx[two_particle(L, 0, g)]].real - 2*e1 + e0 for g in (3, 4, 5, 6)}
    print(f"al={al:.3f} be={be:.3f} p={p:.3f}  |S1|={np.abs(o['S'][1]).max():.1e} |K3 on P2|={np.abs(o['K'][3]).max():.1e} "
          f"P2dim={len(P2)} vac={e0:.4f} 1body={e1:.4f} offdiag K4(N<=2 rows)={max(np.abs(np.delete(K4[idx[two_particle(L,0,g)]], idx[two_particle(L,0,g)])).max() for g in (3,4,5)):.1e}")
    print('   Pi3', round(pi[3], 10), 'pred', round(2/3*abs(p-(al**2-al*be+be**2))**2, 10), ' Pi4', round(pi[4], 10),
          'pred', round(abs(p-(al**2+be**2)/2)**2, 10), ' Pi5,Pi6', round(pi[5], 10), round(pi[6], 10))
