"""PR8: species self-energy spread in the soft-rod SU(n) model.  Labels are exactly conserved (U(1)^n), so with
self-energies eps_a the ground state is min over ALL contents of E(content) + sum_a eps_a N_a.
usage: python pr8.py n N Lsq s U [kmax]   (ring, fermionic sign; L = Lsq + (s-1) N)
n = 2: E(N-k, k) for k = 0..kmax (default N//2).  n = 3: all contents (up to permutation).
Output jsonl -> data/pr8.jsonl: energies per content and
  n=2: dEc  = max_k [E(N,0) - E(N-k,k)]/k    (species 2 present in the ground state iff eps_2 - eps_1 < dEc)
       dEc1 = E(N,0) - E(N-1,1)               (single-minority threshold = mu_2 - mu_1 at rho_2 -> 0)
  n=3: dEc3 = largest spread D of eps = (0, D/2, D) for which the global ground content has all 3 species."""
import sys, json, time, itertools, numpy as np
from rods import *
n, N, Lsq, s = map(int, sys.argv[1:5]); U = float(sys.argv[5])
kmax = int(sys.argv[6]) if len(sys.argv) > 6 else N // 2
L = Lsq + (s - 1) * N
t0 = time.time()
E = {}
if n == 2:
    conts = [(N - k, k) for k in range(kmax + 1)]
else:
    conts = sorted({tuple(sorted(c, reverse=True)) for c in itertools.product(range(N + 1), repeat=n) if sum(c) == N})
for c in conts:
    sec = Sector(L, c)
    E[c] = float(lowest(hamiltonian(sec, s, U), 1)[0][0])
    print(c, sec.D, E[c], round(time.time() - t0, 1), flush=True)
rec = dict(n=n, N=N, Lsq=Lsq, s=s, U=U, L=L, E={','.join(map(str, c)): v for c, v in E.items()})
if n == 2:
    E0 = E[(N, 0)]
    rec['dEc'] = max((E0 - E[(N - k, k)]) / k for k in range(1, kmax + 1))
    rec['dEc1'] = E0 - E[(N - 1, 1)]
    rec['gs_k_eps0'] = min(E, key=E.get)[1]
else:
    def gs(D):
        eps = np.array([0, D / 2, D])
        best = None
        for c in E:
            for p in set(itertools.permutations(c)):
                val = E[c] + float(np.dot(eps, p))
                if best is None or val < best[0]: best = (val, p)
        return best[1]
    Ds = np.linspace(0, 4, 4001)
    occ = [min(gs(D)) > 0 for D in Ds]
    rec['dEc3'] = float(Ds[np.argmin(occ)]) if not all(occ) else None
    rec['gs_eps0'] = gs(0.0)
rec['sec'] = time.time() - t0
print(json.dumps(rec), flush=True)
open('data/pr8.jsonl', 'a').write(json.dumps(rec) + '\n')
