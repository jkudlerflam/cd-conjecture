"""Label (spin) gap and ring entanglement of SU(n) rods at fixed squeezed geometry L' = L - (s-1)N.
usage: python gapscan.py n N Lsq s U [U ...]   (flat step V(r)=U, |r|<s; equal content; fermions)
Writes jsonl lines to data/gapscan.jsonl"""
import sys, json, time, numpy as np
from rods import *
from twobody import delta
args = sys.argv[1:]
pbc = True
if args[0] == 'obc': pbc = False; args = args[1:]
n, N, Lsq, s = map(int, args[:4]); Us = [float(u) for u in args[4:]]
L = Lsq + (s - 1) * N
c0 = [N // n] * n
for i in range(N - sum(c0)): c0[i] += 1
c1 = list(c0); c1[0] += 1; c1[-1] -= 1
for U in Us:
    t0 = time.time()
    sec0 = Sector(L, c0); H0 = hamiltonian(sec0, s, U, pbc=pbc); w0, V0 = lowest(H0, 2)
    sec1 = Sector(L, c1); H1 = hamiltonian(sec1, s, U, pbc=pbc); w1, _ = lowest(H1, 1)
    ells = list(range(1, L // 2 + 1))
    S = entropies(sec0, V0[:, 0], ells)
    if pbc: cc = chord_c(S[1:], ells[1:], L)
    else:
        ells = list(range(1, L)); S = entropies(sec0, V0[:, 0], ells)
        x = np.log(2 * L / np.pi * np.sin(np.pi * np.array(ells) / L)); cc = 6 * np.polyfit(x[1:-1], S[1:-1], 1)[0]
    d = delta([U] * s) if U > 0 else float('nan')
    rec = dict(pbc=pbc, n=n, N=N, Lsq=Lsq, s=s, L=L, U=U, c0=c0, c1=c1, E0=w0[0], E0b=w0[1], E1=w1[0],
               gap_label=w1[0] - w0[0], Lgap=L * (w1[0] - w0[0]), Lsq_gap=Lsq * (w1[0] - w0[0]),
               delta=d, gap_over_delta=(w1[0] - w0[0]) / d, chord_c=cc, S=list(S), dim=sec0.D, sec=time.time() - t0)
    print(json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in rec.items() if k != 'S'}), flush=True)
    open('data/gapscan.jsonl', 'a').write(json.dumps(rec) + '\n')
