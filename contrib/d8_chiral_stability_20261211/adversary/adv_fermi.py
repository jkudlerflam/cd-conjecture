"""Adversary: independent Fermi points + quartic/sextic mismatches for chiral d=8 rail members.
Method differs from nscaling/chiral_members.py (polynomial roots on |z|=1): here sign changes of the real
function det h(k) on a uniform k-grid, refined by mpmath findroot (secant/anderson), at high dps.
T from d8_arbitrary_chirality_20261207/audit_intervals.physical_transfer (not a team script).
usage: python3 adv_fermi.py n e beta(float or pi/3) [grid]
"""
import sys, itertools, json
from pathlib import Path
import mpmath as mp
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "d8_arbitrary_chirality_20261207"))
from flint import ctx
from audit_intervals import physical_transfer

n, e = int(sys.argv[1]), int(sys.argv[2])
bs = sys.argv[3]; grid = int(sys.argv[4]) if len(sys.argv) > 4 else 4000
mp.mp.dps = 60 + 4 * n * n + 2 * e
ctx.prec = 1024 + 160 * n
t = physical_transfer(n, 4 ** (n + 4))
s = abs(t[0, 0])
T = mp.matrix(n, n)
for i in range(n):
    for j in range(n):
        m_, x_ = (t[i, j] / s).mid().man_exp()
        T[i, j] = mp.ldexp(mp.mpf(int(m_)), int(x_))
beta = mp.pi / 3 if bs == "pi/3" else mp.mpf(bs)
u = mp.mpf(10) ** (-e); chi = beta * u
def h(k):
    H = mp.expj(k) * T + mp.expj(-k) * T.T
    for i in range(n):
        H[i, i] += u
        if i + 1 < n:
            H[i, i + 1] += 1j * chi; H[i + 1, i] -= 1j * chi
    return H
def f(k):
    return mp.re(mp.det(h(k)))
ks = [-mp.pi + 2 * mp.pi * j / grid for j in range(grid + 1)]
vals = [f(k) for k in ks]
roots = []
for j in range(grid):
    if vals[j] == 0 or vals[j] * vals[j + 1] < 0:
        r = mp.findroot(f, (ks[j], ks[j + 1]), solver="anderson")
        roots.append(r)
# velocities: eigenvector of h at root, v = <psi| dh/dk |psi>
out = []
for r in roots:
    E, V = mp.eighe(h(r)) if hasattr(mp, 'eighe') else mp.eighe(h(r))
    i0 = min(range(n), key=lambda i: abs(E[i]))
    psi = V[:, i0]
    dh = 1j * mp.expj(r) * T - 1j * mp.expj(-r) * T.T
    v = mp.re((psi.H * dh * psi)[0])
    w = [abs(psi[i]) ** 2 for i in range(n)]
    out.append((r, v, w))
print(f"n={n} e={e} beta={bs}: {len(roots)} Fermi points")
for r, v, w in out:
    print(f"  k={mp.nstr(r,15):>20}  v={mp.nstr(v,5):>12}  w_last={mp.nstr(w[-1],6)}")
K = [r for r, _, _ in out]
P = len(K)
def wrap(x):
    x = mp.fmod(x + mp.pi, 2 * mp.pi)
    if x < 0: x += 2 * mp.pi
    return x - mp.pi
pairs = list(itertools.combinations(range(P), 2))
q4 = []
for a, b in itertools.combinations(pairs, 2):
    if set(a) & set(b) and False: pass
    if a == b: continue
    q4.append((abs(wrap(K[a[0]] + K[a[1]] - K[b[0]] - K[b[1]])), a, b))
q4.sort(key=lambda x: x[0])
# also "doubles": k_a+k_a - k_c - k_d (same point twice, Pauli-allowed only with derivative; report separately)
print(" smallest quartic (distinct pairs, sharing allowed):")
for q, a, b in q4[:6]:
    print(f"  {mp.nstr(q,6):>12}  {a}<-{b}  chir(out)={[('R' if out[i][1]>0 else 'L') for i in a]} chir(in)={[('R' if out[i][1]>0 else 'L') for i in b]}")
q6 = []
trip = list(itertools.combinations(range(P), 3))
for a in trip:
    for b in trip:
        if set(a) & set(b): continue
        if a < b:
            q6.append((abs(wrap(sum(K[i] for i in a) - sum(K[i] for i in b))), a, b))
q6.sort(key=lambda x: x[0])
print(" smallest sextic (disjoint triples):", [(mp.nstr(q, 6), a, b) for q, a, b in q6[:3]])
json.dump({"n": n, "e": e, "beta": bs, "k": [str(x) for x in K], "v": [str(o[1]) for o in out],
           "q4": [[str(q), a, b] for q, a, b in q4[:20]], "q6": [[str(q), a, b] for q, a, b in q6[:10]]},
          open(f"adv_fermi_n{n}_e{e}_b{bs.replace('/','_')}.json", "w"), indent=1)
