"""Independent brute-force cross-check of local_proof.py (numpy over all bit strings).  Usage: python3 xcheck_local.py NAME rp
 (B') over ALL 2^M strings, M = rd + 2(rp-1): if every rp-window is a legal factor and the central gate fires, every
      rewrite keeps every rp-window a legal factor.
 (C') C1b = max #firing gates meeting a fixed non-factor rp-window, over ALL 2^(2rd+rp-2) strings (bits as integers).
 (Z)  number of zero-penalty ring strings, trace(T^L) of the window transfer matrix, versus l*d^(L/l) (0 if l does not
      divide L), L = rp..72: zero penalty <=> legal (legal strings have zero penalty by construction).
Legal factors are recomputed here from words (no shared code with local_proof.py except the design table).
"""
import sys, itertools, json
import numpy as np
from designs import DESIGNS

name, rp = sys.argv[1], int(sys.argv[2])
Dz = DESIGNS[name]; W, l, nd, rd, d = Dz['W'], Dz['l'], Dz['nd'], Dz['rd'], Dz['d']
# legal factors as integers, bit t = character t
def toint(s):
    return int(s[::-1], 2)
big = ''.join(W[a] for a in [0] * 0)
Fset = set()
for seq in itertools.product(range(d), repeat=rp // l + 2):
    s = ''.join(W[a] for a in seq)
    for p in range(l):
        Fset.add(toint(s[p:p + rp]))
Fok = np.zeros(1 << rp, bool); Fok[list(Fset)] = True
Gok = -np.ones(1 << rd, np.int64)
gv = {}
for a in range(d):
    for b in range(d):
        y = toint(W[a] + W[b][:nd]); Gok[y] = a * d + b; gv[a * d + b] = y
gvals = np.array([gv[k] for k in range(d * d)])
out = dict(design=name, rp=rp)
# B'
M = rd + 2 * (rp - 1); c0 = rp - 1
x = np.arange(1 << M, dtype=np.int64)
allF = np.ones(len(x), bool)
for j in range(M - rp + 1):
    allF &= Fok[(x >> j) & ((1 << rp) - 1)]
g = Gok[(x >> c0) & ((1 << rd) - 1)]
sel = allF & (g >= 0)
xs, gs = x[sel], g[sel]
viol = 0
for ng in range(d * d):
    x2 = xs ^ ((gvals[gs] ^ gvals[ng]) << c0)
    ok = np.ones(len(x2), bool)
    for j in range(M - rp + 1):
        ok &= Fok[(x2 >> j) & ((1 << rp) - 1)]
    viol += int((~ok).sum())
out.update(B_allF=int(allF.sum()), B_firing=int(sel.sum()), B_violations=viol)
del x, allF, g
# C'
T = 2 * rd + rp - 2
x = np.arange(1 << T, dtype=np.int64)
cnt = np.zeros(len(x), np.int8)
for i in range(rd + rp - 1):
    cnt += Gok[(x >> i) & ((1 << rd) - 1)] >= 0
badc = ~Fok[(x >> (rd - 1)) & ((1 << rp) - 1)]
out['C1b'] = int(cnt[badc].max()); out['C1'] = int(cnt.max())
del x, cnt, badc
# Z: transfer matrix on (rp-1)-bit states
S = 1 << (rp - 1)
Tm = np.zeros((S, S), dtype=object)
for f in Fset:
    Tm[f & (S - 1), f >> 1] += 1
zres = []
Pm = np.identity(S, dtype=object)
for L in range(1, 73):
    Pm = Pm.dot(Tm)
    if L >= rp:
        tr = int(np.trace(Pm))
        exp = l * d ** (L // l) if L % l == 0 else 0
        zres.append(tr == exp)
out['Z_all_L_ok'] = all(zres); out['Z_L_range'] = [rp, 72]
print(json.dumps(out), flush=True)
