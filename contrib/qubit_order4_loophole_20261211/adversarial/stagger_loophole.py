"""Explicit period-2 construction that ENLARGES P4 beyond the q=1 space while keeping orders 1-2 on P
equal to the default branch:  a1=1, b1=-1 on every bond, order-2 pair amplitude p=-1 on even bonds (j,j+1),
p=3 on odd bonds.  Prediction: X4=0 everywhere, X3=0 for pairs (x,x+3) with x even, X3=-4 for x odd.
So P4 = {gaps>=4} U {gap-3 pairs with even left particle}.  Then classify K5, K6 on P4."""
import sys, json, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from adv_core import pipeline, sites, gaps_of, popcount

L = int(sys.argv[1]) if len(sys.argv) > 1 else 12
# optional: theta phi -> odd-bond amplitudes a_o=-1+2e^{i phi}, b_o=1-2e^{i theta} (keeps both gap-2 penalties = 2);
# even bonds a_e=1, b_e=-1; p_e=a_e b_e, p_o=a_e a_o - a_e b_e + b_e b_o  (X3(even)=X4=0 locus)
if len(sys.argv) > 3 and sys.argv[2] == 'locus':
    th, ph = float(sys.argv[3]), float(sys.argv[4])
    ae, be = 1., -1.; ao = -1+2*np.exp(1j*ph); bo = 1-2*np.exp(1j*th)
    pe = ae*be; po = ae*ao - ae*be + be*bo
elif len(sys.argv) > 3:
    ae, be, ao, bo = 1., -1., 1., -1.
    pe, po = complex(sys.argv[2]), complex(sys.argv[3])
else:
    ae, be, ao, bo = 1., -1., 1., -1.
    pe, po = -1., 3.
print('a_e,b_e,a_o,b_o =', ae, be, np.round(ao, 6), np.round(bo, 6))
J1 = [dict(a=(ae if j % 2 == 0 else ao), b=(be if j % 2 == 0 else bo)) for j in range(L)]
J2 = [dict(p=(pe if j % 2 == 0 else po)) for j in range(L)]
info = pipeline(L, [dict(v=1.), J1, J2], P=2, upto=6)
print(f'L={L} p_even={pe} p_odd={po}')
print('order1|P', info['order1_on_P'], 'ord2 min eig', info['order2_min_eig'], 'ord3|P2', info['order3_on_P2'],
      'ord4 min eig on P2', info['order4_min_eig'])
st2 = info['P2']; K4 = info['K4']
for x0 in (0, 1):
    for g in (3, 4, 5, 6):
        s = (1 << x0) | (1 << ((x0+g) % L))
        i = int(np.flatnonzero(st2 == s)[0])
        print(f'  K4 diag pair ({x0},{x0+g}) = {K4[i,i].real:.10f}')
st4 = info['P4']
print('dim P2', len(st2), 'dim P4', len(st4))
# count P4 two-particle gaps
two = [x for x in st4 if bin(int(x)).count('1') == 2]
def leftgap(x):
    s = sites(x, L); g = (s[1]-s[0]) % L
    return (s[0] % 2, g) if g <= L - g else (s[1] % 2, L - g)
print('two-particle P4 states (parity of left particle, short gap):', sorted(set(leftgap(x) for x in two)))
K5 = info['K5']; K6 = info['K6']
print('max |K5| on P4 after ct5:', np.abs(K5).max(), ' ct5 fit res', info['ct5_res'])
print('ct6 (n_e,n_o,t_e re/im,t_o re/im,f_e re/im,f_o re/im,1):', np.round(info['ct6'], 6))
idx = {int(x): i for i, x in enumerate(st4)}
N = popcount(st4)
# one-body hops
one = [x for x in st4 if bin(int(x)).count('1') == 1]
hops = {}
for x in one:
    s0 = sites(x, L)[0]
    for y in one:
        s1 = sites(y, L)[0]
        v = K6[idx[int(y)], idx[int(x)]]
        if abs(v) > 1e-9 and s1 != s0:
            r = (s1 - s0) % L
            r = r if r <= L//2 else r - L
            hops[(s0 % 2, r)] = complex(np.round(v, 9))
print('one-body K6 hops (start parity, range): amp')
for k in sorted(hops):
    print('  ', k, hops[k])
# residue classes reachable from site 0 under one-body hops
adj = {s: set() for s in range(L)}
for (par, r), v in hops.items():
    for s in range(L):
        if s % 2 == par:
            adj[s].add((s+r) % L)
seen = {0}; stack = [0]
while stack:
    s = stack.pop()
    for t in adj[s]:
        if t not in seen:
            seen.add(t); stack.append(t)
print('sites reachable from 0 by eps^6 one-body hops:', sorted(seen))
# N-changing and correlated two-particle moves
nch = 0.; corr = []
for i, x in enumerate(st4):
    for j, y in enumerate(st4):
        v = K6[j, i]
        if abs(v) < 1e-9 or i == j:
            continue
        if N[i] != N[j]:
            nch = max(nch, abs(v)); continue
        sx, sy = set(sites(x, L)), set(sites(y, L))
        if len(sx - sy) > 1:
            corr.append((sites(x, L), sites(y, L), complex(np.round(v, 9))))
print('max N-changing |K6|:', nch)
print('number of correlated (>=2 particles move) K6 elements:', len(corr), corr[:6])
# assisted hops: compare two-particle one-body moves with free hop
dev = 0.
for i, x in enumerate(st4):
    if N[i] != 2:
        continue
    for j, y in enumerate(st4):
        if N[j] != 2 or i == j or abs(K6[j, i]) < 1e-12:
            continue
        sx, sy = set(sites(x, L)), set(sites(y, L))
        if len(sx - sy) == 1:
            a = list(sx - sy)[0]; b = list(sy - sx)[0]
            r = (b - a) % L; r = r if r <= L//2 else r - L
            dev = max(dev, abs(K6[j, i] - hops.get((a % 2, r), 0)))
print('max deviation of 2-particle single-mover element from free one-body hop:', dev)
