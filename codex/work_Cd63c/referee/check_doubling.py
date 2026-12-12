"""ED of L(E_2L - 2E_L)/M for XYZ bonds, L=2..LMAX (2L up to 2*LMAX sites),
plus the Section 1 sign comparisons:
  (a) even N: E_N(J) = F_N  (F = bond -A XX - B YY + C ZZ, C with product sign)
  (b) odd N, J_x J_y J_z < 0: E_N >= F_N
  (c) odd N, J_x J_y J_z >= 0: 2 E_N >= E_{N-1} + E_{N+1}
Usage: python3 check_doubling.py [LMAX]   (LMAX=10 takes several minutes)"""
import sys, itertools, numpy as np, edlib as e
LMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 8
rng = np.random.default_rng(7)

bonds = []
# all 8 sign patterns of a generic triple, and of permutations
base = [(1.0, 0.62, 0.27), (1.0, 0.9, 0.85), (1.0, 0.35, 0.05)]
for b in base:
    for sg in itertools.product([1, -1], repeat=3):
        bonds.append(('generic', np.array(sg)*np.array(rng.permutation(b))))
# near critical lines J_a = +-J_b (two largest equal, and smaller two equal)
for eps in [1e-3, 1e-2]:
    for sg in itertools.product([1, -1], repeat=3):
        bonds.append(('A~B', np.array(sg)*np.array([1.0, 1-eps, 0.4])))
        bonds.append(('B~|C|', np.array(sg)*np.array([1.0, 0.5, 0.5-eps])))
# free point J_z=0, and XX, Heisenberg, Ising controls
for sg in [(1, 1), (1, -1)]:
    bonds.append(('free', np.array([sg[0]*1.0, sg[1]*0.6, 0.0])))
    bonds.append(('free~iso', np.array([sg[0]*1.0, sg[1]*0.999, 0.0])))
for c in [(1, 1, 1), (-1, -1, -1), (1, 1, 0), (1, 1, -0.5), (1, 1, 0.5), (0, 0, 1), (0, 0, -1), (1, 1, 2), (1, 1, -2)]:
    bonds.append(('control', np.array(c, float)))
for t in range(16):
    bonds.append(('random', rng.normal(size=3)))

cache = {}
def E(J, N):
    key = (tuple(np.round(J, 14)), N)
    if key not in cache:
        cache[key] = e.ring_energy(e.xyz_bond(J), N)
    return cache[key]

def Fbond(J):
    a = np.sort(np.abs(J))[::-1]
    sgn = np.sign(np.prod(J)) if np.prod(J) != 0 else 1
    return np.array([-a[0], -a[1], sgn*a[2]])

maxQ = -np.inf; arg = None
viol = dict(a=0, b=0, c=0)
worst = dict(a=0., b=np.inf, c=np.inf)
rows = []
for name, J in bonds:
    a = np.sort(np.abs(J))[::-1]; M = a[0]+a[1]
    F = Fbond(J)
    qs = []
    for L in range(2, LMAX+1):
        q = L*(E(J, 2*L)-2*E(J, L))/M
        qs.append(q)
        if q > maxQ: maxQ, arg = q, (name, J, L)
    for N in range(2, 2*LMAX+1):
        if N > 2*LMAX: break
        if N % 2 == 0 and N <= 12:
            d = abs(E(J, N)-E(F, N)); worst['a'] = max(worst['a'], d/M)
            if d > 1e-9*M: viol['a'] += 1
        if N % 2 == 1 and N + 1 <= 2*LMAX:
            if np.prod(J) < 0:
                d = E(J, N)-E(F, N); worst['b'] = min(worst['b'], d/M)
                if d < -1e-9*M: viol['b'] += 1
            else:
                d = 2*E(J, N)-E(J, N-1)-E(J, N+1); worst['c'] = min(worst['c'], d/M)
                if d < -1e-9*M: viol['c'] += 1
    rows.append((name, J, max(qs)))
    print(f"{name:9s} J={np.array2string(J, precision=4):28s} max_L Q_L = {max(qs): .6f}  Q_L={np.round(qs,4)}", flush=True)
print("bonds:", len(bonds), " L=2..", LMAX)
print("max Q:", maxQ, "at", arg)
print("(a) even N, max |E_N - F_N|/M:", worst['a'], "violations", viol['a'])
print("(b) odd N, negative product, min (E_N - F_N)/M:", worst['b'], "violations", viol['b'])
print("(c) odd N, nonneg product, min (2E_N - E_{N-1} - E_{N+1})/M:", worst['c'], "violations", viol['c'])
