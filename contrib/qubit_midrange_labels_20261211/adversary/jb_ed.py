"""Two-particle ED on a long ring built from the microscopic eps^6 table (h6_q*_L*.json from twobody_ind.py) plus
exchange J; finds the J where the lowest two-particle level drops below 2*min(one-body band)."""
import sys, json, numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

q = int(sys.argv[1]); fn = sys.argv[2]; Lb = int(sys.argv[3]); rho = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
d = json.load(open(fn)); t = 128/3 if q == 3 else 1.0
hop = {int(k): v for k, v in d['hop'].items()}
two = {tuple(int(x) for x in k.strip('()').split(',')): v for k, v in d['two'].items()}
gtab = max(k[0] for k in two)
allowed = (lambda g: g >= 4) if q == 1 else (lambda g: g == 3 or g >= 5)
m = 4 if q == 1 else 3


def key(a, b):
    a %= Lb; b %= Lb
    return (min(a, b), max(a, b))


states = [key(x, x + g) for x in range(Lb) for g in range(1, Lb) if allowed(g) and allowed(Lb - g)]
states = sorted(set(s for s in states if (s[1] - s[0]) % m != 0))  # unlike-residue sector only
idx = {s: i for i, s in enumerate(states)}


def gaps(s):
    a, b = s; g = (b - a) % Lb
    return (a, g) if g <= Lb - g else (b, Lb - g)


def build(J):
    R, C, V = [], [], []
    for s, i in idx.items():
        x, g = gaps(s)
        out = {}
        if g < gtab:   # use the microscopic table (all elements incl. diagonal)
            for (gg, d1, d2), a in two.items():
                if gg == g: out[key(x + d1, x + g + d2)] = out.get(key(x + d1, x + g + d2), 0) + a
        else:          # free particles: one-body hops only (checked: table at g=gtab is free)
            for y, z in ((x, x + g), (x + g, x)):
                for dd, a in hop.items():
                    n = key(y + dd, z)
                    if n in idx and allowed(min(gaps(n)[1], Lb - gaps(n)[1])):
                        out[n] = out.get(n, 0) + a
        # exchange (gap 5 -> 7), same convention as manybody/model.py
        if J:
            ex = []
            if g == 5:
                if q == 1: ex = [(key(x + 1, x + 8), -J), (key(x - 3, x + 4), -J)]
                else: ex = [(key(x + 2, x + 9), -J), (key(x - 4, x + 3), -J), (key(x - 1, x + 6), -rho * J)]
            for n, a in ex:
                out[n] = out.get(n, 0) + a
        for n, a in out.items():
            if n in idx:
                R.append(idx[n]); C.append(i); V.append(a)
                if J and False: pass
    M = sparse.csr_matrix((V, (R, C)), shape=(len(idx),) * 2)
    # exchange added one-way only: symmetrise its part
    return M


def H(J):
    M0 = build(0.); MJ = build(J) - M0
    return (M0 + MJ + MJ.T).tocsr()


assert abs(H(0) - H(0).T).max() < 1e-12
emin1 = -2 * t  # one-body band bottom (hop -t by +-m)
def e2(J):
    return eigsh(H(J), k=1, which='SA')[0][0] / t + 4
lo, hi = 0.05 * t, 6 * t
print('E2+4t at J=0:', e2(0.0))
for _ in range(40):
    mid = (lo + hi) / 2
    if e2(mid) < 0: hi = mid
    else: lo = mid
print(f'q={q} Lb={Lb} rho={rho}: J_b/t = {hi/t:.5f}')
