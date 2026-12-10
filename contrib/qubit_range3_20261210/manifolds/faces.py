"""Faces of the cycle polytope of the de Bruijn graph B(2,2) = ground manifolds of
diagonal range-3 qubit bonds E = sum_i f(s_i,s_{i+1},s_{i+2}) on a ring of L qubits.

Nodes: 2-bit strings ab.  Edges: 3-bit words abc (ab -> bc).  Closed walks of length L
<-> ring configurations of L qubits (L>=3).  Simple cycles = 6 primitive necklaces
0,1,01,001,011,0011.  The achievable pattern-frequency vectors (per site) of long rings
are dense in conv{normalised simple cycles} (cycle polytope, dim 4).

A set S of cycles is a face iff an f exists with  sum_{e in C} f(e) = 0 (C in S) and
> 0 (C not in S) [mean cycle value 0 on S, positive elsewhere].  For such f the
min-mean-cycle value is 0 and the ground configurations on rings are exactly the closed
walks in the subgraph G_S = union of edges of the cycles in S (every simple cycle of
G_S is tight, hence a vertex of the face, hence in S).  Ground count on ring L =
tr(A_S^L); entropy per site = log rho(A_S).
Exact check: f is rationalised and all claims are re-verified in integers and by brute
force on rings L=6..18.
"""
import itertools, json, sys
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog

W = [''.join(p) for p in itertools.product('01', repeat=3)]  # 8 edges
CYC = ['0', '1', '01', '001', '011', '0011']

def cyc_edges(c):
    p = len(c); s = c * 3
    return [s[i:i+3] for i in range(p)]

def counts(c):
    v = np.zeros(8, int)
    for e in cyc_edges(c):
        v[W.index(e)] += 1
    return v

V = {c: counts(c) for c in CYC}

def find_f(S):
    """integer f with f.C = 0 for C in S, f.C >= 1 for others; None if impossible"""
    A_eq = [V[c] for c in S]; A_ub = [-V[c] for c in CYC if c not in S]
    res = linprog(np.zeros(8), A_ub=A_ub or None, b_ub=[-1]*len(A_ub) or None,
                  A_eq=A_eq or None, b_eq=[0]*len(A_eq) or None, bounds=[(-20, 20)]*8,
                  method='highs')
    if res.status != 0:
        return None
    for den in range(1, 50):
        f = [Fraction(x).limit_denominator(den) for x in res.x]
        ok = all(sum(fi*int(vi) for fi, vi in zip(f, V[c])) == 0 for c in S) and \
             all(sum(fi*int(vi) for fi, vi in zip(f, V[c])) > 0 for c in CYC if c not in S)
        if ok:
            from math import lcm
            m = lcm(*[x.denominator for x in f])
            return [int(x*m) for x in f]
    raise RuntimeError('rationalisation failed for %s' % S)

def adj(S):
    E = set(e for c in S for e in cyc_edges(c))
    A = np.zeros((4, 4), int)
    for e in E:
        A[int(e[:2], 2), int(e[1:], 2)] = 1
    return A, sorted(E)

def ring_energy_all(f, L):
    n = np.arange(2**L)
    bits = [(n >> (L-1-i)) & 1 for i in range(L)]
    E = np.zeros(2**L, np.int64)
    for i in range(L):
        idx = 4*bits[i] + 2*bits[(i+1) % L] + bits[(i+2) % L]
        E += np.array(f, np.int64)[idx]
    return E

def main():
    faces = []
    for r in range(1, 7):
        for S in itertools.combinations(CYC, r):
            f = find_f(S)
            if f is not None:
                faces.append((S, f))
    out = []
    for S, f in faces:
        A, E = adj(S)
        ev = np.linalg.eigvals(A.astype(float)); rho = max(abs(ev))
        tr = [int(np.trace(np.linalg.matrix_power(A, L))) for L in range(6, 19)]
        bf = []
        for L in range(6, 19):
            En = ring_energy_all(f, L)
            emin = En.min()
            bf.append(int((En == emin).sum()))
            assert emin >= 0 and ((emin == 0) == (tr[L-6] > 0))
            if emin == 0:
                assert bf[-1] == tr[L-6], (S, L, bf, tr)
        out.append(dict(face=list(S), dim=None, f={w: x for w, x in zip(W, f)},
                        tight_edges=E, rho=float(rho), entropy=float(np.log(rho)),
                        exponential=bool(rho > 1 + 1e-9), counts_L6_18=bf, closed_walks_L6_18=tr))
    # face dimension = affine dim of normalised vertex set
    for o in out:
        P = np.array([V[c]/len(c) for c in o['face']])
        o['dim'] = int(np.linalg.matrix_rank(P - P[0])) if len(P) > 1 else 0
    return out

if __name__ == '__main__':
    out = main()
    for o in out:
        print(o['dim'], '{'+','.join(o['face'])+'}', 'rho=%.6f' % o['rho'], o['closed_walks_L6_18'], 'f=', o['f'])
    print(len(out), 'faces')
    json.dump(out, open(__file__.replace('faces.py', 'faces.json'), 'w'), indent=1)
