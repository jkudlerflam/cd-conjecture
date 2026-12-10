"""Adversary: independent recomputation of manifolds/README section 1 (faces of the range-3 qubit cycle polytope).
Vertices = triple-frequency vectors (normalised by length) of the six primitive necklaces. A vertex subset S is a face
iff an LP finds c with c.v = 0 on S, c.v >= 1 off S (all faces of a polytope are exposed). Then: f-vector,
growth constant rho of the closed walks in G_S (edges = triples of the cycles in S), brute-force ground-state counts
for a witness bond (the LP functional, made generic), and the classes up to spin flip."""
import itertools, json
import numpy as np
from scipy.optimize import linprog

cyc = ['0', '1', '01', '001', '011', '0011']
trip = [format(i, '03b') for i in range(8)]
def freq(w):
    L = len(w); s = (w * 4)
    v = np.zeros(8)
    for i in range(L): v[int(s[i:i+3], 2)] += 1
    return v / L
V = np.array([freq(w) for w in cyc])
def edges(w):
    s = w * 4; return set(s[i:i+3] for i in range(len(w)))

faces = []
for k in range(1, 7):
    for S in itertools.combinations(range(6), k):
        if k == 6: faces.append((S, None)); continue
        Sc = [j for j in range(6) if j not in S]
        A_eq = V[list(S)]; b_eq = np.zeros(k)
        A_ub = -V[Sc]; b_ub = -np.ones(len(Sc))
        r = linprog(np.zeros(8), A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(None, None)]*8, method='highs')
        if r.status == 0: faces.append((S, r.x))
def dim(S):
    P = V[list(S)]; return int(np.linalg.matrix_rank(P[1:] - P[0], tol=1e-9)) if len(S) > 1 else 0
fvec = {}
for S, c in faces: fvec[dim(S)] = fvec.get(dim(S), 0) + 1

def rho_of(S):
    E = set().union(*[edges(cyc[i]) for i in S])
    A = np.zeros((4, 4))
    for t in E: A[int(t[:2], 2), int(t[1:], 2)] = 1
    return max(abs(np.linalg.eigvals(A))), A

def brute_count(c, L):
    # ground configurations of bond f = c (triple energies) on a ring of L
    n = 2**L; s = np.arange(n); E = np.zeros(n)
    for i in range(L):
        t = (((s >> i) & 1) << 2) | (((s >> ((i+1) % L)) & 1) << 1) | ((s >> ((i+2) % L)) & 1)
        E += c[t]
    return int((abs(E - E.min()) < 1e-9).sum()), float(E.min())

flip = {'0': '1', '1': '0', '01': '01', '001': '011', '011': '001', '0011': '0011'}
out = []; ok = True
for S, c in faces:
    rho, A = rho_of(S)
    rec = dict(face=[cyc[i] for i in S], dim=dim(S), rho=round(float(rho), 6))
    if c is not None:
        # witness check: tr(A^L) == brute count when E.min()==0 for L=6..14
        for L in range(6, 15):
            cnt, emin = brute_count(np.array(c), L)
            tr = int(round(np.trace(np.linalg.matrix_power(A, L))))
            if abs(emin) < 1e-9 and cnt != tr: ok = False; rec.setdefault('mismatch', []).append(L)
            if abs(emin) >= 1e-9 and tr != 0: ok = False; rec.setdefault('mismatch', []).append(L)
    out.append(rec)
expo = [r for r in out if r['rho'] > 1 + 1e-9 and len(r['face']) < 6]
classes = set()
for r in expo:
    f = tuple(sorted(r['face'])); g = tuple(sorted(flip[x] for x in r['face'])); classes.add(min(f, g))
# merge "same + isolated uniform string": drop '0' or '1' if it is an isolated vertex of G_S (no shared node)
def strip_uniform(face):
    f = set(face)
    for u in ('0', '1'):
        if u in f:
            others = set().union(*[edges(x) for x in f if x != u]) if len(f) > 1 else set()
            nodes = set(t[:2] for t in others) | set(t[1:] for t in others)
            if (u*2) not in nodes: f.discard(u)
    return tuple(sorted(f))
classes2 = set()
for r in expo:
    f = strip_uniform(r['face']); g = strip_uniform([flip[x] for x in r['face']]); classes2.add(min(f, g))
res = dict(n_faces_proper=len([f for f in faces if len(f[0]) < 6]), fvector=[fvec.get(i, 0) for i in range(4)],
           witness_bruteforce_ok=ok, n_exponential_faces=len(expo), n_classes_up_to_flip=len(classes),
           n_classes_up_to_flip_and_isolated_uniform=len(classes2),
           classes=sorted([list(x) for x in classes]), classes_merged=sorted([list(x) for x in classes2]),
           rhos=sorted(set(r['rho'] for r in expo)), faces=out)
print(json.dumps({k: v for k, v in res.items() if k != 'faces'}, indent=1))
json.dump(res, open('faces_check.json', 'w'), indent=1)
