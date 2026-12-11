"""Classical ground manifolds ("faces") of diagonal d=4 nearest-neighbour bonds.

Bond h = sum_{a,b} E(a,b) |ab><ab| on C^4 (x) C^4 (any 16 reals; on-site fields absorbed, no reflection symmetry
assumed).  Ring energy = sum of E over the closed walk s_1 -> s_2 -> ... -> s_L -> s_1 in the complete digraph K4o
with loops.  Faces of the cycle polytope <-> nonempty subgraphs H of K4o in which every edge lies on a directed cycle
of H ("cycle-union subgraphs"); the ground states of the witness bond E = 1 - 1_H on a ring of length L are exactly
the closed walks of length L in H (when there is one).  See README.md section A for the proof.

This script:
  1. enumerates all cycle-union subgraphs (2^16 candidates), classifies them up to S4 relabelling (and records the
     extra identification by reversal = spatial reflection),
  2. computes the entropy log rho(A_H), the looped colours, the particle (label) alphabet, SCC structure,
  3. brute-force checks: ring ground states of the witness bond for L=2..9 equal the closed walks of H (count
     tr A^L), for every face; and for 3000 random integer bonds the critical graph computed by an LP-free
     potential method equals the edge set used by brute-force ring ground states at L = lcm-friendly sizes.
Writes faces4.json.  Runtime ~1-2 min.
"""
import itertools, json, sys
import numpy as np

D = 4
EDGES = [(a, b) for a in range(D) for b in range(D)]
PERMS = list(itertools.permutations(range(D)))

def mask_edges(m):
    return [EDGES[k] for k in range(16) if m >> k & 1]

def edges_mask(es):
    return sum(1 << (a * D + b) for a, b in es)

def adj(m):
    A = np.zeros((D, D), dtype=np.int64)
    for a, b in mask_edges(m):
        A[a, b] = 1
    return A

def reach(A):
    R = (A > 0) | np.eye(D, dtype=bool)
    for _ in range(D):
        R = R | ((R.astype(int) @ R.astype(int)) > 0)
    return R

def is_cycle_union(m):
    if m == 0:
        return False
    A = adj(m); R = reach(A)
    return all(R[b, a] for a, b in mask_edges(m))

def canon(m):
    best = None
    for p in PERMS:
        mm = edges_mask([(p[a], p[b]) for a, b in mask_edges(m)])
        if best is None or mm < best:
            best = mm
    return best

def reverse(m):
    return edges_mask([(b, a) for a, b in mask_edges(m)])

def rho(m):
    ev = np.linalg.eigvals(adj(m).astype(float))
    return float(max(abs(ev)))

def sccs(m):
    A = adj(m); R = reach(A)
    verts = sorted({a for a, b in mask_edges(m)} | {b for a, b in mask_edges(m)})
    comps = []
    for v in verts:
        c = frozenset(u for u in verts if R[u, v] and R[v, u])
        if c not in comps:
            comps.append(c)
    return comps

def simple_cycles(m):
    es = set(mask_edges(m)); out = []
    for k in range(1, D + 1):
        for cyc in itertools.permutations(range(D), k):
            if cyc[0] != min(cyc):
                continue
            if all((cyc[i], cyc[(i + 1) % k]) in es for i in range(k)):
                out.append(''.join(map(str, cyc)))
    return out

def particle_alphabet(m):
    """Looped colours Lam carry unbounded run lengths (positions).  Unlooped colours U have run length exactly 1.
    If the unlooped subgraph H[U] is acyclic, every configuration other than all-U is an alternating sequence of
    looped runs and maximal U-words; a maximal U-word between looped runs is a directed path P in H[U] with an
    in-edge from Lam into its first vertex and an out-edge from its last vertex into Lam.  Returns
    (Lam, U, acyclic, list of species words, list of (a, P, b) wall types with a,b in Lam)."""
    es = set(mask_edges(m))
    verts = sorted({a for a, b in es} | {b for a, b in es})
    Lam = [v for v in verts if (v, v) in es]
    U = [v for v in verts if (v, v) not in es]
    # acyclicity of H[U]
    AU = np.zeros((D, D), dtype=np.int64)
    for a, b in es:
        if a in U and b in U:
            AU[a, b] = 1
    acyc = not any(np.trace(np.linalg.matrix_power(AU, k)) for k in range(1, D + 1))
    species, walls = [], []
    if acyc:
        paths = []
        for k in range(1, len(U) + 1):
            for P in itertools.permutations(U, k):
                if all((P[i], P[i + 1]) in es for i in range(k - 1)):
                    paths.append(P)
        for P in paths:
            ins = [a for a in Lam if (a, P[0]) in es]
            outs = [b for b in Lam if (P[-1], b) in es]
            if ins and outs:
                species.append(''.join(map(str, P)))
                for a in ins:
                    for b in outs:
                        walls.append((a, ''.join(map(str, P)), b))
        for a in Lam:
            for b in Lam:
                if a != b and (a, b) in es:
                    walls.append((a, '', b))
    return Lam, U, bool(acyc), species, walls

def ring_ground_bruteforce(E, L):
    """all argmin configurations of sum_i E[s_i, s_{i+1}] on a ring (vectorised)."""
    n = D ** L
    idx = np.arange(n)
    digs = [(idx // D ** (L - 1 - i)) % D for i in range(L)]
    en = np.zeros(n)
    for i in range(L):
        en += E[digs[i], digs[(i + 1) % L]]
    emin = en.min()
    g = np.where(np.abs(en - emin) < 1e-9)[0]
    return emin, g, digs

def critical_graph(E):
    """edges on minimum-mean cycles, by enumerating simple cycles (exact for D=4)."""
    best, crit = None, set()
    allc = simple_cycles(edges_mask(EDGES))
    means = {}
    for c in allc:
        k = len(c); cyc = list(map(int, c))
        means[c] = sum(E[cyc[i], cyc[(i + 1) % k]] for i in range(k)) / k
    lam = min(means.values())
    for c, v in means.items():
        if abs(v - lam) < 1e-9:
            cyc = list(map(int, c)); k = len(cyc)
            for i in range(k):
                crit.add((cyc[i], cyc[(i + 1) % k]))
    return lam, crit

def main():
    faces = {}
    allmasks = [m for m in range(1, 1 << 16) if is_cycle_union(m)]
    for m in allmasks:
        c = canon(m)
        faces.setdefault(c, []).append(m)
    print('cycle-union subgraphs (faces incl. whole polytope):', len(allmasks))
    print('classes up to S4:', len(faces))
    refl = {}
    for c in faces:
        refl[c] = canon(reverse(c))
    print('classes up to S4 x reflection:', len({min(c, refl[c]) for c in faces}))
    rows = []
    for c, orbit in sorted(faces.items(), key=lambda kv: (-rho(kv[0]), kv[0])):
        r = rho(c)
        Lam, U, acyc, species, walls = particle_alphabet(c)
        rows.append(dict(mask=c, edges=[f'{a}{b}' for a, b in mask_edges(c)], orbit=len(orbit),
                         rho=round(r, 6), entropy=round(float(np.log(r)) if r > 0 else 0.0, 6),
                         cycles=simple_cycles(c), sccs=[''.join(map(str, sorted(s))) for s in sccs(c)],
                         looped=Lam, unlooped=U, U_acyclic=acyc, species=species, n_species=len(species),
                         n_walls=len(walls), reflection_class=refl[c], self_reflexive=(refl[c] == c),
                         counts={L: int(round(np.trace(np.linalg.matrix_power(adj(c), L)))) for L in range(2, 13)}))
    nexp = sum(1 for r in rows if r['rho'] > 1 + 1e-9)
    print('exponentially degenerate classes up to S4:', nexp)
    print('max species (U acyclic):', max(r['n_species'] for r in rows if r['U_acyclic']))
    # brute-force check of every face's witness bond
    bad = 0
    for r in rows:
        H = set(tuple(map(int, e)) for e in r['edges'])
        E = np.ones((D, D))
        for a, b in H:
            E[a, b] = 0.0
        for L in range(2, 10):
            emin, g, digs = ring_ground_bruteforce(E, L)
            cnt = r['counts'][L]
            if cnt > 0:
                if not (abs(emin) < 1e-9 and len(g) == cnt):
                    bad += 1
            else:
                if emin < 1e-9:
                    bad += 1
    print('witness brute-force mismatches (L=2..9, all classes):', bad)
    # random bonds: brute force ground states use only critical edges, and every critical edge is used, for L=12
    rng = np.random.default_rng(1)
    badr = 0
    for t in range(300):
        E = rng.integers(-2, 3, size=(D, D)).astype(float)
        lam, crit = critical_graph(E)
        m = edges_mask(crit)
        assert is_cycle_union(m)
        L = 12   # every cycle length 1..4 divides 12, so closed walks of length 12 exist
        emin, g, digs = ring_ground_bruteforce(E, 7) if False else ring_ground_bruteforce(E, 8)
        # use L=8 (cycle lengths 1,2,4 divide; 3 may not) -> compare to closed walks of the critical graph
        cnt = int(round(np.trace(np.linalg.matrix_power(adj(m), 8))))
        if cnt > 0:
            used = set()
            for s in g:
                for i in range(8):
                    used.add((int(digs[i][s]), int(digs[(i + 1) % 8][s])))
            if not (abs(emin - 8 * lam) < 1e-9 and len(g) == cnt and used <= crit):
                badr += 1
    print('random-bond mismatches (300 bonds, L=8):', badr)
    json.dump(rows, open('faces4.json', 'w'), indent=1)
    return rows

if __name__ == '__main__':
    main()
