"""Checks for NOGO.md section 2 (fermionic passing sign on qubits at bounded range).
(a) JW locality: a parity-even fermionic operator on modes [j, j+R-1] is, after Jordan-Wigner,
    a qubit operator supported on qubits [j, j+R-1] (it commutes with every Pauli outside).
(b) R = 3 qubit chain  H = -t sum (s+_i s-_{i+1} + h.c.) - t' sum (s+_i Z_{i+1} s-_{i+2} + h.c.)
    (the JW image of spinless fermions with NN + NNN hopping): for every fundamental cycle of the
    configuration graph (open chain, N particles), the cycle sign prod(-H_ij) equals the parity of
    the permutation it induces on the (labelled) particles.  So any passing of composites of k and
    k' constituents has gauge-invariant sign (-1)^(k k').  Also checked: with Z -> 1 (hard-core
    bosons, stoquastic) every cycle is +1.
"""
import itertools, time, numpy as np
t0 = time.time()
rng = np.random.default_rng(0)
X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1]); I2 = np.eye(2)
sm = np.array([[0, 1], [0, 0]])  # annihilation |1> -> |0>, basis (|0>,|1>)
def kron(*a):
    out = np.array([[1.0]])
    for x in a: out = np.kron(out, x)
    return out
def c(j, L):  # JW annihilation with string of Z on the left (|1> = occupied, Z|1> = -|1>)
    return kron(*([Z] * j + [sm] + [I2] * (L - j - 1)))
# (a)
L, R = 7, 3
ok_a = True
for trial in range(20):
    j = rng.integers(0, L - R + 1)
    ops = [c(m, L) for m in range(j, j + R)] + [c(m, L).conj().T for m in range(j, j + R)]
    O = np.zeros((2 ** L, 2 ** L), complex)
    for deg in (2, 4):  # random parity-even monomials
        for combo in itertools.combinations(range(2 * R), deg):
            M = np.eye(2 ** L)
            for q in combo: M = M @ ops[q]
            O += (rng.normal() + 1j * rng.normal()) * M
    for site in [s for s in range(L) if s < j or s >= j + R]:
        for P in (X, Y, Z):
            Pf = kron(*([I2] * site + [P] + [I2] * (L - site - 1)))
            if np.abs(O @ Pf - Pf @ O).max() > 1e-9: ok_a = False
print("(a) JW image of parity-even range-3 fermion operators has qubit support 3:", ok_a)

# (b)
def cycle_check(L, N, fermionic=True):
    confs = [cnf for cnf in itertools.combinations(range(L), N)]
    def moves(cnf):
        occ = set(cnf)
        for p in cnf:
            for d in (1, -1, 2, -2):
                q = p + d
                if 0 <= q < L and q not in occ:
                    sgn = 1
                    if abs(d) == 2 and fermionic and (p + q) // 2 in occ: sgn = -1
                    new = tuple(sorted(occ - {p} | {q}))
                    yield new, p, q, sgn  # matrix element -t*sgn, so -H_ij has sign sgn
    # BFS tree with labels: lab[cnf] = tuple of particle labels in left-to-right order; gauge sign
    start = confs[0]
    lab = {start: tuple(range(N))}; gs = {start: 1}
    queue = [start]; bad = 0; ncyc = 0; seen_edges = set()
    def apply(cnf, labels, p, q):
        d = dict(zip(cnf, labels)); d[q] = d.pop(p)
        return tuple(d[x] for x in sorted(d))
    while queue:
        cur = queue.pop(0)
        for new, p, q, sgn in moves(cur):
            e = frozenset([(cur, new), (new, cur)])
            nl = apply(cur, lab[cur], p, q)
            if new not in lab:
                lab[new] = nl; gs[new] = gs[cur] * sgn; queue.append(new); seen_edges.add(e)
            elif e not in seen_edges:
                seen_edges.add(e); ncyc += 1
                perm = [lab[new].index(x) for x in nl]
                par = np.linalg.det(np.eye(N)[perm])
                cyc = gs[cur] * sgn * gs[new]
                if fermionic and round(par) != cyc: bad += 1
                if not fermionic and cyc != 1: bad += 1
    return ncyc, bad, len(lab) == len(confs)
for (L, N) in [(6, 2), (7, 3), (8, 4), (9, 3)]:
    for ferm in (True, False):
        ncyc, bad, conn = cycle_check(L, N, ferm)
        print(f"(b) L={L} N={N} {'fermionic' if ferm else 'bosonic  '}: {ncyc} fundamental cycles, "
              f"violations of [cycle sign == {'perm parity' if ferm else '+1'}]: {bad}, connected={conn}")
print(f"runtime {time.time() - t0:.1f}s")
