"""Brute-force check of wallseg.py on literal seven-letter strings (no gauge, no geometry trick).

States are literal strings over L0 L1 R0 R1 W A B (and the hard wall X).  The off-diagonal
rules, the port and the diagonal energies are those of the November 30 rule table
(../small_d_unbounded_20261130/bond7w.py: moves, port, diag), with one addition for the
hard-wall template: a charged head followed by X costs Db, as a charged head followed by
any head does.  All bit values are explicit; the A-walk signs and the conversion act
literally.  The order lambda^2 g^2 effective Hamiltonian is
    h = -(V R S)^T R (V R S),   R = (H0 - E0)^-1 on the charged states,
on the 0-, 1- and 2-particle payload sectors, and h0 = -S^T R S at order g^0.

Checks: (i) the one-body matrix and the vacuum energy agree with wallseg.py;
(ii) the order-g^0 energy is payload independent; (iii) on the two-particle sector the
g^2 matrix equals the free-fermion bilinear built from the one-body matrix (Jordan-Wigner).
Usage: python3 brute_literal.py n K template Db
"""
import itertools, json, os, sys, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "small_d_unbounded_20261130"))
from bond7w import moves, port, diag            # literal rule table of Nov 30
from wallseg import Segment, clock, TEMPLATES, free_fermion_prediction


def literal_words(n, K, template, bits):
    pre, suf = TEMPLATES[template]
    v, _ = clock(n)
    it = iter(bits)
    out = []
    for ps in itertools.product(range(n + 1), repeat=K):
        geo = pre + "W".join("L" * p + "W" + "R" * (n - p) for p in ps) + suf
        word = tuple(ch + str(next(itb)) if ch in "LR" else ch
                     for itb in [iter(bits)] for ch in geo)
        amp = np.prod([v[p] for p in ps])
        out.append((word, amp))
    return out


def run(n, K, template, Db, Delta=4.0, D=6.0):
    P = dict(w0=1.0, lam=1.0, th=1.0, wt=1.0, w=1.0, g=1.0, Delta=Delta, D=D, Db=Db)
    _, Ecl = clock(n)
    E0 = K * Ecl
    pre, suf = TEMPLATES[template]
    nb = sum(ch in "LR" for ch in pre + suf) + K * n
    pays = [frozenset(c) for k in (0, 1, 2) for c in itertools.combinations(range(nb), k)]

    def energy(s):
        e = diag(s, P)
        e += Db * sum(1 for x, y in zip(s, s[1:]) if x in ("A", "B") and y == "X")
        return e - E0

    index, order, stack, src = {}, [], [], []
    for pl in pays:
        bits = [1 if j in pl else 0 for j in range(nb)]
        d = {}
        for word, amp in literal_words(n, K, template, bits):
            for t, a in port(word, P):
                if t not in index:
                    index[t] = len(order); order.append(t); stack.append(t)
                d[index[t]] = d.get(index[t], 0.0) + a * amp
        src.append(d)
    rows, cols, vals, rv, cv, vv = [], [], [], [], [], []
    nocc = lambda s: sum(1 for x in s if x in ("L1", "R1"))
    while stack:
        s = stack.pop(); i = index[s]
        na = s.count("A")
        for t, amp in moves(s, P):
            conv = t.count("A") != na
            if conv and nocc(t) > 3:
                continue
            if t not in index:
                index[t] = len(order); order.append(t); stack.append(t)
            if conv:
                rv.append(index[t]); cv.append(i); vv.append(amp)
            else:
                rows.append(index[t]); cols.append(i); vals.append(amp)
    N = len(order)
    H = sp.coo_matrix((vals, (rows, cols)), shape=(N, N)).tocsr()
    V = sp.coo_matrix((vv, (rv, cv)), shape=(N, N)).tocsr()
    herm = max(abs(H - H.T).max(), abs(V - V.T).max())
    H = H + sp.diags(np.array([energy(s) for s in order]))
    S = np.zeros((N, len(pays)))
    for a, d in enumerate(src):
        for i, amp in d.items():
            S[i, a] = amp
    lu = spl.splu(sp.csc_matrix(H))
    X = lu.solve(S)
    h0 = -S.T @ X
    VX = V @ X
    h2 = -VX.T @ lu.solve(VX)
    return dict(h0=h0, h2=h2, pays=pays, N=N, herm=herm, nb=nb)


if __name__ == "__main__":
    n, K, template, Db = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], float(sys.argv[4])
    t0 = time.time()
    r = run(n, K, template, Db)
    pays, h0, h2, nb = r["pays"], r["h0"], r["h2"], r["nb"]
    ix = {p: a for a, p in enumerate(pays)}
    one_idx = [ix[frozenset([a])] for a in range(nb)]
    e0 = h2[ix[frozenset()], ix[frozenset()]]
    eps = h2[np.ix_(one_idx, one_idx)] - e0 * np.eye(nb)
    sc = abs(eps).max()
    # sector-mixing and order g^0 checks
    npart = np.array([len(p) for p in pays])
    mix = max(abs(h2[np.ix_(npart == a, npart == b)]).max() for a in (0, 1, 2) for b in (0, 1, 2) if a != b)
    g0d = np.diag(h0)
    g0_spread = float(np.ptp(g0d))
    g0_off = float(abs(h0 - np.diag(g0d)).max())
    two = [p for p in pays if len(p) == 2]
    two_idx = [ix[p] for p in two]
    pred = free_fermion_prediction(eps, e0, two)
    ff = float(abs(h2[np.ix_(two_idx, two_idx)] - pred).max() / sc)
    # geometry code
    seg = Segment(n, K, template, "full").factor(Db)
    eps_g, e0_g = seg.one_body()
    g0_geo = seg.g0_energies([frozenset(), frozenset([0])])
    out = dict(n=n, K=K, template=template, Db=Db, literal_states=r["N"], geometries=seg.N,
               hermiticity_defect=float(r["herm"]), one_body_max=float(sc),
               one_body_max_rel_diff_literal_vs_geometry=float(abs(eps - eps_g).max() / sc),
               vacuum_g2_literal=float(e0), vacuum_g2_geometry=float(e0_g),
               g0_energy=float(g0d[0]), g0_energy_geometry=float(g0_geo[0]),
               g0_payload_spread=g0_spread, g0_offdiagonal_max=g0_off,
               particle_number_mixing_g2=float(mix),
               two_particle_free_fermion_rel_dev=ff, seconds=round(time.time() - t0, 1))
    print(json.dumps(out, indent=1))
    os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
    json.dump(dict(out, eps_literal=eps.tolist()),
              open(os.path.join(HERE, "data", "brute_n%d_K%d_%s_Db%g.json" % (n, K, template, Db)), "w"), indent=1)
