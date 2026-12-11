"""Adversary round 3: independent literal compiled-chain check for the CHIRAL members (own code; only the parent bond
is taken from families/bonds.py, which imports the source bond files).
H_L = sum_i Gamma_i h'_(a,b) Gamma_i + Lam sum_j Pi_j on the qubit ring L (all 2^L basis strings, sparse).
Checks: Hermitian; legal span invariant; legal block == l copies of the parent ring N=L/l (own kron construction,
spectrum); zero penalty <=> legal; lowest eigenvalue on the illegal block (eigsh, exact up to Lanczos tolerance).
usage: python3 r3_literal.py d7|d8 L kappa[,kappa..] [weak]"""
import sys, os, itertools, json
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'families'))
import bonds

which, L = sys.argv[1], int(sys.argv[2]); kappas = [float(x) for x in sys.argv[3].split(',')]
weak = float(sys.argv[4]) if len(sys.argv) > 4 else 0.2
if which == 'd8':
    d, suffix, rp = 8, '0001', 8
    h = bonds.d8_chiral(w=0.3, D=2.0, g=0.3, lam=0.05, U=20.0, u=1.0, chi=1.0, a=4.0, V=1.0, weak=weak)
    W = [format(x, '03b') + suffix for x in range(8)]
else:
    d, suffix, rp = 7, '001', 7
    h = bonds.d7_chiral(w=0.3, D=2.0, g=0.3, lam=0.05, U=20.0, hb=3.0, nu=0.0, e=1.0, chi=1.0, weak=weak)
    W = [format(x, '03b') + suffix for x in range(8) if format(x, '03b') != '001']
l = len(W[0]); rd = l + 3
assert np.abs(h - h.conj().T).max() < 1e-13
assert abs(h[[i for i in range(d*d)]][:, :].imag).max() > 0  # chiral term present
ev = np.linalg.eigvalsh(h); lmax, Delta = ev[-1], ev[-1] - ev[0]
hp = h - lmax * np.eye(d * d)
# gate table: window string (rd bits) -> (a,b)
G = {W[a] + W[b][:3]: (a, b) for a in range(d) for b in range(d)}
assert len(G) == d * d
# factor set F: all rp-substrings of cyclic legal strings, collected from 4-word sequences
F = set()
for seq in itertools.product(range(d), repeat=4):
    s = ''.join(W[c] for c in seq)
    for i in range(len(s) - rp + 1):
        F.add(s[i:i + rp])
n = 1 << L
states = np.arange(n, dtype=np.int64)
bits = ((states[:, None] >> (L - 1 - np.arange(L)[None, :])) & 1).astype(np.int8)  # bits[s, q]

def window_vals(i, r):
    v = np.zeros(n, dtype=np.int64)
    for k in range(r):
        v = (v << 1) | bits[:, (i + k) % L]
    return v
Gval = {int(k, 2): ab for k, ab in G.items()}
Fval = np.zeros(1 << rp, bool)
for f in F:
    Fval[int(f, 2)] = True
rows, cols, vals = [], [], []
pen = np.zeros(n)
for i in range(L):
    pv = window_vals(i, rp); pen += ~Fval[pv]
    gv = window_vals(i, rd)
    for key, (a, b) in Gval.items():
        idx = np.nonzero(gv == key)[0]
        if len(idx) == 0:
            continue
        col = hp[:, a * d + b]
        for t in np.nonzero(np.abs(col) > 0)[0]:
            a2, b2 = divmod(t, d)
            newkey = int(W[a2] + W[b2][:3], 2)
            # replace window bits: positions i..i+rd-1 (mod L)
            new = idx.copy()
            for k in range(rd):
                q = (i + k) % L; bit = (newkey >> (rd - 1 - k)) & 1
                m = 1 << (L - 1 - q)
                new = (new & ~m) | (bit * m)
            rows.append(new); cols.append(idx); vals.append(np.full(len(idx), col[t]))
Hd = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
herm = abs(Hd - Hd.conj().T).max()
# legal strings
legal = set()
if L % l == 0:
    N = L // l
    for seq in itertools.product(range(d), repeat=N):
        s = ''.join(W[c] for c in seq)
        for al in range(l):
            t = s[al:] + s[:al]
            legal.add(int(t, 2))
legal = np.array(sorted(legal), dtype=np.int64)
isleg = np.zeros(n, bool); isleg[legal] = True
out = dict(bond=which, L=L, l=l, weak=weak, Delta=float(Delta), herm=float(herm), n_legal=int(isleg.sum()),
           zero_pen_iff_legal=bool(np.all((pen == 0) == isleg)))
ill = np.nonzero(~isleg)[0]
out['leak'] = float(abs(Hd[ill][:, legal]).max()) if len(legal) else 0.0
if len(legal):
    N = L // l
    P = np.zeros((d ** N, d ** N), complex)
    for k in range(N):
        k2 = (k + 1) % N
        # bond on sites k,k2 via permutation
        op = np.kron(hp, np.eye(d ** (N - 2))) if N > 2 else hp.copy()
        op = op.reshape([d] * (2 * N))
        perm = list(range(N)); order = [k, k2] + [x for x in range(N) if x not in (k, k2)]
        inv = np.argsort(order)
        op = op.transpose(list(inv) + [N + x for x in inv]).reshape(d ** N, d ** N)
        P += op
    pev = np.sort(np.linalg.eigvalsh(P))
    Hl = Hd[legal][:, legal].toarray()
    lev = np.sort(np.linalg.eigvalsh(Hl))
    out['legal_spec_err'] = float(np.abs(lev - np.sort(np.repeat(pev, l))).max())
    ref = pev[0]
else:
    ref = None
Hill_d = Hd[ill][:, ill]
Pill = sp.diags(pen[ill])
res = {}
for kap in kappas:
    M = (Hill_d + kap * Delta * Pill).tocsc()
    e0 = sla.eigsh(M, k=1, which='SA', tol=1e-10, maxiter=20000)[0][0] if M.shape[0] > 3000 else np.linalg.eigvalsh(M.toarray())[0]
    res[str(kap)] = None if ref is None else float((e0 - ref) / Delta)
    if ref is None:
        res[str(kap)] = float(e0 / Delta)   # absolute (legal ref absent): report E_ill/Delta
out['margin_over_Delta'] = res
print(json.dumps(out), flush=True)
