"""Full-Hilbert-space test of the d=7, r=9 SYNC compiler on L=18 qubits (N=3 words).
H = K * sum_i [window i not a legal window] + sum_i Gate_i (h on the data of the two gated words).
Report: legal-sector spectrum vs parent (6 copies), lowest eigenvalue on the illegal complement, for several K."""
import itertools, sys
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
sys.path.insert(0, '/tmp/audit/range')
from sync_audit import legal_windows

Wstr = ['000001', '010001', '011001', '100001', '101001', '110001', '111001']
W = [tuple(int(c) for c in w) for w in Wstr]; l = 6; d = 7; r = 9; N = 3; L = N * l
ph = legal_windows(W, r); aligned = ph[0]; allw = set().union(*ph)
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
M = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d)); h = (M + M.conj().T) / 2
scale = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
h = h * scale
widx = {w: i for i, w in enumerate(W)}; dataidx = {w[:3]: i for i, w in enumerate(W)}
dim = 2 ** L
xs = np.arange(dim)
bits = ((xs[:, None] >> (L - 1 - np.arange(L))[None, :]) & 1).astype(np.int8)
# penalty count
allowed = np.zeros(2 ** r, bool); gate = np.zeros(2 ** r, bool)
for w in allw: allowed[int(''.join(map(str, w)), 2)] = True
for w in aligned: gate[int(''.join(map(str, w)), 2)] = True
pen = np.zeros(dim)
rows, cols, vals = [], [], []
for i in range(L):
    idx = [(i + q) % L for q in range(r)]
    win = np.zeros(dim, np.int64)
    for q in idx: win = (win << 1) | bits[:, q]
    pen += ~allowed[win]
    on = np.nonzero(gate[win])[0]
    # gated window starts at word start i (o=0): words at bits i..i+5 (a) and i+6..i+11 (b)
    for x in on:
        b = bits[x]
        a = widx[tuple(b[(i + q) % L] for q in range(l))]; bb = dataidx[tuple(b[(i + l + q) % L] for q in range(3))]
        for a2 in range(d):
            for b2 in range(d):
                amp = h[a2 * d + b2, a * d + bb]
                nb = b.copy()
                for q in range(3):
                    nb[(i + q) % L] = W[a2][q]; nb[(i + l + q) % L] = W[b2][q]
                y = int(''.join(map(str, nb)), 2)
                rows.append(y); cols.append(x); vals.append(amp)
Hd = sp.csr_matrix((vals, (rows, cols)), shape=(dim, dim))
print('hermitian err', abs(Hd - Hd.conj().T).max())
legal = pen == 0
print('legal dim', legal.sum(), 'expected', l * d ** N)
# parent ring spectrum N=3
states = list(itertools.product(range(d), repeat=N)); sidx = {s: k for k, s in enumerate(states)}
P = np.zeros((d ** N, d ** N), complex)
for s in states:
    for k in range(N):
        a, b = s[k], s[(k + 1) % N]
        for a2 in range(d):
            for b2 in range(d):
                t = list(s); t[k] = a2; t[(k + 1) % N] = b2; P[sidx[tuple(t)], sidx[s]] += h[a2 * d + b2, a * d + b]
ep = np.linalg.eigvalsh(P); E0 = ep[0]
li = np.nonzero(legal)[0]
Hl = Hd[li][:, li].toarray(); el = np.linalg.eigvalsh(Hl)
print('legal spectrum == 6 copies of parent:', np.abs(np.sort(el) - np.sort(np.repeat(ep, l))).max())
print('leak legal->illegal:', abs(Hd[np.nonzero(~legal)[0]][:, li]).max())
ii = np.nonzero(~legal)[0]
for K in [0.5, 1, 2, 5, 10, 20]:
    Hi = (Hd[ii][:, ii] + sp.diags(K * pen[ii])).tocsc()
    e = sla.eigsh(Hi, k=1, which='SA', tol=1e-8)[0][0]
    print('K=%5.1f  E0(parent)=%.4f  lowest illegal=%.4f  margin(illegal-E0-K)=%.4f  min pen=%d' % (K, E0, e, e - E0 - K, pen[ii].min()), flush=True)
