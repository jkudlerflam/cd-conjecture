"""Independent legal-sector literal check of the Theorem-G compiled chain for the literal family bonds, on rings too
large for the full 2^L check (no 2^L arrays are built).

For every legal basis string sigma (words at alignment 0; other alignments are one-qubit translates and H is
translation invariant by construction), scan ALL L qubit positions i of the ring: if the r_d-window at i is a gate
content (W[a] + data bits of W[b]), apply every nonzero element h'[(a2,b2),(a,b)], producing sigma'.  We check that
(1) every sigma' is a legal string at alignment 0 (no leakage, no misaligned firing), (2) the penalty count of sigma
(r_p-windows that are not legal factors, all L positions) is 0, (3) the resulting N-word matrix equals the parent ring
Hamiltonian sum_k h'_{k,k+1} built independently (einsum), entrywise and spectrally.
Usage: python3 legal_only.py d8|d7 N couplingset
"""
import sys, os, itertools, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'gapper'))
import bonds
from designs import DESIGNS

RP = {'d8': 8, 'd7': 7}
BONDS = {('d8', 0): lambda: bonds.d8_chiral(), ('d8', 1): lambda: bonds.d8_chiral(weak=0.2),
         ('d7', 0): lambda: bonds.d7_chiral(), ('d7', 1): lambda: bonds.d7_chiral(weak=0.2)}


def parent_ring(hp, d, N):
    h4 = hp.reshape(d, d, d, d)
    dim = d ** N
    H = np.zeros((dim, dim), complex)
    for k in range(N):
        k2 = (k + 1) % N
        # H[out..., in...] += h4[out_k, out_k2, in_k, in_k2] * delta(others)
        M = np.zeros((dim, dim), complex)
        for idx in itertools.product(range(d), repeat=N):
            i = np.ravel_multi_index(idx, (d,) * N)
            for a2 in range(d):
                for b2 in range(d):
                    v = h4[a2, b2, idx[k], idx[k2]]
                    if v != 0:
                        o = list(idx); o[k] = a2; o[k2] = b2
                        M[np.ravel_multi_index(o, (d,) * N), i] += v
        H += M
    return H


def main(name, N, cs):
    t0 = time.time()
    Dz = DESIGNS[name]; W, l, nd, rd, d = Dz['W'], Dz['l'], Dz['nd'], Dz['rd'], Dz['d']
    rp = RP[name]; L = l * N
    h = BONDS[(name, cs)](); ev = np.linalg.eigvalsh(h); hp = h - ev[-1] * np.eye(d * d)
    gate = {W[a] + W[b][:nd]: (a, b) for a in range(d) for b in range(d)}
    # legal factors of length rp (any phase)
    F = set()
    nw = (rp + l - 1) // l + 1
    for seq in itertools.product(range(d), repeat=nw):
        s = ''.join(W[a] for a in seq)
        for p in range(l):
            F.add(s[p:p + rp])
    widx = {w: a for a, w in enumerate(W)}
    dim = d ** N
    M = np.zeros((dim, dim), complex)
    leak = 0; pen = 0; misaligned = 0
    for seq in itertools.product(range(d), repeat=N):
        s = ''.join(W[a] for a in seq); ss = s + s
        col = np.ravel_multi_index(seq, (d,) * N)
        pen += sum(ss[i:i + rp] not in F for i in range(L))
        for i in range(L):
            g = gate.get(ss[i:i + rd])
            if g is None:
                continue
            if i % l:
                misaligned += 1
            a, b = g
            for a2 in range(d):
                for b2 in range(d):
                    v = hp[a2 * d + b2, a * d + b]
                    if v == 0:
                        continue
                    new = W[a2] + W[b2][:nd]
                    t = list(ss[:L])
                    for q in range(rd):
                        t[(i + q) % L] = new[q]
                    t = ''.join(t)
                    out = [widx.get(t[k * l:(k + 1) * l]) for k in range(N)]
                    if None in out:
                        leak += 1; continue
                    M[np.ravel_multi_index(out, (d,) * N), col] += v
    P = parent_ring(hp, d, N)
    res = dict(bond=name, couplingset=cs, N=N, L=L, rp=rp, rd=rd, leakage=leak, penalty_on_legal=pen,
               misaligned_firings=misaligned, entry_err=float(np.abs(M - P).max()),
               herm_err=float(np.abs(M - M.conj().T).max()))
    e1 = np.linalg.eigvalsh(M); e2 = np.linalg.eigvalsh(P)
    res['spec_err'] = float(np.abs(e1 - e2).max()); res['E0'] = float(e2[0]); res['t'] = round(time.time() - t0, 1)
    print(json.dumps(res), flush=True)
    return res


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
