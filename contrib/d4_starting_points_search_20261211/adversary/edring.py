"""Plain full-space ring ED for d=4 NN bonds (adversary, independent code).
Usage: python edring.py NAME L [k]   ; NAME in bonds registry below. Prints E0.., half-ring entropy, gaps."""
import sys, json, time
import numpy as np
import scipy.sparse.linalg as sla
import bonds as B

def registry(name):
    if name == 'su4': return B.swap()
    if name.startswith('s32:'):
        lam = [float(x) for x in name[4:].split(',')]; return B.spin32_bond(lam)
    if name.startswith('cut:'):   # straight line in mu from SU(4) to p4c
        t = float(name[4:])
        l0 = np.array([-1, 1, -1, 1.]); l1 = np.array([0, 0.711, -0.644, -0.283])
        mu0 = l0[1:] - l0[0]; mu0 /= np.linalg.norm(mu0); mu1 = l1[1:] - l1[0]; mu1 /= np.linalg.norm(mu1)
        mu = (1 - t) * mu0 + t * mu1
        return B.spin32_bond([0, *mu])
    if name == 'p4c': return B.spin32_bond([0, 0.711, -0.644, -0.283])
    if name == 'four': return B.spinorb_four()
    if name.startswith('xxz:'): return B.su4_xxz(float(name[4:]))
    if name.startswith('sp4r:'):   # Pauli-channel family -(r Pi0 + Pi2), r = w0/w2 (labels_r3 C3)
        return B.sp4_bond(float(name[5:]), 1.0)
    if name.startswith('sp4:'):
        s = float(name[4:]); return s * B.sp4_bond(2/3, 2.0)
    raise ValueError(name)

def make_op(h, L, d=4):
    N = d ** L
    def mv(v):
        v = np.asarray(v).reshape(-1)
        out = np.zeros_like(v)
        for j in range(L - 1):
            T = v.reshape(d ** j, d * d, d ** (L - j - 2))
            out += np.matmul(h, T).reshape(-1)
        T = v.reshape(d, d ** (L - 2), d).transpose(2, 0, 1).reshape(d * d, -1)
        R = (h @ T).reshape(d, d, d ** (L - 2)).transpose(1, 2, 0).reshape(-1)
        out += R
        return out
    return sla.LinearOperator((N, N), matvec=mv, dtype=float)

def half_entropy(psi, L, d=4):
    M = psi.reshape(d ** (L // 2), -1)
    s = np.linalg.svd(M, compute_uv=False) ** 2
    s = s[s > 1e-16]
    return float(-(s * np.log(s)).sum())

if __name__ == '__main__':
    name, L = sys.argv[1], int(sys.argv[2]); k = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    h = registry(name); h = (h + h.T) / 2
    t = time.time()
    op = make_op(h, L)
    rng = np.random.default_rng(1)
    w, V = sla.eigsh(op, k=k, which='SA', tol=1e-11, v0=rng.standard_normal(4 ** L))
    o = np.argsort(w); w = w[o]; V = V[:, o]
    deg = int(np.sum(np.abs(w - w[0]) < 1e-7))
    S = half_entropy(V[:, 0], L)
    res = dict(name=name, L=L, E=w.tolist(), deg=deg, Shalf=S, sec=time.time() - t)
    print(json.dumps(res)); sys.stdout.flush()
    with open('data/edring.jsonl', 'a') as f: f.write(json.dumps(res) + '\n')
