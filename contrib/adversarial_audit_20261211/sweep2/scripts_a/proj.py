"""Own projector computation P(k) on N-point grid for a chi=0 member, mpmath eighe; also gaps."""
import sys; sys.dont_write_bytecode=True
from load import *
import numpy as np, multiprocessing as mpr, time
name, N, dps = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
def work(js):
    mp.mp.dps = dps
    m = get(name); T, M = mats(m); n = m["n"]
    out = []
    for j in js:
        k = 2*mp.pi*j/N
        E, Q = mp.eighe(T*mp.expj(k)+M+T.T*mp.expj(-k))
        Qn = np.array(Q.tolist(), dtype=complex)
        neg = [i for i in range(n) if E[i] < 0]
        P = Qn[:, neg] @ Qn[:, neg].conj().T
        Ef = [float(e) for e in E]
        out.append((j, P, Ef))
    return out
if __name__ == "__main__":
    t = time.time()
    js = list(range(N//2+1))
    chunks = [js[i::16] for i in range(16)]
    with mpr.Pool(4) as pool:
        res = pool.map(work, chunks)
    m = get(name); n = m["n"]
    P = np.zeros((N, n, n), complex); E = np.zeros((N, n))
    for r in res:
        for j, Pj, Ej in r:
            P[j] = Pj; E[j] = Ej
            if 0 < j < N-j: P[N-j] = Pj.conj(); E[N-j] = Ej
    np.save(f"P_{name}_N{N}.npy", P); np.save(f"E_{name}_N{N}.npy", E)
    print("done", time.time()-t)
